#!/bin/bash
# Tests of tools/biology_run.sh in its local sandbox (unshare -rn: no network). Skipped where unprivileged user
# namespaces are not allowed (e.g. GitHub's Ubuntu 24.04 runners); the Docker mode is the one CI uses and needs a daemon.
# Every program here is an EXAMPLE for the test, not a biology computation.
# Run: bash tests/test_biology_run.sh
set -u
here=$(cd "$(dirname "$0")/.." && pwd)
run="$here/tools/biology_run.sh"
fail=0
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
# --build-image (warm-cache.yml): builds only when the image is missing, prints the tag check.yml's cache key names
mkdir -p "$t/fakedocker"; printf '#!/bin/sh\necho "$*" >> "%s/docker.log"\n[ "$1 $2" = "image inspect" ] && { [ -e "%s/built" ]; exit $?; }\n[ "$1" = build ] && { cat > /dev/null; touch "%s/built"; }\nexit 0\n' "$t" "$t" "$t" > "$t/fakedocker/docker"
chmod +x "$t/fakedocker/docker"
want="lts-biology-run:$(sha256sum "$here/tools/biology_requirements.txt" | cut -c1-12)"
o1=$(PATH="$t/fakedocker:$PATH" bash "$run" --build-image); o2=$(PATH="$t/fakedocker:$PATH" bash "$run" --build-image)
if [ "$o1" = "$want" ] && [ "$o2" = "$want" ] && [ "$(grep -c '^build ' "$t/docker.log")" = 1 ]; then echo "ok   --build-image builds once and prints the tag"
else echo "FAIL --build-image ($o1 / $o2): $(cat "$t/docker.log")"; fail=$((fail + 1)); fi
# the Docker mode (round 4): a named container, removed on exit; the program killed 5 s after its time limit
mkdir -p "$t/ev"; echo 'print(1)' > "$t/ev/run.py"; echo '{"interval": ["0", "1"]}' > "$t/ev/claim.json"; : > "$t/docker.log"
PATH="$t/fakedocker:$PATH" BIOLOGY_SANDBOX=docker BIOLOGY_TIMEOUT=7 bash "$run" "$t/ev" > /dev/null 2>&1
rl=$(grep '^run ' "$t/docker.log"); n=$(sed -n 's/.*--name \(lts-bio-run-[0-9]*-[0-9]*\) .*/\1/p' <<<"$rl")
if [ -n "$n" ] && grep -q "timeout -k 5 7 python -I run.py$" <<<"$rl" && grep -qx "rm -f $n" "$t/docker.log"; then echo "ok   docker: a named container, removed on exit, killed after its limit"
else echo "FAIL docker: name, removal or kill-after missing: $(cat "$t/docker.log")"; fail=$((fail + 1)); fi
if ! unshare -rn true 2>/dev/null; then echo "skip: unshare -rn is not allowed here"; exit $((fail > 0)); fi
case_dir() { mkdir -p "$t/$1"; printf '%s\n' "$2" > "$t/$1/run.py"; printf '%s\n' "$3" > "$t/$1/claim.json"; echo "$t/$1"; }
check() {  # name, expected exit status, text the output must contain, folder
  local out status
  out=$(BIOLOGY_SANDBOX=unshare BIOLOGY_TIMEOUT=${TO:-60} bash "$run" "$4" 2>&1); status=$?
  if [ "$status" -eq "$2" ] && grep -qF -- "$3" <<<"$out"; then echo "ok   $1"; else echo "FAIL $1 (exit $status): $out" | head -5; fail=$((fail + 1)); fi
}
d=$(case_dir ok 'print("progress"); print("{\"interval\": [\"1/3\", \"1/2\"]}")' '{"interval": ["0", "1"]}')
check "certified claim that holds" 0 "certified" "$d"
d=$(case_dir out 'print("{\"interval\": [\"1/3\", \"2\"]}")' '{"interval": ["0", "1"]}')
check "interval outside the claim" 1 "not" "$d"
d=$(case_dir crash 'raise SystemExit("EXAMPLE failure")' '{"interval": ["0", "1"]}')
check "a failing program is not reproduced" 1 "the program failed" "$d"
d=$(case_dir net 'import socket
socket.create_connection(("1.1.1.1", 53), timeout=3)
print("{\"interval\": [\"0\", \"1\"]}")' '{"interval": ["0", "1"]}')
check "no network in the sandbox" 1 "the program failed" "$d"
d=$(case_dir slow 'import time; time.sleep(30)' '{"interval": ["0", "1"]}')
TO=2 check "time limit" 1 "did not finish" "$d"
d=$(case_dir big 'import sys
for _ in range(3000): sys.stdout.write("x" * 1000 + "\n")
print("{\"interval\": [\"0\", \"1\"]}")' '{"interval": ["0", "1"]}')
check "more than 1 MB of output is refused" 1 "MB of output" "$d"
d=$(case_dir noisy 'import sys
for _ in range(3000): sys.stderr.write("y" * 1000 + "\n")
print("{\"interval\": [\"1/3\", \"1/2\"]}")' '{"interval": ["0", "1"]}')
check "error output is capped and does not matter" 0 "certified" "$d"
mkdir -p "$t/link"; ln -s /etc/hostname "$t/link/run.py"; echo '{"interval": ["0", "1"]}' > "$t/link/claim.json"
check "symbolic links are refused" 1 "symbolic links" "$t/link"
check "a folder without run.py is refused" 1 "needs run.py" "$t"
# the problem file (second argument, from the base branch): the claim must also establish the problem's target
checkp() {  # name, expected exit status, text the output must contain, folder, problem file
  local out status
  out=$(BIOLOGY_SANDBOX=unshare BIOLOGY_TIMEOUT=60 bash "$run" "$4" "$5" 2>&1); status=$?
  if [ "$status" -eq "$2" ] && grep -qF -- "$3" <<<"$out"; then echo "ok   $1"; else echo "FAIL $1 (exit $status): $out" | head -5; fail=$((fail + 1)); fi
}
P="$here/problems"
d=$(case_dir trivial 'print("[\"1/2\", \"1/2\"]")' '{"interval": ["0", "1"]}')
check "EXAMPLE trivial claim without the problem file: still certified (old call)" 0 "certified" "$d"
checkp "EXAMPLE trivial claim on Klarner: refused" 1 "contradicts the published rigorous bounds" "$d" "$P/klarner-constant-lattice-animals.json"
d=$(case_dir honest 'print("{\"interval\": [\"4.0105\", \"4.5238\"]}")' '{"interval": ["4.01", "4.5238"]}')
checkp "EXAMPLE honest Klarner lower bound: target established" 0 "target established" "$d" "$P/klarner-constant-lattice-animals.json"
d=$(case_dir notarget 'print("[\"6.2603\", \"6.2604\"]")' '{"interval": ["6.26", "6.27"]}')
checkp "EXAMPLE problem without target: exit 3 (needs review)" 3 "needs review" "$d" "$P/bd-reducers-of-fixation-exist.json"
checkp "a missing problem file is an error" 2 "no problem file" "$d" "$t/nope.json"
# without BIOLOGY_SANDBOX and without a working Docker, nothing runs (never a silent fallback to the weaker unshare mode)
mkdir -p "$t/nodocker-bin"; printf '#!/bin/sh\nexit 1\n' > "$t/nodocker-bin/docker"; chmod +x "$t/nodocker-bin/docker"
d=$(case_dir nodocker 'print("{\"interval\": [\"0\", \"1\"]}")' '{"interval": ["0", "1"]}')
out=$(PATH="$t/nodocker-bin:$PATH" BIOLOGY_SANDBOX= bash "$run" "$d" 2>&1); status=$?
if [ "$status" -eq 2 ] && grep -qF "Docker is not available" <<<"$out" && ! grep -qF "run: exit" <<<"$out"; then echo "ok   no silent unshare fallback"
else echo "FAIL no silent unshare fallback (exit $status): $out" | head -5; fail=$((fail + 1)); fi
echo; [ "$fail" -eq 0 ] && echo "all passed" || echo "FAILED ($fail)"
exit $((fail > 0))
