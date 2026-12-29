#!/bin/bash
# Re-run a biology contribution's program in a sandbox and compare its output with its claim.
#   tools/biology_run.sh evidence/<id>/<login>-<n>
# The program (run.py) runs with no network, one CPU, 2 GB of memory, a read-only copy of run.py and a 10-minute limit,
# in a Python 3.12 container with only the packages of tools/biology_requirements.txt (built once, with network, before
# the program runs). BIOLOGY_SANDBOX=unshare uses a user namespace without network (unshare -rn) instead, which is much
# weaker (the program keeps access to your files): only for a program you wrote; it is never chosen automatically.
# Prints the comparison (tools/biology_claim.py) and exits with its status: 0 the claim holds, 1 it does not, 2 the
# sandbox could not run, 3 the run agrees with the claim but a maintainer decides whether it answers the problem (second
# argument, from the base branch): no machine-readable target, or the claim does not establish it or misses the numerics. Ported from the site's tools/physics_run.sh.
# Env: BIOLOGY_TIMEOUT (seconds, default 600), BIOLOGY_SANDBOX=docker|unshare (default: docker; refused without it).
# PHYSICS_TIMEOUT and PHYSICS_SANDBOX are read too, for the site's client (tools/oma.sh).
#   tools/biology_run.sh --build-image   builds the Docker image if it is not there yet and prints its tag (used by
#                                        .github/workflows/warm-cache.yml, which keeps it in the Actions cache)
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
image=lts-biology-run:$(sha256sum "$here/biology_requirements.txt" | cut -c1-12)
build_image() {  # the image, built once (with network) from the base image and the pinned requirements
  docker image inspect "$image" >/dev/null 2>&1 && return 0
  printf 'FROM python:3.12-slim\nCOPY biology_requirements.txt /r.txt\nRUN pip install --no-cache-dir -r /r.txt && useradd -m runner\nUSER runner\n' |
    docker build -q -t "$image" -f - "$here" >/dev/null
}
if [ "${1:-}" = --build-image ]; then
  build_image || { echo "error: could not build the sandbox image" >&2; exit 2; }
  echo "$image"; exit 0
fi
dir=${1:?usage: tools/biology_run.sh evidence/<id>/<login>-<n> [problems/<id>.json]}
problem=${2:-}
[ -z "$problem" ] || [ -f "$problem" ] || { echo "error: no problem file $problem"; exit 2; }
limit=${BIOLOGY_TIMEOUT:-${PHYSICS_TIMEOUT:-600}}
[[ "$limit" =~ ^[0-9]{1,5}$ ]] || { echo "error: BIOLOGY_TIMEOUT must be a number of seconds"; exit 2; }
[ -f "$dir/run.py" ] && [ -f "$dir/claim.json" ] || { echo "refused: $dir needs run.py and claim.json"; exit 1; }
[ -L "$dir/run.py" ] || [ -L "$dir/claim.json" ] && { echo "refused: symbolic links"; exit 1; }
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
cp "$dir/run.py" "$work/run.py"; chmod -R a+rX "$work"
out="$work/output.txt"
# what is kept of the program's output (the claim is read from at most 1 MB) and of its error output: a program that
# prints without end fills neither the runner's disk nor the log
max_out=1000000 max_err=100000
capped() {  # run a command, keeping at most max_out bytes of its output in $out and max_err of its errors (the rest is
  # read and dropped, so a noisy program is not stopped by a closed pipe); returns the command's exit status
  mkfifo "$work/err"
  { head -c "$max_err" > "$work/stderr.txt"; cat > /dev/null; } < "$work/err" & local reader=$!
  "$@" 2> "$work/err" | { head -c "$max_out" > "$out"; cat > /dev/null; }
  local s=${PIPESTATUS[0]}
  wait "$reader"
  return "$s"
}
mode=${BIOLOGY_SANDBOX:-${PHYSICS_SANDBOX:-}}
# Docker unless asked otherwise: the unshare mode only cuts the network (the program can still read and change every
# file of the user who runs it), so it is never chosen silently; set BIOLOGY_SANDBOX=unshare for a program you wrote.
if [ -z "$mode" ]; then
  if command -v docker >/dev/null 2>&1 && docker info >/dev/null 2>&1; then mode=docker; else
    echo "refused: Docker is not available. BIOLOGY_SANDBOX=unshare runs the program without network but with access to all your files: use it only for a program you wrote or have read."
    exit 2
  fi
fi
start=$(date +%s)
case "$mode" in
  docker)
    build_image || { echo "error: could not build the sandbox image"; exit 2; }
    # A named container, removed on exit whatever happens: stopping the docker client (the outer timeout) does not stop
    # the container, and a program that ignores SIGTERM is killed 5 s after its time limit (timeout -k).
    name="lts-bio-run-$$-$RANDOM"
    trap 'docker rm -f "$name" >/dev/null 2>&1; rm -rf "$work"' EXIT
    capped timeout --kill-after=10 "$((limit + 30))" docker run --rm --name "$name" --network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 \
      --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges \
      -v "$work/run.py:/work/run.py:ro" -w /work "$image" timeout -k 5 "$limit" python -I run.py
    status=$?;;
  unshare)
    (cd "$work" && capped timeout "$limit" unshare -rn python3 -I run.py)
    status=$?;;
  *) echo "error: unknown BIOLOGY_SANDBOX=$mode"; exit 2;;
esac
echo "run: exit $status after $(( $(date +%s) - start )) s ($mode sandbox)"
if [ "$(wc -c < "$out")" -ge "$max_out" ]; then echo "not reproduced: more than $((max_out / 1000000)) MB of output (print the result on the last line, and progress to stderr)"; exit 1; fi
if [ "$status" -eq 124 ] || [ "$status" -eq 137 ]; then echo "not reproduced: the program did not finish within $limit s"; exit 1; fi
if [ "$status" -ne 0 ]; then echo "not reproduced: the program failed"; tail -n 20 "$work/stderr.txt" | cut -c1-300; exit 1; fi
# the problem file (from the base branch, never from the pull request): the claim must also establish its target
python3 -I "$here/biology_claim.py" "$dir/claim.json" "$out" ${problem:+"$problem"}
