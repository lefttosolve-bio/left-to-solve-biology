#!/usr/bin/env python3
"""automerge.yml's switch BIOLOGY_CERTIFIED_REVIEW (round 4): "human" (or any unknown value, a typo) leaves a certified computation for a
maintainer even when its sandbox verdict is reproducible; unset, empty or "automatic", such a pull request is handed to the writer as before. Runs the decide
step, taken from the workflow file, on a throwaway checkout of main with a fake `gh`. No network.
Run: python3 -I tests/test_certified_review.py. Every pull request here is a clearly marked EXAMPLE."""
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
WF = os.path.join(ROOT, ".github", "workflows", "automerge.yml")
FAIL = 0


def ok(cond, name):
    global FAIL
    print(("ok   " if cond else "FAIL ") + name)
    FAIL += not cond


def step_script(name):
    lines = open(WF, encoding="utf-8").read().splitlines()
    i = next(n for n, l in enumerate(lines) if l.strip() == f"- name: {name}")
    j = next(n for n in range(i, len(lines)) if lines[n].strip() == "run: |")
    ind = len(lines[j + 1]) - len(lines[j + 1].lstrip())
    out = []
    for l in lines[j + 1:]:
        if l.strip() and len(l) - len(l.lstrip()) < ind:
            break
        out.append(l[ind:])
    return "\n".join(out) + "\n"


CID = next(f[:-5] for f in sorted(os.listdir(os.path.join(ROOT, "problems")))
           if json.load(open(os.path.join(ROOT, "problems", f), encoding="utf-8"))["verify"] == "certified")
SHA = "c" * 40
D = f"evidence/{CID}/alice-1"
FAKE_GH = r'''#!/usr/bin/env python3
import json, os, sys
a = sys.argv[1:]
fx = os.environ["FIXTURES"]
if a[:1] == ["api"] and any(x.endswith("/files") for x in a):
    print(open(os.path.join(fx, "files.tsv")).read(), end="")
elif a[:1] == ["api"] and "/pulls/" in a[1]:
    print(open(os.path.join(fx, "pr.json")).read())
elif a[:2] == ["run", "download"]:
    d = a[a.index("-D") + 1]
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "verdict.json"), "w").write(open(os.path.join(fx, "verdict.json")).read())
else:
    sys.exit("unexpected gh call: %r" % (a,))
'''

script = step_script("Validate a proof or a reproducible certified computation")
ok('CERTIFIED_REVIEW: ${{ vars.BIOLOGY_CERTIFIED_REVIEW }}' in open(WF, encoding="utf-8").read(), "the switch is a repository variable")
for mode in ("", "human", "automatic", "Human", "humans", "automatc", " "):
    with tempfile.TemporaryDirectory() as tmp:
        work, fx, bin_ = (os.path.join(tmp, x) for x in ("work", "fx", "bin"))
        for d in (work, fx, bin_):
            os.makedirs(d)
        shutil.copytree(os.path.join(ROOT, "problems"), os.path.join(work, "problems"))
        shutil.copytree(os.path.join(ROOT, "tools"), os.path.join(work, "tools"))
        subprocess.run(["git", "init", "-q", "-b", "main", work], check=True)
        subprocess.run(["git", "-C", work, "add", "-A"], check=True)
        subprocess.run(["git", "-C", work, "-c", "user.name=t", "-c", "user.email=t@example.invalid", "commit", "-q", "-m", "main"], check=True)
        json.dump({"state": "open", "draft": False, "head": {"sha": SHA}, "base": {"ref": "main", "repo": {"default_branch": "main"}},
                   "changed_files": 3, "user": {"login": "alice"}, "title": f"Biology result: {CID}", "body": "EXAMPLE"},
                  open(os.path.join(fx, "pr.json"), "w"))
        open(os.path.join(fx, "files.tsv"), "w").write("".join(f"added\t{D}/{f}\t\n" for f in ("run.py", "claim.json", "README.md")))
        json.dump({"head_sha": SHA, "problem": CID, "contract": "certified", "dir": D, "author": "alice", "verdict": "reproducible"},
                  open(os.path.join(fx, "verdict.json"), "w"))
        open(os.path.join(bin_, "gh"), "w").write(FAKE_GH)
        os.chmod(os.path.join(bin_, "gh"), 0o755)
        out = os.path.join(tmp, "out")
        open(out, "w").close()
        env = dict(os.environ, PATH=bin_ + os.pathsep + os.environ["PATH"], FIXTURES=fx, GITHUB_OUTPUT=out, GH_TOKEN="x",
                   REPO="example/biology", SHA=SHA, RUN_ID="5", RUN_PRS=json.dumps([{"number": 12}]), HEAD_REPO="alice/biology",
                   HEAD_BRANCH="b", OWN_RUN="6", CERTIFIED_REVIEW=mode)
        p = subprocess.run(["bash", "-c", script], cwd=work, env=env, capture_output=True, text=True)
        ok(p.returncode == 0, f"decide runs (switch {mode!r})" + ("" if p.returncode == 0 else f": {(p.stdout + p.stderr)[-400:]}"))
        ticket = os.path.join(work, "ticket", "ticket.json")
        if mode not in ("", "automatic"):   # "human", and any unknown value (a typo) fails closed
            ok(not os.path.exists(ticket) and "ticket=1" not in open(out).read(), f"switch {mode!r}: no merge ticket for a certified computation")
            ok("maintainer" in open(os.path.join(work, "decision.txt")).read(), f"switch {mode!r}: the commit status says a maintainer merges it")
            if mode != "human":
                ok("unknown value" in p.stdout, f"switch {mode!r}: the log says the unknown value is treated as human")
        else:
            ok(os.path.exists(ticket) and json.load(open(ticket))["kind"] == "evidence" and "ticket=1" in open(out).read(),
               f"switch {mode or 'unset'}: a reproducible certified computation gets its merge ticket, as before")

print(f"\n{'FAILED' if FAIL else 'all passed'} ({FAIL} failures)")
sys.exit(1 if FAIL else 0)
