#!/usr/bin/env python3
"""Tests of tools/biology_writer.py (the one writer of main: merge tickets, then results.json) and tools/biology_cap.py
(the per-author cap), on throw-away git repositories with a fake `gh`. No network.
Run: python3 -I tests/test_biology_writer.py
Every proof, program and pull request here is a clearly marked EXAMPLE, not a contribution."""
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import biology_cap as cap  # noqa: E402
import biology_writer as bw  # noqa: E402

FAIL = 0


def ok(cond, name):
    global FAIL
    print(("ok   " if cond else "FAIL ") + name)
    FAIL += not cond


# --- refusals
ok(bw.push_refusal(" ! [rejected]        HEAD -> main (fetch first)") == "race", "push: fetch first is a race")
ok(bw.push_refusal("! [remote rejected] HEAD -> main (cannot lock ref 'refs/heads/main': is at 1 but expected 2)") == "race", "push: cannot lock ref is a race")
ok(bw.push_refusal("! [rejected] HEAD -> main (non-fast-forward)") == "race", "push: non-fast-forward is a race")
ok(bw.push_refusal("remote: error: GH006: Protected branch update failed for refs/heads/main.") == "closed", "push: a protected branch closes main")
ok(bw.push_refusal("fatal: unable to access 'https://github.com/x/y/': The requested URL returned error: 403") == "closed", "push: 403 is a setting, not a hiccup")
ok(bw.push_refusal("error: RPC failed; HTTP 502 curl 22") == "transient", "push: a 502 is transient")
ok(bw.push_refusal("", rc=124) == "transient", "push: a timeout is transient")
ok(bw.push_refusal("remote: error: GH013: Repository rule violations found") == "closed", "push: a ruleset closes main")
ok(bw.push_refusal("something new") == "transient", "push: an unknown refusal is tried again")
ok(bw.merge_refusal("GraphQL: Base branch was modified. Review and try the merge again. (mergePullRequest)") == "retry", "merge: base branch modified is retried")
ok(bw.merge_refusal("GraphQL: Head branch was modified. Review and try the merge again. (mergePullRequest)") == "final", "merge: a push after the validation is final")
ok(bw.merge_refusal("Pull request #4 is not mergeable: the merge commit cannot be cleanly created.") == "final", "merge: a conflict is final")
ok(bw.merge_refusal("Pull request #4 was already merged") == "final", "merge: already merged is final")
ok(bw.merge_refusal("HTTP 502: Bad Gateway") == "retry", "merge: a 502 is retried")
ok(bw.merge_refusal("API rate limit exceeded for installation ID 1") == "later", "merge: the rate limit stops the run, tickets kept")
ok(bw.merge_refusal("GraphQL: Resource not accessible by integration (mergePullRequest)") == "later", "merge: a token without merge rights keeps the tickets")

# --- debounce
ok(bw.should_publish(1000, None, 990, 60, 300), "debounce: nothing merged in this run yet: publish at once")
ok(not bw.should_publish(1000, 980, 900, 60, 300), "debounce: a merge 20 s ago, results 100 s old: wait")
ok(bw.should_publish(1000, 930, 900, 60, 300), "debounce: quiet for 70 s: publish")
ok(bw.should_publish(1000, 995, 690, 60, 300), "debounce: merges keep coming, results 310 s old: publish anyway")

# --- tickets
REPO_ID = "4242"
NOW = time.time()


def zip_of(obj, name="ticket.json"):
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w") as z:
        z.writestr(name, obj if isinstance(obj, str) else json.dumps(obj))
    return b.getvalue()


STMT_TEXT = "-- EXAMPLE statement\n"
STMT_SHA = hashlib.sha256(STMT_TEXT.encode()).hexdigest()


def ticket(pr, what, pid, kind, run_id, sha=None, **kw):
    t = {"pr": pr, "sha": sha or f"{pr:040x}", "kind": kind, "id": pid, "what": what, "run_id": run_id,
         "subject": f"Biology result: {pid} (#{pr})", "created": int(NOW) - 10,
         "body": f"Contribution: {what}\nAuthor: alice\nLease: none\nAgent: claude-code\nModel: claude-opus-5-5"}
    if kind == "proof":
        t["statement"] = STMT_SHA
    t.update(kw)
    return t


def art(aid, run_id, branch="main", head_repo=REPO_ID, name="merge-ticket"):
    return {"id": aid, "name": name, "expired": False, "created_at": "2026-12-09T10:00:00Z",
            "workflow_run": {"id": run_id, "repository_id": int(REPO_ID), "head_repository_id": int(head_repo), "head_branch": branch}}


GOOD = ticket(3, "proofs/abc-def.lean", "abc-def", "proof", 77)
t, why = bw.parse_ticket(art(1, 77), zip_of(GOOD), REPO_ID, NOW, 3600)
ok(t and t["pr"] == 3 and t["artifact_id"] == 1, "ticket: a ticket from a run of main is read")
ok(bw.parse_ticket(art(1, 77, head_repo="999"), zip_of(GOOD), REPO_ID, NOW, 3600)[0] is None, "ticket: one from a fork's run is refused")
ok(bw.parse_ticket(art(1, 77, branch="feature"), zip_of(GOOD), REPO_ID, NOW, 3600)[0] is None, "ticket: one from a pull request branch's run is refused")
ok(bw.parse_ticket(art(1, 78), zip_of(GOOD), REPO_ID, NOW, 3600)[1] == "the ticket names another run", "ticket: bound to the run that wrote it")
ok(bw.parse_ticket(art(1, 77), zip_of(dict(GOOD, subject="Biology result: abc-def (#4)")), REPO_ID, NOW, 3600)[0] is None, "ticket: subject must match")
ok(bw.parse_ticket(art(1, 77), zip_of(dict(GOOD, body="Author: x\n<script>")), REPO_ID, NOW, 3600)[0] is None, "ticket: body lines whitelisted")
ok(bw.parse_ticket(art(1, 77), zip_of(dict(GOOD, what="proofs/other-one.lean")), REPO_ID, NOW, 3600)[0] is None, "ticket: kind, id and path agree")
ok(bw.parse_ticket(art(1, 77), zip_of(dict(GOOD, created=int(NOW) - 7200)), REPO_ID, NOW, 3600)[1] == "stale ticket", "ticket: a stale ticket is dropped")
ok(bw.parse_ticket(art(1, 77), zip_of("not json"), REPO_ID, NOW, 3600)[0] is None, "ticket: unreadable refused")
ok(bw.parse_ticket(art(1, 77), b"garbage", REPO_ID, NOW, 3600)[0] is None, "ticket: not a zip refused")
NOSTMT = {k: v for k, v in GOOD.items() if k != "statement"}
ok(bw.parse_ticket(art(1, 77), zip_of(NOSTMT), REPO_ID, NOW, 3600)[1] == "no statement fingerprint", "round 4: a proof ticket names the statement it was checked against")
ok(bw.parse_ticket(art(1, 77), zip_of(dict(GOOD, statement="abc")), REPO_ID, NOW, 3600)[0] is None, "round 4: the statement fingerprint is a sha256")

# --- per-author cap
items = [{"number": n, "user": {"login": "Alice"}, "pull_request": {}} for n in range(1, 12)] + \
        [{"number": 50, "user": {"login": "alice"}}, {"number": 3, "user": {"login": "bob"}, "pull_request": {}}]
ok(cap.over_cap(items, "alice", 10) == [], "cap: the 10th open pull request is checked")
ok(cap.over_cap(items, "alice", 11) == list(range(1, 11)), "cap: the 11th waits (10 older ones open)")
ok(cap.over_cap(items, "bob", 99) == [], "cap: another author's pull requests do not count")
ok(cap.over_cap(items[:5], "alice", 99) == [], "cap: issues are not pull requests")
r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools", "biology_cap.py"), "--author", "alice", "--pr", "12"],
                   input=json.dumps(items), capture_output=True, text=True)
ok(r.returncode == 1 and "11 older open pull requests" in r.stdout, "cap: the command says why")
r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools", "biology_cap.py"), "--author", "alice", "--pr", "12"],
                   input='{"message": "API rate limit exceeded"}', capture_output=True, text=True)
ok(r.returncode == 2, "cap: an unreadable listing is not enforced (exit 2)")

# --- the writer on a throw-away origin
probs = {}
for f in sorted(os.listdir(os.path.join(ROOT, "problems"))):
    p = json.load(open(os.path.join(ROOT, "problems", f), encoding="utf-8"))
    probs.setdefault(p["verify"], p)
CID, LID = probs["certified"]["id"], probs["lean"]["id"]
LID2 = sorted(f[:-5] for f in os.listdir(os.path.join(ROOT, "problems"))
              if json.load(open(os.path.join(ROOT, "problems", f), encoding="utf-8"))["verify"] == "lean" and f[:-5] != LID)[0]
README = "EXAMPLE ONLY. " + "x" * 220
ENV = dict(os.environ, GIT_AUTHOR_NAME="x", GIT_COMMITTER_NAME="x", GIT_AUTHOR_EMAIL="x@example.com", GIT_COMMITTER_EMAIL="x@example.com")
for k in ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE"):
    ENV.pop(k, None)


def git(d, *a):
    return subprocess.run(["git", "-C", d, *a], check=True, capture_output=True, text=True, env=ENV).stdout


def write(d, files):
    for path, text in files.items():
        full = os.path.join(d, path)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        open(full, "w", encoding="utf-8").write(text)


class FakeGH:
    """artifacts list / zip / delete and `pr merge`, a merge being a squash commit pushed to origin by `maint`."""

    def __init__(self, maint, arts, prs):
        self.maint, self.arts, self.prs, self.calls, self.refuse = maint, arts, prs, [], {}
        self.base = {}  # pull request -> the branch it targets now (default main)

    def __call__(self, args, stdin=None):
        self.calls.append(args)
        if args[:1] == ["api"] and args[1] == "-X" and args[2] == "DELETE":
            aid = int(args[3].rsplit("/", 1)[1])
            self.arts = {k: v for k, v in self.arts.items() if k != aid}
            return 0, b"", ""
        if args[:1] == ["api"] and "/artifacts?" in args[1]:
            return 0, json.dumps({"artifacts": [a for a, _ in self.arts.values()]}).encode(), ""
        if args[:1] == ["api"] and "/pulls/" in args[1]:
            n = int(args[1].rsplit("/", 1)[1])
            merged = n in getattr(self, "merged_prs", set())
            return 0, json.dumps({"state": "closed" if merged else "open", "merged": merged, "base": {"ref": self.base.get(n, "main")}, "head": {"sha": f"{n:040x}"}}).encode(), ""
        if args[:1] == ["api"] and args[1].endswith("/zip"):
            return 0, self.arts[int(args[1].split("/")[-2])][1], ""
        if args[:2] == ["pr", "merge"]:
            n = int(args[2])
            if self.refuse.get(n):
                why = self.refuse[n].pop(0)
                if why.startswith("MERGED+"):   # GitHub merged it but answered with an error
                    self.merged_prs = getattr(self, "merged_prs", set()) | {n}
                    write(self.maint, self.prs[n]); git(self.maint, "add", "-A")
                    git(self.maint, "commit", "-q", "-m", args[args.index("--subject") + 1]); git(self.maint, "push", "-q", "origin", "HEAD:main")
                    return 1, b"", why[len("MERGED+"):]
                return 1, b"", why
            subject = args[args.index("--subject") + 1]
            body = open(args[args.index("--body-file") + 1], encoding="utf-8").read()
            write(self.maint, self.prs[n])
            git(self.maint, "add", "-A")
            git(self.maint, "commit", "-q", "-m", subject, "-m", body)
            git(self.maint, "push", "-q", "origin", "HEAD:main")
            return 0, b"", ""
        return 1, b"", f"unexpected gh call {args}"


class Clock:
    def __init__(self):
        self.t = time.time()

    def __call__(self):
        return self.t

    def sleep(self, s):
        self.t += s


with tempfile.TemporaryDirectory() as tmp:
    origin, work, maint = (os.path.join(tmp, x) for x in ("origin.git", "work", "maint"))
    subprocess.run(["git", "init", "-q", "--bare", "-b", "main", origin], check=True, env=ENV)
    subprocess.run(["git", "clone", "-q", origin, maint], check=True, env=ENV, capture_output=True)
    shutil.copytree(os.path.join(ROOT, "problems"), os.path.join(maint, "problems"))
    write(maint, {"results.json": json.dumps({"_doc": "x", "results": []}) + "\n", f"Statements/{LID}.lean": STMT_TEXT,
                  f"Statements/{LID2}.lean": "-- EXAMPLE statement, corrected after the check\n"})
    git(maint, "add", "-A"); git(maint, "commit", "-q", "-m", "init"); git(maint, "push", "-q", "origin", "HEAD:main")
    subprocess.run(["git", "clone", "-q", origin, work], check=True, env=ENV, capture_output=True)

    D = f"evidence/{CID}/alice-1"
    prs = {3: {f"proofs/{LID}.lean": "-- EXAMPLE proof\n"}, 4: {f"proofs/{LID}.lean": "-- EXAMPLE other proof\n"},
           20: {f"proofs/{LID2}.lean": "-- EXAMPLE proof of the old statement\n"},
           5: {f"{D}/run.py": "print('{\"interval\": [\"1/3\", \"1/2\"]}')\n", f"{D}/claim.json": '{"interval": ["1/4", "1/2"]}', f"{D}/README.md": README}}
    arts = {
        11: (art(11, 105), zip_of(ticket(5, D, CID, "evidence", 105))),
        12: (art(12, 104), zip_of(ticket(4, f"proofs/{LID}.lean", LID, "proof", 104))),  # same proof as #3: second
        13: (art(13, 103), zip_of(ticket(3, f"proofs/{LID}.lean", LID, "proof", 103))),
        14: (art(14, 107, head_repo="999"), zip_of(ticket(7, f"proofs/{LID}.lean", LID, "proof", 107))),  # a fork's forgery
        15: (art(15, 106), zip_of(ticket(6, f"proofs/{LID}.lean", LID, "proof", 999))),  # names another run
        16: (art(16, 108), zip_of(ticket(10, "proofs/zzz-retargeted.lean", "zzz-retargeted", "proof", 108))),  # retargeted
        17: (art(17, 109), zip_of(ticket(20, f"proofs/{LID2}.lean", LID2, "proof", 109))),  # statement changed since the check
    }
    gh = FakeGH(maint, arts, prs)
    gh.base[10] = "desk-index"  # the author moved the validated pull request to another branch of the repository
    gh.refuse[5] = ["GraphQL: Base branch was modified. Review and try the merge again. (mergePullRequest)"]
    clock, logs = Clock(), []
    w = bw.Writer(work, "example/biology", REPO_ID, env={"WRITER_QUIET": "60", "WRITER_MAX_DELAY": "300", "WRITER_POLL": "30"},
                  gh=gh, clock=clock, sleep=clock.sleep, log=logs.append)
    w.run()
    git(maint, "pull", "-q", "origin", "main")
    subjects = git(maint, "log", "--format=%s", "main").splitlines()
    ok(w.merged == [3, 5], f"merged oldest pull request first, after GitHub's transient refusal (got {w.merged})")
    ok(w.left == [4, 10, 20], f"the second proof of a problem is left: the first valid one won; a retargeted one too; one checked against an older statement too (got {w.left})")
    ok(not any(c[:3] == ["pr", "merge", "20"] for c in gh.calls), "round 4: a proof checked against an older statement is never merged")
    ok(any(c[:1] == ["api"] and any(x.endswith(f"/statuses/{20:040x}") for x in c) and any("changed since the check" in x for x in c) for c in gh.calls),
       "round 4: its author is told to re-run the check (commit status)")
    ok(not any(c[:3] == ["pr", "merge", "10"] for c in gh.calls), "round 2: a pull request retargeted away from main is never merged")
    ok(not any(c[:1] == ["api"] and c[1].endswith("/artifacts/14/zip") for c in gh.calls),
       "round 2: a fork's merge-ticket artifact is not even downloaded")
    ok(subjects[:3] == ["results.json: regenerated from main [skip ci]", f"Biology result: {CID} (#5)", f"Biology result: {LID} (#3)"],
       f"one results.json commit for the batch, after the merges (got {subjects[:4]})")
    ok(set(gh.arts) == {14}, "decided tickets deleted, a foreign artifact left alone")
    res = json.load(open(os.path.join(maint, "results.json")))["results"]
    ok([(r["path"], r["pr"], r["by"]) for r in res if r["verify"] == "certified"] == [(f"{D}/", 5, ["alice"])], "results.json lists the merged computation")
    ok([(r["problem"], r["pr"]) for r in res if r["verify"] == "lean"] == [(LID, 3)], "results.json lists the merged proof (its statement is on main)")
    merge_calls = [c for c in gh.calls if c[:2] == ["pr", "merge"]]
    ok(all("--match-head-commit" in c and "--squash" in c for c in merge_calls), "every merge is a squash bound to the validated head")
    ok(any("quiet" in l or "results.json updated" in l for l in logs) and w.published == 1, "results.json published once")

    # nothing to do: a run publishes nothing and stops
    w2 = bw.Writer(work, "example/biology", REPO_ID, env={}, gh=FakeGH(maint, {}, {}), clock=clock, sleep=clock.sleep, log=logs.append)
    w2.run()
    ok(w2.published == 0 and git(maint, "log", "-1", "--format=%s", "origin/main").strip().startswith("results.json"), "an idle run commits nothing")

    # a race: main moves between the regeneration and the push; the writer fetches, regenerates and pushes again
    hook = os.path.join(work, ".git", "hooks", "pre-push")
    flag = os.path.join(tmp, "raced")
    open(hook, "w").write(f"""#!/bin/sh
[ -e {flag} ] && exit 0
touch {flag}
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE
cd {maint} && mkdir -p evidence/{CID}/bob-1 && printf 'print(1)\\n' > evidence/{CID}/bob-1/run.py \
  && printf '{{"interval": ["0", "1"]}}' > evidence/{CID}/bob-1/claim.json && printf '{README}' > evidence/{CID}/bob-1/README.md \
  && git add -A && git -c user.name=x -c user.email=x@example.com commit -q -m "Biology result: {CID} (#9)" && git push -q origin HEAD:main
""")
    os.chmod(hook, 0o755)
    write(maint, {f"notes/{CID}/carol-1.md": "EXAMPLE note"})
    write(maint, {f"evidence/{CID}/carol-1/run.py": "print(1)\n", f"evidence/{CID}/carol-1/claim.json": '{"interval": ["0", "1"]}', f"evidence/{CID}/carol-1/README.md": README})
    git(maint, "add", "-A"); git(maint, "commit", "-q", "-m", f"Biology result: {CID} (#8)"); git(maint, "push", "-q", "origin", "HEAD:main")
    w3 = bw.Writer(work, "example/biology", REPO_ID, env={}, gh=FakeGH(maint, {}, {}), clock=clock, sleep=clock.sleep, log=logs.append)
    w3.run(merging=False)
    git(maint, "pull", "-q", "origin", "main")
    log = git(maint, "log", "--format=%s", "main").splitlines()
    res = json.load(open(os.path.join(maint, "results.json")))["results"]
    ok(os.path.exists(flag) and log[0].startswith("results.json") and log[1] == f"Biology result: {CID} (#9)" and log[2] == f"Biology result: {CID} (#8)",
       f"a lost race is fetched, regenerated and pushed again on top, never forced (got {log[:3]})")
    ok(sorted(r["pr"] for r in res if r["verify"] == "certified") == [5, 8, 9], "results.json includes the commit that won the race")
    ok(any("push refused (race)" in l for l in logs), "the race was seen as a race")
    ok(git(origin, "rev-list", "--count", "main").strip() == git(maint, "rev-list", "--count", "main").strip()
       and git(origin, "rev-list", "--merges", "--count", "main").strip() == "0", "history linear, nothing rewritten")

    # BIOLOGY_CERTIFIED_REVIEW=checked: a ticket carries the value its checker re-derived; the writer merges it only while it
    # still beats what main holds (main has lower ends 1/4, 0 and 0 for this problem by now)
    D30, D31 = f"evidence/{CID}/dave-1", f"evidence/{CID}/erin-1"
    # the four files a checked verdict depends on, on main (an EXAMPLE checker file if the repository has none for CID)
    import biology_verify as bv
    for rel in bv.base_paths(CID)[1:]:
        src = os.path.join(ROOT, rel)
        write(maint, {rel: open(src, encoding="utf-8").read() if os.path.exists(src) else "# EXAMPLE checker\n"})
    git(maint, "add", "-A"); git(maint, "commit", "-q", "-m", "EXAMPLE tools"); git(maint, "push", "-q", "origin", "HEAD:main")
    BASE = bv.base_files(maint, CID)
    ok(None not in BASE.values(), "checked: the four files are on main")
    files = lambda d, lo: {f"{d}/run.py": "print(1)\n", f"{d}/claim.json": json.dumps({"interval": [lo, lo]}), f"{d}/README.md": README}
    D32 = f"evidence/{CID}/frank-1"
    prs4 = {30: files(D30, "1/2"), 31: files(D31, "1/4"), 32: files(D32, "9/10")}
    arts4 = {40: (art(40, 130), zip_of(ticket(30, D30, CID, "evidence", 130, checked={"value": "1/2", "cell": None, "side": "lower", "base": BASE}))),
             41: (art(41, 131), zip_of(ticket(31, D31, CID, "evidence", 131, checked={"value": "1/4", "cell": None, "side": "lower", "base": BASE}))),
             42: (art(42, 132), zip_of(ticket(32, D32, CID, "evidence", 132, checked={"value": "9/10", "cell": None, "side": "lower", "base": dict(BASE, **{bv.base_paths(CID)[1]: "0" * 64})})))}
    gh4 = FakeGH(maint, arts4, prs4)
    gh4.refuse = {30: ["GraphQL: Base branch was modified. Review and try the merge again."],   # main moved during the merge
}
    w4 = bw.Writer(work, "example/biology", REPO_ID, env={"WRITER_QUIET": "60", "WRITER_MAX_DELAY": "300", "WRITER_POLL": "30"},
                   gh=gh4, clock=clock, sleep=clock.sleep, log=logs.append)
    w4.run()
    ok(w4.merged == [30] and w4.left == [31, 32], f"checked: refused once (main moved), checked again against a fresh main and merged in the same run; 1/2 beats main's best 1/4 and is merged; 1/4 then no longer beats main and is left; 9/10 checked with another checker is left (got {w4.merged}, {w4.left})")
    ok(any(c[:1] == ["api"] and any(x.endswith(f"/statuses/{32:040x}") for x in c) and any("older problem file or checker" in x for x in c) for c in gh4.calls),
       "checked: a ticket checked with files main no longer has is not merged, even if its value beats main")
    # GitHub merges it but answers with an error: the re-check finds it on main, merged by this very pull request
    D33 = f"evidence/{CID}/gina-1"
    git(maint, "pull", "-q", "origin", "main")
    gh5 = FakeGH(maint, {43: (art(43, 133), zip_of(ticket(33, D33, CID, "evidence", 133, checked={"value": "99/100", "cell": None, "side": "lower", "base": BASE})))},
                 {33: files(D33, "99/100")})
    gh5.refuse = {33: ["MERGED+HTTP 502: Bad Gateway"]}
    w5 = bw.Writer(work, "example/biology", REPO_ID, env={"WRITER_QUIET": "60", "WRITER_MAX_DELAY": "300", "WRITER_POLL": "30"},
                   gh=gh5, clock=clock, sleep=clock.sleep, log=logs.append)
    w5.run()
    ok(w5.merged == [33] and w5.left == [] and not any(c[:1] == ["api"] and any(x.endswith(f"/statuses/{33:040x}") for x in c) and any("failure" in x for x in c) for c in gh5.calls),
       f"checked: merged although GitHub answered with an error: counted as merged, no failure status (got {w5.merged}, {w5.left})")
    ok(any(c[:1] == ["api"] and any(x.endswith(f"/statuses/{31:040x}") for x in c) and any("superseded: main already has a result of at least 1/2" in x for x in c) for c in gh4.calls),
       "checked: its author is told main already has a better result (commit status, main as merged a moment ago)")
    ok(bw.parse_ticket(art(1, 77), zip_of(ticket(5, D, CID, "evidence", 77, checked={"value": "1.5", "cell": None, "side": "lower", "base": BASE})), REPO_ID, NOW, 3600)[1] == "bad checked value"
       and bw.parse_ticket(art(1, 77), zip_of(ticket(5, D, CID, "evidence", 77, checked={"value": "3/2", "cell": "n=4", "side": "sideways", "base": BASE})), REPO_ID, NOW, 3600)[1] == "bad checked value"
       and bw.parse_ticket(art(1, 77), zip_of(ticket(5, D, CID, "evidence", 77, checked={"value": "3/2", "cell": "n=4", "side": "lower", "base": BASE})), REPO_ID, NOW, 3600)[0] is not None
       and bw.parse_ticket(art(1, 77), zip_of(ticket(5, D, CID, "evidence", 77, checked={"value": "3/2", "cell": "n=4", "side": "lower"})), REPO_ID, NOW, 3600)[1] == "bad checked value"
       and bw.parse_ticket(art(1, 77), zip_of(ticket(5, D, CID, "evidence", 77, checked={"value": "3/2", "cell": "n=4", "side": "lower", "base": dict(BASE, x="0" * 64)})), REPO_ID, NOW, 3600)[1] == "bad checked value",
       "checked: the ticket's value, cell, side and four sha256 are whitelisted")

    # outside GitHub Actions, the command refuses to run without --root (it resets a checkout)
    r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools", "biology_writer.py")], capture_output=True, text=True,
                       env={k: v for k, v in os.environ.items() if k != "GITHUB_ACTIONS"})
    ok(r.returncode == 2 and "--root" in r.stderr, "refuses to reset a checkout it was not given")

print(f"\n{'FAILED' if FAIL else 'all passed'} ({FAIL} failures)")
sys.exit(1 if FAIL else 0)
