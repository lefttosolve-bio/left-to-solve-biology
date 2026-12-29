#!/usr/bin/env python3
"""The one writer of main (.github/workflows/writer.yml, concurrency group main-writer): merges the pull requests that
automerge.yml approved, oldest pull request first, then regenerates results.json once for the whole batch.

    python3 -I tools/biology_writer.py [--root DIR] [--branch main] [--no-merge]

Why one writer: a squash merge per pull request and a results.json commit per merge, from parallel jobs, made main a
race (GitHub's "Base branch was modified", git's "fetch first" / "cannot lock ref"); on the mathematics repository the
writers lost to each other all day. Here:
  - automerge.yml (one run per green check, in parallel, reading only its event and the pull request) validates and,
    when a pull request may be merged, leaves a merge ticket: an artifact "merge-ticket" with the pull request, the
    head commit it validated, the commit subject and body; then it starts this workflow;
  - this script (never two at once) takes every ticket, oldest pull request first, merges each with
    --match-head-commit (nothing pushed after the validation can slip in), skips a proof whose Statements/<id>.lean on
    main is no longer the text the check compiled it against (the ticket's sha256), skips one whose proof or evidence folder is
    already on main (the first valid pull request for a problem's proof or a folder wins; nothing is ever replaced or
    rewritten), retries GitHub's transient refusals, and deletes the ticket once decided;
  - results.json is regenerated after a quiet period (no merge for WRITER_QUIET seconds, default 60) or at least
    every WRITER_MAX_DELAY seconds (default 300) while merges keep coming: one commit per batch, never one per merge.
    Its push is never forced: when main moved, it fetches, regenerates on main as it is now and pushes again.

Tickets are trusted only when they come from a run of this repository's main (the artifact's workflow run is on
branch main of this repository and the ticket names that run): a pull request's own workflow cannot forge one. A
ticket older than WRITER_TICKET_HOURS (6) is dropped: re-run the automerge run to validate the pull request again.
A pull request whose merge GitHub refuses for good (closed, draft, conflict, pushed since) is left as it is.

Env: GH_TOKEN, REPO (owner/name), REPO_ID (github.repository_id); WRITER_QUIET, WRITER_MAX_DELAY, WRITER_POLL (30),
WRITER_MAX_RUN (1200 s, then the next run goes on). Outside GitHub Actions --root must be given (it resets that
checkout's branch to the remote's).
"""
import argparse
import hashlib
import io
import json
import os
import random
import re
import subprocess
import sys
import time
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import biology_lease  # noqa: E402
import biology_results  # noqa: E402
import biology_verify  # noqa: E402  (a checked result merges only while it beats main: beats_main)

TICKET = "merge-ticket"
ID = r"[a-z0-9][a-z0-9-]{2,99}"
WHAT_RE = re.compile(rf"(proofs/{ID}\.lean|evidence/{ID}/[A-Za-z0-9-]+-[0-9]+)")
BODY_LINE_RE = re.compile(r"(Contribution|Author|Lease|Agent|Model): [A-Za-z0-9 ._:/@+()\[\],-]{1,120}"
                          r"|Builds-on: (?:#\d{1,7}|[A-Za-z0-9][A-Za-z0-9-]{0,38}-\d{1,4})(?:, (?:#\d{1,7}|[A-Za-z0-9][A-Za-z0-9-]{0,38}-\d{1,4})){0,7}")
SHA_RE = re.compile(r"[0-9a-f]{40}")
STMT_RE = re.compile(r"[0-9a-f]{64}")
COMMIT_MSG = "results.json: regenerated from main [skip ci]"
BOT = ("github-actions[bot]", "41898282+github-actions[bot]@users.noreply.github.com")

# git push refusals (from the mathematics repository's tools/site_batch.sh refusal_kind)
RACE_RE = re.compile(r"fetch first|non-fast-forward|cannot lock ref|incorrect old value|failed to update ref|stale info", re.I)
CLOSED_RE = re.compile(r"GH006|GH013|protected branch|must be made through (a pull request|the merge queue)|merge queue|"
                       r"cannot update this protected ref|required status check|verified signatures|must be signed|"
                       r"code scanning|permission to .* denied|write access to repository not granted|"
                       r"returned error: 40[13]|authentication failed|could not read Username", re.I)
TRANSIENT_RE = re.compile(r"HTTP[/ 0-9.]* 5[0-9][0-9]|error: 5[0-9][0-9]|returned error: 5|internal (server )?error|"
                          r"bad gateway|service unavailable|gateway time-?out|RPC failed|hung up|early EOF|timed? ?out|"
                          r"could not resolve|connection (reset|refused|closed|timed)|temporarily|try again later|"
                          r"unexpected disconnect", re.I)
DECLINED_RE = re.compile(r"declined|GH0[0-9][0-9]|rule violations|push protection|file size limit|large files detected", re.I)
# gh pr merge refusals
MERGE_FINAL_RE = re.compile(r"Head branch was modified|not mergeable|already merged|is closed|still a draft|draft|"
                            r"Could not resolve to a PullRequest|merge conflict|base branch policy|"
                            r"Required status check|review is required", re.I)
# rate limits, and a token without the right to merge (a setting to fix): stop, keep the tickets for the next run
MERGE_LATER_RE = re.compile(r"API rate limit exceeded|rate limit exceeded for|secondary rate limit|"
                            r"was submitted too quickly|not authorized|Resource not accessible", re.I)
MERGE_RETRY_RE = re.compile(r"Base branch was modified|HTTP 5[0-9][0-9]|\b50[0234]\b|timed? ?out|try again later|"
                            r"connection (reset|refused|closed)|unexpected EOF|something went wrong|"
                            r"Internal Server Error|Bad Gateway|Service Unavailable", re.I)


def push_refusal(text, rc=1):
    """race / closed / transient / declined: why `git push` failed (what to do differs)."""
    if RACE_RE.search(text):
        return "race"
    if rc in (124, 137):
        return "transient"
    if CLOSED_RE.search(text):
        return "closed"
    if TRANSIENT_RE.search(text):
        return "transient"
    if DECLINED_RE.search(text):
        return "declined"
    return "transient"  # not recognised: tried again, never blamed on anything


def merge_refusal(text):
    """final (leave the pull request), later (stop now, keep the ticket) or retry (GitHub's transient refusals)."""
    if MERGE_FINAL_RE.search(text):
        return "final"
    if MERGE_LATER_RE.search(text):
        return "later"
    if MERGE_RETRY_RE.search(text):
        return "retry"
    return "final"


def should_publish(now, last_merge, last_publish, quiet, max_delay):
    """Debounce: publish results.json when nothing merged in this run yet (catch up at once), when merges have been
    quiet for `quiet` seconds, or when the last results.json commit is `max_delay` seconds old."""
    if last_merge is None:
        return True
    if now - last_merge >= quiet:
        return True
    return last_publish is None or now - last_publish >= max_delay


def listing_trusted(artifact, repo_id):
    """'' when an artifact listing entry may hold a ticket (a live merge-ticket from a run on this repository's main),
    else why not. Decided from the listing alone, before anything is downloaded: once the repository is public, any fork's
    pull request run can upload artifacts named merge-ticket, and downloading each one would let a flood of them use up
    the run's API budget."""
    wr = artifact.get("workflow_run") or {}
    if artifact.get("name") != TICKET or artifact.get("expired"):
        return "not a live ticket"
    if (wr.get("head_branch") != "main" or str(wr.get("repository_id")) != str(repo_id)
            or str(wr.get("head_repository_id")) != str(repo_id)):
        return "not from a run on this repository's main"
    return ""


def parse_ticket(artifact, data, repo_id, now, max_age):
    """The ticket of an artifact listing entry and its zip bytes, or (None, reason). Never trusts a ticket that does not
    come from a run of this repository's main, or that names another run."""
    wr = artifact.get("workflow_run") or {}
    why = listing_trusted(artifact, repo_id)
    if why:
        return None, why
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            info = z.getinfo("ticket.json")
            if info.file_size > 65536:
                return None, "ticket too large"
            t = json.loads(z.read(info).decode("utf-8"))
    except (KeyError, ValueError, zipfile.BadZipFile, UnicodeDecodeError) as e:
        return None, f"unreadable ticket ({type(e).__name__})"
    if not isinstance(t, dict):
        return None, "not a ticket"
    pr, sha, what, pid = t.get("pr"), t.get("sha"), t.get("what"), t.get("id")
    if not (isinstance(pr, int) and not isinstance(pr, bool) and 0 < pr < 10**8):
        return None, "bad pull request number"
    if t.get("run_id") != wr.get("id"):
        return None, "the ticket names another run"
    if not (isinstance(sha, str) and SHA_RE.fullmatch(sha)):
        return None, "bad head commit"
    if not (isinstance(pid, str) and re.fullmatch(ID, pid) and isinstance(what, str) and WHAT_RE.fullmatch(what)):
        return None, "bad problem or path"
    kind = t.get("kind")
    if not ((kind == "proof" and what == f"proofs/{pid}.lean") or (kind == "evidence" and what.startswith(f"evidence/{pid}/"))):
        return None, "kind and path disagree"
    if t.get("subject") != f"Biology result: {pid} (#{pr})":
        return None, "bad subject"
    # a proof's ticket names the statement it was checked against (sha256 of Statements/<id>.lean): merged only while main
    # still has that text (merge below); a ticket without it predates the rule and is validated again
    if kind == "proof" and not (isinstance(t.get("statement"), str) and STMT_RE.fullmatch(t["statement"])):
        return None, "no statement fingerprint"
    # BIOLOGY_CERTIFIED_REVIEW=checked: the value a trusted checker re-derived, its cell and side, and the sha256 of the four
    # files it was checked with (merge below compares both with main again)
    if "checked" in t:
        c = t["checked"]
        if not (kind == "evidence" and isinstance(c, dict) and set(c) == {"value", "cell", "side", "base"}
                and isinstance(c["base"], dict) and set(c["base"]) == set(biology_verify.base_paths(pid))
                and all(isinstance(h, str) and re.fullmatch(r"[0-9a-f]{64}", h) for h in c["base"].values())
                and isinstance(c["value"], str) and re.fullmatch(r"-?[0-9]{1,200}(/[0-9]{1,200})?", c["value"])
                and (c["cell"] is None or (isinstance(c["cell"], str) and re.fullmatch(r"[A-Za-z0-9_.,=+()-]{1,64}", c["cell"])))
                and c["side"] in ("lower", "upper", "exact")):
            return None, "bad checked value"
    body = t.get("body")
    if not isinstance(body, str) or len(body) > 2000 or not all(BODY_LINE_RE.fullmatch(l) for l in body.splitlines()):
        return None, "bad body"
    created = t.get("created")
    if not isinstance(created, (int, float)) or now - created > max_age:
        return None, "stale ticket"
    t["artifact_id"] = artifact.get("id")
    return t, ""


class Writer:
    def __init__(self, root, repo, repo_id, branch="main", env=None, gh=None, clock=time.time, sleep=time.sleep, log=print):
        env = os.environ if env is None else env
        self.root, self.repo, self.repo_id, self.branch = root, repo, repo_id, branch
        self.quiet = float(env.get("WRITER_QUIET", 60))
        self.max_delay = float(env.get("WRITER_MAX_DELAY", 300))
        self.poll = float(env.get("WRITER_POLL", 30))
        self.max_run = float(env.get("WRITER_MAX_RUN", 1200))
        self.max_age = float(env.get("WRITER_TICKET_HOURS", 6)) * 3600
        self.gh_run = gh or self._gh
        self.clock, self.sleep, self.log = clock, sleep, log
        self.merged, self.left, self.published = [], [], 0

    # ---- plumbing
    @staticmethod
    def _gh(args, stdin=None):
        try:
            p = subprocess.run(["gh", *args], input=stdin, capture_output=True, timeout=90)
            return p.returncode, p.stdout, p.stderr.decode("utf-8", "replace")
        except subprocess.TimeoutExpired:
            return 124, b"", "timed out"

    def git(self, *args, check=True):
        p = subprocess.run(["git", "-C", self.root, *args], capture_output=True, text=True, timeout=300)
        if check and p.returncode:
            raise RuntimeError(f"git {' '.join(args)}: {p.stderr.strip()}")
        return p

    def fetch(self):
        for i in range(4):
            p = self.git("fetch", "-q", "origin", f"+refs/heads/{self.branch}:refs/remotes/origin/{self.branch}", check=False)
            if p.returncode == 0:
                return
            self.log(f"fetch failed (attempt {i + 1}): {p.stderr.strip()[:300]}")
            self.sleep(5 * (i + 1))
        raise RuntimeError("could not fetch main")

    def on_main(self, what):
        """Is this proof file or evidence folder already on main (as last fetched)?"""
        return bool(self.git("ls-tree", "--name-only", f"origin/{self.branch}", "--", what).stdout.strip())

    def sha256_on_main(self, path):
        """sha256 of main's `path` (as last fetched), or None when main has none."""
        p = subprocess.run(["git", "-C", self.root, "show", f"origin/{self.branch}:{path}"], capture_output=True, timeout=120)
        return hashlib.sha256(p.stdout).hexdigest() if p.returncode == 0 else None

    def statement_on_main(self, pid):
        """sha256 of main's Statements/<id>.lean (as last fetched), or None when main has none."""
        p = subprocess.run(["git", "-C", self.root, "show", f"origin/{self.branch}:Statements/{pid}.lean"],
                           capture_output=True, timeout=120)
        return hashlib.sha256(p.stdout).hexdigest() if p.returncode == 0 else None

    # ---- tickets
    def tickets(self):
        """Every trusted ticket, one per pull request (its newest), oldest pull request first; untrusted ones ignored."""
        arts = []
        for page in range(1, 6):
            rc, out, err = self.gh_run(["api", f"repos/{self.repo}/actions/artifacts?name={TICKET}&per_page=100&page={page}"])
            if rc:
                self.log(f"could not list merge tickets: {err.strip()[:300]}")
                break
            got = json.loads(out or b"{}").get("artifacts", [])
            arts += got
            if len(got) < 100:
                break
        now, best = self.clock(), {}
        for a in arts:
            if listing_trusted(a, self.repo_id):
                continue  # a fork's artifact (or an expired one): never downloaded, never deleted
            rc, data, err = self.gh_run(["api", f"repos/{self.repo}/actions/artifacts/{int(a['id'])}/zip"])
            if rc:
                self.log(f"could not read ticket {a.get('id')}: {err.strip()[:200]}")
                continue
            t, why = parse_ticket(a, data, self.repo_id, now, self.max_age)
            if not t:
                self.log(f"ticket {a.get('id')} ignored: {why}")
                if why != "not from a run on this repository's main":
                    self.delete(a.get("id"))  # ours (from a run of main) and never valid: deleted; others left alone
                continue
            old = best.get(t["pr"])
            if old and old["created"] >= t["created"]:
                self.delete(t["artifact_id"])
                continue
            if old:
                self.delete(old["artifact_id"])
            best[t["pr"]] = t
        return [best[k] for k in sorted(best)]

    def delete(self, artifact_id):
        if artifact_id is None:
            return
        rc, _, err = self.gh_run(["api", "-X", "DELETE", f"repos/{self.repo}/actions/artifacts/{int(artifact_id)}"])
        if rc:
            self.log(f"could not delete ticket {artifact_id}: {err.strip()[:200]}")

    def status(self, sha, state, description):
        """The writer's decision as commit status biology/writer on the pull request's head: what an agent reads (gh api
        repos/<repo>/commits/<sha>/status) instead of guessing from a pull request left open. Never fails the run."""
        rc, _, err = self.gh_run(["api", "-X", "POST", f"repos/{self.repo}/statuses/{sha}", "-f", f"state={state}",
                                  "-f", "context=biology/writer", "-f", f"description={description[:139]}"])
        if rc:
            self.log(f"could not set the commit status on {sha[:12]}: {err.strip()[:200]}")

    def merge(self, t, again=0):
        """merged / final / later. A checked or proof ticket that GitHub asks to retry is checked again against a fresh
        main before the next attempt (at most 4 times in this run), never merged on the old checks."""
        if self.on_main(t["what"]):
            # this very pull request may be what put it there (a merge that answered with an error, then retried or
            # re-checked): merged, not superseded
            rc, out, _ = self.gh_run(["api", f"repos/{self.repo}/pulls/{int(t['pr'])}"])
            try:
                pr = json.loads(out or b"{}") if rc == 0 else {}
            except ValueError:
                pr = {}
            if pr.get("merged") is True and (pr.get("head") or {}).get("sha") == t["sha"] and (pr.get("base") or {}).get("ref") == self.branch:
                self.log(f"#{t['pr']}: already merged by this run's earlier attempt")
                return "merged"
            self.log(f"#{t['pr']}: {t['what']} is already on main (an earlier pull request was first): left as it is")
            self.status(t["sha"], "failure", f"superseded: {t['what']} is already on main (an earlier pull request was first)")
            return "final"
        proof = re.fullmatch(rf"proofs/({ID})\.lean", str(t.get("what", "")))
        if (proof or t.get("kind") == "proof") and (not proof or self.statement_on_main(proof.group(1)) != t.get("statement")):
            pid = proof.group(1) if proof else "?"
            self.log(f"#{t['pr']}: Statements/{pid}.lean changed since the check: not merged")
            self.status(t["sha"], "failure", f"not merged: Statements/{pid}.lean changed since the check; re-run the check")
            return "final"
        c = t.get("checked")
        if c:
            now_base = {p: self.sha256_on_main(p) for p in c["base"]}
            if now_base != c["base"]:
                self.log(f"#{t['pr']}: its problem file or checker changed on main since the check: not merged")
                self.status(t["sha"], "failure", "not merged: checked against an older problem file or checker; re-run the check")
                return "final"
            try:
                held = biology_verify.main_claims(self.root, f"origin/{self.branch}", t["id"])
            except biology_verify.MainUnreadable as e:
                self.log(f"#{t['pr']}: main's results could not be read ({e}): tried again later")
                return "later"
            ok, why = biology_verify.beats_main(c["value"], c["cell"], c["side"], held)
            if not ok:
                self.log(f"#{t['pr']}: {why}: not merged")
                self.status(t["sha"], "failure", f"superseded: {why}")
                return "final"
        # The pull request as it is now: still open, still at the validated head and still against main. --match-head-commit
        # covers the head only; an author can retarget a pull request to another branch after its validation (any branch
        # of this repository: desk-index, a maintainer's work branch), and `gh pr merge` would merge it there.
        rc, out, err = self.gh_run(["api", f"repos/{self.repo}/pulls/{int(t['pr'])}"])
        if rc:
            self.log(f"#{t['pr']}: could not read the pull request: {err.strip()[:200]}")
            return "later"
        try:
            pr = json.loads(out or b"{}")
            state, base, head = pr.get("state"), (pr.get("base") or {}).get("ref"), (pr.get("head") or {}).get("sha")
        except (ValueError, AttributeError):
            state = base = head = None
        if state != "open" or base != self.branch or head != t["sha"]:
            why = (f"not merged: the pull request is {state or 'unreadable'}, against {base or '?'}, at "
                   f"{(head or '?')[:12]} (validated: open, against {self.branch}, at {t['sha'][:12]})")
            self.log(f"#{t['pr']}: {why}")
            self.status(t["sha"], "failure", why)
            return "final"
        body = os.path.join(self.root, ".git", f"writer-body-{t['pr']}.txt")
        with open(body, "w", encoding="utf-8") as f:
            # a ticket made before automerge.yml cut the lease down may carry a whole lease id (a credential): never
            # into a public commit (tools/biology_lease.py)
            f.write(biology_lease.redact_body(t["body"]) + "\n")
        try:
            for attempt in range(1, 6):
                rc, out, err = self.gh_run(["pr", "merge", str(t["pr"]), "--repo", self.repo, "--squash",
                                            "--match-head-commit", t["sha"], "--subject", t["subject"], "--body-file", body])
                if rc == 0:
                    return "merged"
                text = (out.decode("utf-8", "replace") if isinstance(out, bytes) else str(out)) + "\n" + err
                kind = merge_refusal(text)
                self.log(f"#{t['pr']}: merge refused ({kind}, attempt {attempt}): {text.strip()[:300]}")
                if kind == "retry" and (t.get("checked") or t.get("kind") == "proof"):
                    # main may have moved: fetch it and run every check above again before the next attempt
                    if again >= 4:
                        return "later"
                    self.sleep(min(60, 4 * 2 ** (again + 1)) + random.uniform(0, 3))
                    self.fetch()
                    break
                if kind == "final":
                    self.status(t["sha"], "failure", "GitHub refused the merge (closed, draft, conflict or pushed since): "
                                + re.sub(r"\s+", " ", text.strip())[:60])
                if kind != "retry":
                    return kind
                self.sleep(min(60, 4 * 2 ** attempt) + random.uniform(0, 3))
            else:
                return "later"
        finally:
            os.remove(body)
        return self.merge(t, again + 1)   # (outside the try: it writes its own body file)

    def drain(self):
        """Merge every ticket. Returns (merged, stop): stop when GitHub asked to come back later."""
        n = 0
        tickets = self.tickets()
        if tickets:
            self.fetch()
        for t in tickets:
            r = self.merge(t)
            if r == "merged":
                n += 1
                self.merged.append(t["pr"])
                self.log(f"merged #{t['pr']} ({t['kind']} {t['what']})")
                self.status(t["sha"], "success", f"merged into main: {t['what']}")
                self.delete(t["artifact_id"])
                self.fetch()
            elif r == "final":
                self.left.append(t["pr"])
                self.delete(t["artifact_id"])
            else:
                self.log("GitHub asks to come back later: the remaining tickets wait for the next run")
                return n, True
        return n, False

    # ---- results.json
    def last_publish(self):
        out = self.git("log", "-1", "--format=%ct", f"origin/{self.branch}", "--", "results.json", check=False).stdout.strip()
        return float(out) if out.isdigit() else None

    def publish(self):
        """Regenerate results.json from main as it is now and push it; never forced. True when main is up to date."""
        races = transient = 0
        while True:
            self.fetch()
            # main as it is now; a commit of ours that lost a race is dropped here (and made again below)
            self.git("checkout", "-q", "-f", "-B", self.branch, f"origin/{self.branch}")
            text = biology_results.render(self.root)
            path = os.path.join(self.root, "results.json")
            old = open(path, encoding="utf-8").read() if os.path.isfile(path) else None
            if text == old:
                self.log("results.json is up to date")
                return True
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            self.git("add", "results.json")
            self.git("-c", f"user.name={BOT[0]}", "-c", f"user.email={BOT[1]}", "commit", "-q", "-m", COMMIT_MSG)
            p = self.git("push", "-q", "origin", f"HEAD:refs/heads/{self.branch}", check=False)
            if p.returncode == 0:
                self.published += 1
                self.log(f"results.json updated ({len(json.loads(text)['results'])} entries)")
                return True
            kind = push_refusal(p.stderr + p.stdout, p.returncode)
            self.log(f"push refused ({kind}): {p.stderr.strip()[:300]}")
            if kind == "race":
                races += 1
                if races > 10:
                    raise RuntimeError("main kept moving during ten attempts: results.json not pushed")
                self.sleep(random.uniform(0, 2))
            elif kind == "transient":
                transient += 1
                if transient > 3:
                    raise RuntimeError("GitHub refused the push four times: results.json not pushed")
                self.sleep(10 * transient)
            elif kind == "closed":
                raise RuntimeError("main refuses pushes from GitHub Actions (branch protection or a ruleset): allow "
                                   "github-actions[bot] to push to main, or results.json cannot be kept up to date")
            else:
                raise RuntimeError("the push of results.json was declined")

    # ---- the loop
    def run(self, merging=True):
        start = self.clock()
        dirty, last_merge = True, None  # at start results.json may be stale (a maintainer's merge, a lost dispatch)
        self.fetch()
        last_publish = self.last_publish()
        while True:
            n, stop = self.drain() if merging else (0, False)
            if n:
                dirty, last_merge = True, self.clock()
            now = self.clock()
            if dirty and (stop or now - start >= self.max_run or should_publish(now, last_merge, last_publish, self.quiet, self.max_delay)):
                self.publish()
                dirty, last_publish, last_merge = False, self.clock(), None
                if stop or now - start >= self.max_run:
                    break
                continue  # tickets may have come while publishing
            if (not dirty and not n) or stop or now - start >= self.max_run:
                break
            self.sleep(self.poll)
        self.log(f"done: merged {len(self.merged)} {self.merged}, left {len(self.left)} {self.left}, "
                 f"results.json commits {self.published}")
        return 0


def main(argv):
    ap = argparse.ArgumentParser(description="The one writer of main: merge tickets, then results.json.")
    ap.add_argument("--root")
    ap.add_argument("--branch", default="main")
    ap.add_argument("--no-merge", action="store_true", help="only regenerate results.json")
    a = ap.parse_args(argv)
    if not a.root and os.environ.get("GITHUB_ACTIONS") != "true":
        print("outside GitHub Actions, give --root (this resets that checkout's branch to the remote's)", file=sys.stderr)
        return 2
    root = os.path.realpath(a.root or os.path.join(HERE, ".."))
    repo, repo_id = os.environ.get("REPO", ""), os.environ.get("REPO_ID", "")
    merging = not a.no_merge
    if merging and not (re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", repo) and repo_id.isdigit()):
        print("REPO (owner/name) and REPO_ID are needed to merge", file=sys.stderr)
        return 2
    return Writer(root, repo, repo_id, a.branch).run(merging=merging)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
