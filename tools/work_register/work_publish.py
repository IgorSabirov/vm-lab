"""Publish five deterministic files to the owned work-register branch only."""
import base64
import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.request

REPOS = {"IgorSabirov/vm-lab", "IgorSabirov/ToV"}
REF = "heads/work-register"
NAMES = frozenset({"README.md", "WORKS.json", "WORKS.csv", "COVERAGE.md", "SOURCES.json"})
MARKER = ".work-register"
MAX_BLOB = 100_000_000


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _sha(value):
    _check(isinstance(value, str) and re.fullmatch(r"[a-f0-9]{40}", value), "Invalid Git SHA")
    return value


def _blob(data):
    h = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0")
    h.update(data)
    return h.hexdigest()


def _marker(repo):
    return f"work-register v1 {repo}\n".encode()


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def _request(repo, path, method="GET", body=None):
    _check(repo in REPOS, "Unexpected repository")
    path = path.lstrip("/")
    _check(".." not in path.split("?", 1)[0].split("/") and "\\" not in path, "Invalid API path")
    url = f"https://api.github.com/repos/{repo}" + ("/" + path if path else "")
    headers = {"Accept": "application/vnd.github+json", "X-GitHub-Api-Version": "2022-11-28",
               "User-Agent": "work-register"}
    token = os.environ.get("GITHUB_TOKEN")
    if token:
        headers["Authorization"] = "Bearer " + token
    data = None
    if body is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(body, separators=(",", ":")).encode()
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    opener = urllib.request.build_opener(_NoRedirect())
    for attempt in range(3):
        try:
            with opener.open(req, timeout=90) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError) as exc:
            if method != "GET" or attempt == 2:
                raise
            if isinstance(exc, urllib.error.HTTPError) and exc.code not in (502, 503, 504):
                raise
            time.sleep(2**attempt)


def api(repo, path):
    return _request(repo, path)


def head(repo):
    try:
        result = api(repo, "git/ref/" + REF)
    except urllib.error.HTTPError as exc:
        if exc.code != 404:
            raise
        return None
    _check(result["ref"] == "refs/" + REF and result["object"]["type"] == "commit",
           "Unexpected registry reference")
    return _sha(result["object"]["sha"])


def _manifest(repo, sha):
    result = api(repo, "git/trees/" + _sha(sha))
    entries = result["tree"]
    _check(result.get("truncated") is False and len(entries) == len(NAMES) + 1,
           "Unexpected or incomplete work-register tree")
    items = {e["path"]: _sha(e["sha"]) for e in entries
             if e["mode"] == "100644" and e["type"] == "blob"}
    _check(set(items) == NAMES | {MARKER} and items[MARKER] == _blob(_marker(repo)),
           "Unowned or modified work-register tree")
    return items


def read_file(repo, sha, path):
    """Read an immutable register snapshot, including files over the Contents API limit."""
    _check(path in NAMES, "Unknown registry file")
    oid = _manifest(repo, sha)[path]
    blob = api(repo, "git/blobs/" + oid)
    _check(blob.get("sha") == oid and blob["encoding"] == "base64"
           and 0 <= blob["size"] <= MAX_BLOB, "Invalid registry blob metadata")
    raw = base64.b64decode("".join(blob["content"].split()), validate=True)
    _check(len(raw) == blob["size"] and _blob(raw) == oid, "Registry blob mismatch")
    return raw


def publish(repo, files: dict[str, bytes], expected: str | None) -> str:
    """Compare-and-publish. A moved branch, unknown tree or incomplete output fails closed."""
    _check(repo in REPOS and os.getenv("GITHUB_REPOSITORY") == repo
           and os.getenv("GITHUB_REF") == "refs/heads/main"
           and os.getenv("GITHUB_EVENT_NAME") in {"push", "schedule", "workflow_dispatch", "workflow_run"}
           and os.getenv("GITHUB_TOKEN"), "Publication requires the trusted main workflow")
    _check(set(files) == NAMES and all(isinstance(v, bytes) and 0 < len(v) <= MAX_BLOB
                                       for v in files.values()), "Invalid registry output")
    if expected is not None:
        _sha(expected)
    _check(head(repo) == expected, "Registry branch moved before publication")
    before = _manifest(repo, expected) if expected is not None else {}
    output = dict(files)
    output[MARKER] = _marker(repo)
    wanted = {name: _blob(raw) for name, raw in output.items()}
    if before == wanted:
        _check(head(repo) == expected, "Registry branch moved during comparison")
        return expected
    entries = []
    for name in sorted(output):
        oid = wanted[name]
        if before.get(name) != oid:
            data = base64.b64encode(output[name]).decode("ascii")
            new = _request(repo, "git/blobs", "POST", {"encoding": "base64", "content": data})
            _check(new["sha"] == oid, "Blob upload mismatch")
        entries.append(dict(path=name, mode="100644", type="blob", sha=oid))
    tree = _sha(_request(repo, "git/trees", "POST", {"tree": entries})["sha"])
    _check(_manifest(repo, tree) == wanted, "Staged tree mismatch")
    commit = _sha(_request(repo, "git/commits", "POST", {
        "message": "Register works and update source links",
        "tree": tree, "parents": [expected] if expected else []})["sha"])
    _check(head(repo) == expected, "Registry branch moved during publication")
    if expected:
        _request(repo, "git/refs/" + REF, "PATCH", {"sha": commit, "force": False})
    else:
        _request(repo, "git/refs", "POST", {"ref": "refs/" + REF, "sha": commit})
    _check(head(repo) == commit and _manifest(repo, commit) == wanted,
           "Published registry readback mismatch")
    return commit
