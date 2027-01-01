"""Offline publication tests. No network or real credentials."""
import base64
import hashlib
import importlib.util
import os
from pathlib import Path
import unittest
from unittest.mock import patch
import urllib.error

spec = importlib.util.spec_from_file_location("work_publish", Path(__file__).with_name("work_publish.py"))
pub = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pub)
REPO = "IgorSabirov/vm-lab"


class Git:
    def __init__(self):
        self.ref = None
        self.trees = {}
        self.blobs = {}
        self.writes = []
        self.moves = False

    def request(self, repo, path, method="GET", body=None):
        assert repo == REPO
        if method != "GET":
            self.writes.append((method, path))
        if path == "git/ref/heads/work-register" and method == "GET":
            if self.ref is None:
                raise urllib.error.HTTPError("", 404, "", {}, None)
            return {"ref":"refs/heads/work-register", "object":{"type":"commit", "sha":self.ref}}
        if path == "git/blobs" and method == "POST":
            raw = base64.b64decode(body["content"])
            sha = hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
            self.blobs[sha] = raw
            return {"sha":sha}
        if path.startswith("git/blobs/") and method == "GET":
            sha = path.split("/")[-1]
            raw = self.blobs[sha]
            return {"sha":sha, "size":len(raw), "encoding":"base64",
                    "content":base64.encodebytes(raw).decode()}
        if path == "git/trees" and method == "POST":
            assert set(body) == {"tree"}
            sha = f"{len(self.trees)+1:040x}"
            self.trees[sha] = body["tree"]
            return {"sha":sha}
        if path.startswith("git/trees/") and method == "GET":
            return {"tree":self.trees[path.split("/")[-1]], "truncated":False}
        if path == "git/commits" and method == "POST":
            assert body["parents"] == ([self.ref] if self.ref else [])
            sha = f"{len(self.trees)+1:040x}"
            self.trees[sha] = self.trees[body["tree"]]
            if self.moves:
                self.ref = "e"*40
            return {"sha":sha}
        if path == "git/refs" and method == "POST":
            assert not self.ref and body["ref"] == "refs/heads/work-register"
        elif path == "git/refs/heads/work-register" and method == "PATCH":
            assert self.ref and body["force"] is False
        else:
            raise AssertionError((method,path))
        self.ref = body["sha"]
        return {}


class Publish(unittest.TestCase):
    def setUp(self):
        self.git = Git()
        self.files = {k:k.encode() for k in pub.NAMES}
        self.enterContext(patch.dict(os.environ, GITHUB_REPOSITORY=REPO, GITHUB_REF="refs/heads/main",
                                     GITHUB_TOKEN="mock", GITHUB_EVENT_NAME="push"))
        self.enterContext(patch.object(pub, "_request", self.git.request))

    def test_create_repeat_update_and_read_large_blob(self):
        self.files["WORKS.json"] = b"x"*1_100_000
        first = pub.publish(REPO, self.files, None)
        self.git.writes.clear()
        self.assertEqual(pub.publish(REPO, self.files, first), first)
        self.assertFalse(self.git.writes)
        self.assertEqual(pub.read_file(REPO, first, "WORKS.json"), self.files["WORKS.json"])
        self.files["README.md"] = "Изменение".encode()
        second = pub.publish(REPO, self.files, first)
        self.assertNotEqual(first, second)
        self.assertEqual(self.git.writes.count(("POST","git/blobs")), 1)
        self.assertEqual(pub.read_file(REPO, first, "README.md"), b"README.md")
        self.assertEqual(pub.read_file(REPO, second, "README.md"), self.files["README.md"])

    def test_wrong_context_and_invalid_file_set_fail_before_write(self):
        for env in ({"GITHUB_EVENT_NAME":"pull_request"}, {"GITHUB_REF":"refs/heads/topic"},
                    {"GITHUB_REPOSITORY":"IgorSabirov/ToV"}, {"GITHUB_TOKEN":""}):
            with patch.dict(os.environ,env), self.assertRaises(ValueError):
                pub.publish(REPO, self.files, None)
        for files in ({}, self.files | {"nested/a":b"x"}, self.files | {"WORKS.json":b""}):
            with self.assertRaises(ValueError):
                pub.publish(REPO, files, None)
        self.assertFalse(self.git.writes)

    def test_unowned_tree_and_stale_parent(self):
        first = pub.publish(REPO, self.files, None)
        self.git.writes.clear()
        with self.assertRaises(ValueError):
            pub.publish(REPO, self.files, None)
        marker = next(e for e in self.git.trees[first] if e["path"] == pub.MARKER)
        marker["sha"] = "f"*40
        with self.assertRaises(ValueError):
            pub.publish(REPO, self.files, first)
        self.assertFalse(self.git.writes)

    def test_corruption_and_concurrent_writer(self):
        first = pub.publish(REPO, self.files, None)
        self.git.blobs[pub._blob(self.files["WORKS.json"])] = b"corrupted"
        with self.assertRaises(ValueError):
            pub.read_file(REPO, first, "WORKS.json")
        self.git.moves = True
        self.files["README.md"] = b"changed"
        with self.assertRaises(ValueError):
            pub.publish(REPO, self.files, first)
        self.assertEqual(self.git.ref, "e"*40)
        self.assertNotIn(("PATCH","git/refs/heads/work-register"), self.git.writes)

    def test_forbidden_is_not_missing(self):
        error = urllib.error.HTTPError("", 403, "", {}, None)
        with patch.object(pub, "api", side_effect=error), self.assertRaises(urllib.error.HTTPError):
            pub.head(REPO)


if __name__ == "__main__":
    unittest.main()
