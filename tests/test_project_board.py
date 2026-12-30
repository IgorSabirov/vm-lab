"""No network or token required."""
import base64
import json
import unittest
from urllib.error import HTTPError

from tools import project_board as b

STAMP = "2026-12-30T10:00:00Z"


def issue(n, state="open", pr=False):
    i = dict(number=n, title=f"Item {n}", body="описание", labels=[], state=state,
             created_at=STAMP, updated_at=STAMP, closed_at=STAMP if state == "closed" else None)
    if pr:
        i["pull_request"] = {}
    return i


def view():
    issues = [issue(1), issue(2, "closed", True), issue(3, pr=True), issue(4, "closed")]
    prs = [dict(number=n, state=state, merged_at=merged, draft=draft,
                base={"repo": {"full_name": b.REPO}})
           for n, state, merged, draft in [(2, "closed", STAMP, False), (3, "open", None, True)]]
    return {"": {"full_name": b.REPO, "private": False, "open_issues_count": 2},
            "/issues": issues, "/pulls": prs}


def read(v):
    return b.collect(lambda path: v[path.partition("?")[0]])


class Git:
    """Minimal Git Data API with a separate branch and immutable blobs."""
    def __init__(self):
        self.commits = {}
        self.head = None
        self.tree = None
        self.posts = []

    def __call__(self, path, method="GET", data=None):
        if method != "GET":
            self.posts.append((method, path))
        if path == "/git/ref/heads/vm-lab-board":
            if not self.head:
                raise HTTPError(path, 404, "", {}, None)
            return {"object": {"sha": self.head}}
        if path == "/git/trees":
            self.tree = {e["path"]: e["content"] for e in data["tree"]}
            return {"sha": "staged"}
        if path.startswith("/git/trees/"):
            return {"truncated": False, "tree": [{"path": k, "mode": "100644", "sha": b.blob_id(v)}
                                                   for k, v in self.tree.items()]}
        if path.startswith("/git/blobs/"):
            return {"content": base64.b64encode(self.tree["board.json"].encode()).decode()}
        if path == "/git/commits":
            if data["parents"] != ([self.head] if self.head else []):
                raise AssertionError("Bad parent")
            sha = str(len(self.commits) + 1)
            self.commits[sha] = data
            return {"sha": sha}
        if (path == "/git/refs" and method == "POST" and data["ref"] == "refs/heads/vm-lab-board"
                or path == "/git/refs/heads/vm-lab-board" and method == "PATCH" and data["force"] is False):
            self.head = data["sha"]
            return {}
        raise AssertionError((method, path))


class Board(unittest.TestCase):
    def test_state(self):
        items = read(view())
        self.assertEqual([i["state"] for i in items], ["closed", "draft", "merged", "open"])
        self.assertIn("Сверка", b.markdown({"items": items, "generated": STAMP}))

    def test_closed_is_not_merged(self):
        v = view()
        v["/pulls"][0]["merged_at"] = None
        self.assertEqual(read(v)[2]["state"], "closed")

    def test_no_incomplete_snapshot(self):
        v = view()
        v["/pulls"].pop()
        with self.assertRaises(ValueError):
            read(v)
        v = view()
        v[""]["open_issues_count"] += 1
        with self.assertRaises(ValueError):
            read(v)
        v = view()
        v[""]["private"] = True
        with self.assertRaises(ValueError):
            read(v)

    def test_pagination(self):
        first = [issue(i + 1) for i in range(100)]
        pages = iter([first, [issue(101)]])
        self.assertEqual(len(b.listing(lambda url: next(pages), "issues")), 101)
        pages = iter([first, [issue(1)]])
        with self.assertRaises(ValueError):
            b.listing(lambda url: next(pages), "issues")

    def test_text_stays_data(self):
        v = view()
        attack = '</script><img src=x onerror=alert(1)> | [x](https://example.com) @name'
        v["/issues"][0].update(title=attack, body=attack)
        output = b.render(read(v), STAMP)
        self.assertNotIn("<img", output["README.md"])
        self.assertNotIn("@name", output["README.md"])
        self.assertNotIn("</script><img", output["VM_Lab.html"])
        self.assertEqual(json.loads(output["board.json"])["items"][-1]["t"], attack)

    def test_only_one_branch_and_no_idle_commits(self):
        git = Git()
        items = read(view())
        self.assertEqual(b.publish(git, items, STAMP), "1")
        writes = len(git.posts)
        self.assertEqual(b.publish(git, items, "2026-12-31T10:00:00Z"), "1")
        self.assertEqual(writes, len(git.posts))
        items[0]["t"] = "Обновление"
        self.assertEqual(b.publish(git, items, "2026-12-31T10:00:00Z"), "2")
        git.tree["unexpected"] = "human content"
        with self.assertRaises(ValueError):
            b.publish(git, items, STAMP)
        self.assertEqual(git.head, "2")
