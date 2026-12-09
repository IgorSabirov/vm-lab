import hashlib
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "analysis" / "REPOSITORY_INDEX_20261204"


def fnv1a_utf16(path):
    data = path.encode("utf-16-le")
    h = 0x811C9DC5
    for i in range(0, len(data), 2):
        unit = data[i] | (data[i + 1] << 8)
        h ^= unit
        h = (h * 0x01000193) & 0xFFFFFFFF
    return h


class RepositoryTreeInventory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.index = json.loads((BASE / "INDEX.json").read_text(encoding="utf-8"))

    def test_snapshot_counts_are_pinned(self):
        self.assertEqual(self.index["schema"], "git-tree-inventory-v1")
        self.assertEqual(self.index["source_commit"], "9f57d11a156bdccf9baeebb288989b3c75938ae1")
        self.assertEqual(self.index["source_tree"], "3f8b75c6a490c9b3b324f7cd7407d70bf214016c")
        self.assertEqual(self.index["counts"], {
            "tree_entries": 17702, "blobs": 17073, "directories": 629, "shards": 32
        })

    def test_shard_git_blob_hashes_and_record_counts(self):
        total = 0
        for shard in self.index["shards"]:
            data = (BASE / "tree" / shard["file"]).read_bytes()
            header = b"blob " + str(len(data)).encode("ascii") + b"\0"
            digest = hashlib.sha1(header + data).hexdigest()
            self.assertEqual(digest, shard["git_blob_sha1"], shard["file"])
            rows = [json.loads(line) for line in data.splitlines()]
            self.assertEqual(len(rows), shard["records"], shard["file"])
            total += len(rows)
        self.assertEqual(total, self.index["counts"]["tree_entries"])

    def test_all_tree_paths_unique_and_well_formed(self):
        seen = set()
        types = {"blob": 0, "tree": 0}
        for shard in self.index["shards"]:
            for line in (BASE / "tree" / shard["file"]).read_text(encoding="utf-8").splitlines():
                row = json.loads(line)
                self.assertEqual(len(row), 5)
                path, kind, mode, sha, size = row
                self.assertTrue(path)
                self.assertNotIn("..", path.split("/"))
                self.assertIn(kind, types)
                self.assertRegex(mode, r"^[0-7]{6}$")
                self.assertRegex(sha, r"^[0-9a-f]{40}$")
                if kind == "blob":
                    self.assertIsInstance(size, int)
                else:
                    self.assertIsNone(size)
                self.assertNotIn(path, seen)
                seen.add(path)
                types[kind] += 1
        self.assertEqual(types["blob"], self.index["counts"]["blobs"])
        self.assertEqual(types["tree"], self.index["counts"]["directories"])

    def test_paths_are_in_the_declared_fnv_partition(self):
        for number, shard in enumerate(self.index["shards"]):
            for line in (BASE / "tree" / shard["file"]).read_text(encoding="utf-8").splitlines():
                path = json.loads(line)[0]
                self.assertEqual(fnv1a_utf16(path) % 32, number, path)

    def test_specialized_index_candidates_are_exhaustive_for_name_rule(self):
        tokens = ["registry", "register", "manifest", "index",
                  "inventory", "coverage", "catalog", "crosswalk"]
        tree_rows = []
        for shard in self.index["shards"]:
            data = (BASE / "tree" / shard["file"]).read_text(encoding="utf-8")
            tree_rows.extend(json.loads(line) for line in data.splitlines())
        expected = {}
        by_path = {}
        for row in tree_rows:
            path, kind, mode, sha, size = row
            if kind != "blob":
                continue
            matches = [token for token in tokens if token in path.lower()]
            if matches:
                expected[path] = matches
                by_path[path] = (sha, size)
        candidate_file = BASE / "SPECIALIZED_INDEX_CANDIDATES.json"
        candidates = json.loads(candidate_file.read_text(encoding="utf-8"))
        observed = {x["path"]: x["matched_tokens"] for x in candidates["entries"]}
        self.assertEqual(candidates["candidate_count"], 266)
        self.assertEqual(observed, expected)
        for item in candidates["entries"]:
            self.assertEqual((item["git_blob_sha1"], item["size_bytes"]),
                             by_path[item["path"]])

    def test_root_counts_cover_all_blobs(self):
        self.assertEqual(sum(self.index["blob_counts_by_root"].values()),
                         self.index["counts"]["blobs"])


if __name__ == "__main__":
    unittest.main()
