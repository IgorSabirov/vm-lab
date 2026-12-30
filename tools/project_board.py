"""Public, read-only view of repository activity. Only --publish writes, to one ref."""
import argparse
import base64
import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = "IgorSabirov/vm-lab"
BRANCH = "vm-lab-board"
WEB = f"https://github.com/{REPO}"
REF = f"heads/{BRANCH}"
CUT = "2026-12-12T07:03:03Z"
TEMPLATE = Path(__file__).with_name("board.html")
MARKER = f"{REPO} public queue v1\n"
FILES = {".vm-lab-board", "README.md", "VM_Lab.html", "board.json"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def api(path, method="GET", data=None):
    headers = {"Accept": "application/vnd.github+json", "X-GitHub-Api-Version": "2022-11-28"}
    if os.environ.get("GH_TOKEN"):
        headers["Authorization"] = "Bearer " + os.environ["GH_TOKEN"]
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request("https://api.github.com/repos/" + REPO + path,
                                 None if data is None else json.dumps(data).encode(),
                                 headers, method=method)
    with urllib.request.urlopen(req, timeout=45) as reply:
        return json.load(reply)


def listing(get, kind):
    records = {}
    page = 1
    while True:
        batch = get(f"/{kind}?state=all&sort=created&direction=asc&per_page=100&page={page}")
        require(isinstance(batch, list) and len(batch) <= 100, "Invalid page")
        for row in batch:
            n = row["number"]
            require(type(n) is int and n > 0 and n not in records, "Invalid or duplicate number")
            records[n] = row
        if len(batch) < 100:
            return records
        page += 1


def clean(value):
    value = re.sub(r"<!--[\s\S]*?-->", "", value or "").strip()
    value = re.sub(r"\b(?:gh[pousr]_|github_pat_)[\w-]+", "[скрыто]", value)
    return re.sub(r"[\x00-\x08\x0b-\x1f\x7f\u202a-\u202e\u2066-\u2069]", "", value)


def collect(get):
    repo = get("")
    require(repo["full_name"] == REPO and repo["private"] is False, "Public repository required")
    issues = listing(get, "issues")  # GitHub includes PRs here.
    pulls = listing(get, "pulls")
    require(issues and set(pulls) == {n for n, i in issues.items() if "pull_request" in i},
            "Issue and PR indexes disagree")
    result = []
    for n, issue in sorted(issues.items(), reverse=True):
        pr = pulls.get(n)
        state = issue["state"]
        require(state in {"open", "closed"}, "Unknown state")
        if pr:
            require(pr["state"] == state and pr["base"]["repo"]["full_name"] == REPO,
                    "Changed PR or unexpected base repository")
            if pr["merged_at"]:
                require(state == "closed", "Inconsistent merge state")
                state = "merged"
            elif state == "open" and pr["draft"]:
                state = "draft"
        note = clean(issue.get("body"))
        result.append(dict(n=n, t=clean(issue["title"]) or f"#{n}", kind="pr" if pr else "issue",
                           state=state, labels=sorted(clean(x["name"]) for x in issue["labels"]),
                           created=issue["created_at"], updated=issue["updated_at"],
                           closed=issue["closed_at"], merged=pr["merged_at"] if pr else None,
                           note=note[:770] + (" …" if len(note) > 770 else "")))
    require(sum(i["state"] in ("open", "draft") for i in result) == repo["open_issues_count"],
            "Changing or incomplete open queue")
    return result


def inline(title):
    # Escape all punctuation from external text, including Markdown delimiters and mentions.
    return "".join(c if c.isalnum() or c == " " else f"&#{ord(c)};" for c in title)


def markdown(doc):
    items = doc["items"]
    tasks = [i for i in items if i["kind"] == "issue" and i["state"] == "open"]
    prs = [i for i in items if i["kind"] == "pr" and i["state"] in ("open", "draft")]
    recent = [i for i in items if i["state"] == "merged" and i["created"] > CUT]
    archive = [i for i in items if i["state"] in ("merged", "closed") and i not in recent]
    drafts = sum(i["state"] == "draft" for i in prs)
    lines = ["# vm-lab · Рабочая очередь", "",
             f"**Открыто {len(tasks) + len(prs)}** · Задачи {len(tasks)} · PR {len(prs)} · "
             f"Черновики PR {drafts} · Всего с архивом {len(items)}", "",
             f"[HTML с поиском]({WEB}/raw/refs/heads/{BRANCH}/VM_Lab.html?download=1)"
             f" · [Скачать ZIP]({WEB}/archive/refs/heads/{BRANCH}.zip)"
             f" · [Данные](board.json) · [Обновления]({WEB}/actions/workflows/board.yml)"
             f" · [Как устроена доска]({WEB}/blob/main/infra/BOARD.md)", "",
             f"Снимок данных от {doc['generated'].replace('T',' ').replace('Z',' UTC')}. "
             "Статусы из Issues и PR. Научную приёмку эта таблица не определяет.", "",
             "[Открытые PR](#pulls) · [Задачи](#tasks) · [Сверка](#review) · [Архив](#archive)"]
    names = dict(open="Открыто", draft="Черновик", closed="Закрыто", merged="Влит")
    for slug, title, group in [("pulls", "Открытые PR", prs), ("tasks", "Задачи", tasks),
                               ("review", "Влиты после начала сбоя", recent), ("archive", "Архив", archive)]:
        lines += ["", f'<a name="{slug}"></a>', "", f"## {title} · {len(group)}", ""]
        if slug == "review":
            lines += ["PR, которые открыли и влили после сверки 12 декабря 2026 г., 10:03 МСК. "
                      "Наличие карточек в частном Project не проверялось.", ""]
        if not group:
            lines.append("Нет записей.")
            continue
        if slug == "archive":
            lines += ["<details><summary>Показать закрытые записи</summary>", ""]
        lines += ["Номер | Состояние | Тема | Дата (UTC)", "---|---|---|---"]
        for i in group:
            kind = "pull" if i["kind"] == "pr" else "issues"
            date = (i["merged"] or i["closed"] or i["updated"])[:10]
            lines.append(f"[#{i['n']}]({WEB}/{kind}/{i['n']}) | {names[i['state']]} | "
                         f"{inline(i['t'])} | {date}")
        if slug == "archive":
            lines += ["", "</details>"]
    return "\n".join(lines) + "\n"


def render(items, generated):
    doc = dict(version=1, repository=REPO, generated=generated, items=items)
    data = json.dumps(doc, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    template = TEMPLATE.read_text(encoding="utf-8")
    require(template.count("__BOARD_JSON__") == 1, "Invalid template")
    html = template.replace("__BOARD_JSON__", data.replace("<", r"\u003c"))
    return {".vm-lab-board": MARKER, "README.md": markdown(doc),
            "VM_Lab.html": html, "board.json": data + "\n"}


def blob_id(text):
    b = text.encode()
    return hashlib.sha1(f"blob {len(b)}\0".encode() + b).hexdigest()


def manifest(http, commit):
    tree = http("/git/trees/" + commit)
    files = {e["path"]: e["sha"] for e in tree["tree"] if e["mode"] == "100644"}
    require(not tree["truncated"] and len(tree["tree"]) == len(FILES) and set(files) == FILES
            and files[".vm-lab-board"] == blob_id(MARKER), "Refusing to replace an unrelated tree")
    return files


def head(http):
    return http("/git/ref/" + REF)["object"]["sha"]


def publish(http, items, now):
    try:
        parent = head(http)
    except urllib.error.HTTPError as exc:
        if exc.code != 404:
            raise
        parent = None
    if parent:
        before = manifest(http, parent)
        record = http("/git/blobs/" + before["board.json"])
        old = json.loads(base64.b64decode(record["content"]))
        # Preserve a stable timestamp for identical data, including scheduled runs.
        if old["items"] == items:
            now = old["generated"]
    files = render(items, now)
    expected = {name: blob_id(value) for name, value in files.items()}
    if parent and expected == before:
        print("Unchanged", parent)
        return parent
    entries = [dict(mode="100644", type="blob", path=k, content=v) for k, v in files.items()]
    tree = http("/git/trees", "POST", {"tree": entries})["sha"]
    require(manifest(http, tree) == expected, "Staged tree mismatch")
    commit = http("/git/commits", "POST", dict(message=f"Board · {len(items)} records · {now}",
                                               tree=tree, parents=[parent] if parent else []))["sha"]
    if parent:
        http("/git/refs/" + REF, "PATCH", dict(sha=commit, force=False))
    else:
        http("/git/refs", "POST", dict(ref="refs/" + REF, sha=commit))
    require(head(http) == commit and manifest(http, commit) == expected, "Readback mismatch")
    print("Published and verified", commit)
    return commit


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--publish", action="store_true")
    args = parser.parse_args()
    if args.publish:
        require(os.getenv("GITHUB_REPOSITORY") == REPO and os.getenv("GITHUB_REF") == "refs/heads/main"
                and os.getenv("GH_TOKEN"), "Only the trusted main workflow publishes")
    for delay in (0, 3, 10):
        time.sleep(delay)
        try:
            items = collect(api)
            break
        except (ValueError, urllib.error.URLError):
            if delay == 10:
                raise
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print("Verified", len(items), "issues and PRs including",
          sum(i["state"] in ("open", "draft") for i in items), "open")
    if args.publish:
        publish(api, items, now)
    else:
        args.out.mkdir(parents=True, exist_ok=True)
        for name, value in render(items, now).items():
            (args.out / name).write_text(value, encoding="utf-8")


if __name__ == "__main__":
    main()
