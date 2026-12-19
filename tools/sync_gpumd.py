"""Restore GPUMD sources, check them offline, or explicitly refresh the snapshot."""
import argparse
import hashlib
import json
from pathlib import Path
import posixpath
import re
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen

REPO = "brucefan1983/GPUMD"
API = "https://api.github.com/repos/" + REPO
BASE = Path(__file__).resolve().parents[1] / "native" / "cuda" / "upstream"
OUT = BASE / "gpumd"
LOCK = BASE / "gpumd.lock.json"
LICENSES = {"LICENSES/LGPL-3.0.txt", "LICENSES/GPL-3.0.txt"}
INCLUDE = re.compile(r'^\s*#\s*include\s*"([^"]+)"', re.M)


def get(url):
    with urlopen(Request(url, headers={"User-Agent": "pynep-sync"}), timeout=30) as r:
        return r.read()


def source_path(name):
    if (not re.fullmatch(r"(?:src|LICENSES)/[A-Za-z0-9_./+-]+", name)
            or any(x in ("", ".", "..") for x in name.split("/"))):
        raise ValueError("Invalid source path: " + name)
    return name


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(commit, names):
    def one(name):
        url = f"https://raw.githubusercontent.com/{REPO}/{commit}/{source_path(name)}"
        return name, get(url)

    with ThreadPoolExecutor(max_workers=5) as pool:
        return dict(pool.map(one, sorted(names)))


def resolve(commit, roots):
    # Use the tree as a path index only. Fetch contents for requested files only.
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("Expected a pinned commit")
    revision = json.loads(get(f"{API}/git/commits/{commit}"))
    tree_sha = revision["tree"]["sha"]
    if revision["sha"] != commit or not re.fullmatch("[0-9a-f]{40}", tree_sha):
        raise ValueError("Unexpected Git commit")
    tree = json.loads(get(f"{API}/git/trees/{tree_sha}?recursive=1"))
    if tree.get("truncated") or tree["sha"] != tree_sha:
        raise ValueError("Incomplete or unexpected Git tree")
    paths = {item["path"] for item in tree["tree"] if item["type"] == "blob"}
    files = {}
    todo = set(roots) | LICENSES
    while todo:
        if todo - paths:
            raise ValueError("Missing upstream paths: " + str(sorted(todo - paths)))
        batch = fetch(commit, todo)
        files.update(batch)
        todo = set()
        for name, data in batch.items():
            if name in LICENSES:
                continue
            for inc in INCLUDE.findall(data.decode("utf-8")):
                for base in (posixpath.dirname(name), "src"):
                    candidate = posixpath.normpath(posixpath.join(base, inc))
                    if candidate in paths:
                        if candidate not in files:
                            todo.add(source_path(candidate))
                        break
                else:
                    raise ValueError(f"Unresolved quoted include in {name}: {inc}")
    return files


def local_files(expected):
    if OUT.is_symlink() or OUT.resolve() != BASE.resolve() / "gpumd":
        raise ValueError("Refusing redirected source directory")
    found = {}
    for path in OUT.rglob("*"):
        if path.is_symlink() or path.resolve() != OUT.resolve() / path.relative_to(OUT):
            raise ValueError("Unexpected link: " + str(path))
        if path.is_dir():
            continue
        name = path.relative_to(OUT).as_posix()
        data = path.read_bytes()
        if expected.get(name) != digest(data):
            raise ValueError("Modified or unmanaged file; kept unchanged: " + name)
        found[name] = data
    return found


def install(files, lock, expected):
    # Stage the whole snapshot. Never discard local changes or unrelated files.
    with tempfile.TemporaryDirectory(dir=BASE) as tmp:
        stage = Path(tmp) / "next"
        backup = Path(tmp) / "previous"
        for name, data in files.items():
            dest = stage / source_path(name)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
        manifest = Path(tmp) / "lock"
        manifest.write_bytes((json.dumps(lock, indent=2, sort_keys=True) + "\n").encode())
        local_files(expected)
        if OUT.exists():
            OUT.rename(backup)
        try:
            stage.rename(OUT)
            manifest.replace(LOCK)
        except BaseException:
            if OUT.exists():
                OUT.rename(stage)
            if backup.exists():
                backup.rename(OUT)
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify offline; never write")
    parser.add_argument("--update", metavar="REF", help="resolve a tag, branch or commit once")
    parser.add_argument("--add", metavar="SRC", action="append", default=[],
                        help="add an entry file under src/ at the pinned version")
    args = parser.parse_args()
    if args.check and (args.update or args.add):
        parser.error("--check is read-only")
    lock = json.loads(LOCK.read_bytes())
    old = lock["sha256"]
    commit = lock["commit"]
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("Expected a pinned commit")
    files = local_files(old)
    missing = old.keys() - files.keys()
    if args.update or args.add:
        roots = sorted(set(lock["roots"]) | {source_path(x) for x in args.add})
        if args.update:
            commit = json.loads(get(API + "/commits/" + quote(args.update, safe="")))["sha"]
        files = resolve(commit, roots)
        hashes = {name: digest(data) for name, data in files.items()}
        for name in sorted(old.keys() | hashes.keys()):
            if old.get(name) != hashes.get(name):
                print("+" if name not in old else "-" if name not in hashes else "M", name)
        updated = {"commit": commit, "roots": roots, "sha256": hashes}
        if updated != lock or missing:
            install(files, updated, old)
    elif missing:
        if args.check:
            raise ValueError("Missing files: " + ", ".join(sorted(missing)))
        for name, data in fetch(commit, missing).items():
            if digest(data) != old[name]:
                raise ValueError("Unexpected download digest: " + name)
            files[name] = data
        install(files, lock, old)
    print(f"GPUMD {commit} | {len(files)} files OK")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError) as exc:
        sys.exit(f"GPUMD sync failed: {exc}")
