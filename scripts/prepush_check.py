"""The checks before a push of this repository: what the push would publish, read from git, not the working tree.

    python3 scripts/prepush_check.py [COMMIT] [--base REF] [--all]

COMMIT (default HEAD) is the commit to be pushed; --base (default origin/main) is what the remote holds. Three checks:

1. Files: no tracked file in the working folders or the nested checkouts (.claude/, .cache/, build/,
   cocoa-cosmolike-core/, cocoa_roman_real/, pycosmolike/), and none of the sandbox's placeholders (.bashrc, .gitconfig, ...) or a copy's .status file.
2. References: on every page of COMMIT's tree, each relative link (href, src) names a file of the tree, and each
   #anchor an id on its page; in every Markdown file, each relative link names a file of the tree (read from the
   file's own folder, as GitHub reads it). A broken reference the base already holds is counted apart, not as a
   finding, unless --all.
3. What stays private, in the lines the push adds (base..COMMIT; with --all, every line of the tree): no absolute
   path of a home or scratch folder, no e-mail address but the commits' noreply ones, nothing shaped like a token or
   a private key; and the patterns of `.claude/prepush-patterns.txt` (one regular
   expression a line, # for comments), which stays out of git, so that the private words are not themselves pushed.

Prints each finding and a summary; exits 1 when there is one. It changes nothing.
"""

import argparse
import re
import subprocess
import sys
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

REPO = Path(__file__).resolve().parent.parent
FORBIDDEN_TOPS = {".claude", ".cache", "build", "cocoa-cosmolike-core", "cocoa_roman_real", "pycosmolike"}
PLACEHOLDERS = {".bash_profile", ".bashrc", ".gitconfig", ".gitmodules", ".idea", ".mcp.json", ".profile", ".ripgreprc",
                ".vscode", ".zprofile", ".zshrc", ".status"}
PRIVATE = [
    (r"/(?:users|home)/[A-Za-z0-9_.-]+/", "a home folder's absolute path"),
    (r"/fs/(?:scratch|ess|project)/", "a cluster folder's absolute path"),
    (r"(?<![\w.+-])[\w.+-]+@(?!(?:anthropic\.com|users\.noreply\.github\.com)\b)(?:[\w-]+\.)+[A-Za-z]{2,}\b", "an e-mail address"),
    (r"\b(?:ghp|gho|ghs|ghu)_[A-Za-z0-9]{20,}|\bgithub_pat_[A-Za-z0-9_]{20,}|\bsk-[A-Za-z0-9_-]{20,}", "a token"),
    (r"-----BEGIN [A-Z ]*PRIVATE KEY-----", "a private key"),
]
TEXT = {".md", ".html", ".js", ".css", ".py", ".sh", ".json", ".txt", ".svg", ".yml", ".yaml", ".toml", ""}


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=REPO, check=True, capture_output=True, text=True).stdout


def private_patterns() -> list[tuple[str, str]]:
    f = REPO / ".claude" / "prepush-patterns.txt"
    if not f.exists():
        print("note: no .claude/prepush-patterns.txt; only the general patterns are checked")
        return list(PRIVATE)
    extra = [(line.strip(), "a private pattern of .claude/prepush-patterns.txt")
             for line in f.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
    return PRIVATE + extra


def check_files(files: list[str]) -> list[str]:
    out = []
    for f in files:
        parts = PurePosixPath(f).parts
        if parts[0] in FORBIDDEN_TOPS:
            out.append(f"{f}: in {parts[0]}/, which stays out of git")
        if parts[-1] in PLACEHOLDERS:
            out.append(f"{f}: a sandbox placeholder or a copy's status file")
    return out


def check_references(commit: str, files: list[str]) -> tuple[list[str], int]:
    tree = set(files)
    ids: dict[str, set] = {}

    def text(f: str) -> str:
        return git("show", f"{commit}:{f}")

    def page_ids(f: str) -> set:
        if f not in ids:
            ids[f] = {m[1] for m in re.findall(r"""\bid=(['"])(.*?)\1""", text(f))}
        return ids[f]

    out, n = [], 0
    for f in files:
        suffix = PurePosixPath(f).suffix
        if suffix == ".html":
            links = [m[1] for m in re.findall(r"""\b(?:href|src)=(['"])(.*?)\1""", text(f))]
        elif suffix == ".md":
            body = re.sub(r"```.*?```", "", text(f), flags=re.DOTALL)        # not the code blocks
            body = re.sub(r"`[^`\n]*`", "", body)                          # nor inline code
            links = re.findall(r"\]\(([^)\s]+)(?:\s+\"[^\"]*\")?\)", body)
        else:
            continue
        for url in links:
            if not url or re.match(r"^(?:[a-z][a-z0-9+.-]*:|//|\$)", url, re.IGNORECASE):  # external, data:, mailto:, math
                continue
            path, _, anchor = url.partition("#")
            path = unquote(path.split("?")[0])
            n += 1
            target = "/".join(_normalize(str(PurePosixPath(f).parent / path))) if path else f
            if target not in tree and target.rstrip("/") + "/index.html" not in tree:
                out.append(f"{f}: {url} (no such file in the commit)")
                continue
            anchor = re.sub(r"^(L\d+)-L\d+$", r"\1", anchor)   # a range of lines: the page marks each line
            if anchor and suffix == ".html" and target.endswith(".html") and anchor not in page_ids(target):
                out.append(f"{f}: {url} (no id {anchor!r} on the page)")
    return out, n


def _normalize(path: str) -> list[str]:
    parts: list[str] = []
    for p in PurePosixPath(path).parts:
        if p == "..":
            if parts:
                parts.pop()
        elif p != ".":
            parts.append(p)
    return parts


def check_private(commit: str, base: str | None, files: list[str], patterns) -> tuple[list[str], int]:
    out = []
    if base is None:                       # every line of the tree
        items = []
        for f in files:
            if PurePosixPath(f).suffix.lower() in TEXT:
                for i, line in enumerate(git("show", f"{commit}:{f}").splitlines(), 1):
                    items.append((f, i, line))
    else:                                  # the lines the push adds
        items, f, i = [], None, 0
        for line in git("diff", "--unified=0", "--no-color", base, commit).splitlines():
            if line.startswith("+++ "):
                f = line[6:] if line.startswith("+++ b/") else None
            elif line.startswith("@@"):
                i = int(re.search(r"\+(\d+)", line).group(1))
            elif line.startswith("+") and f:
                items.append((f, i, line[1:]))
                i += 1
    for f, i, line in items:
        for rx, what in patterns:
            m = re.search(rx, line)
            if m:
                out.append(f"{f}:{i}: {what}: …{line[max(0, m.start() - 30):m.end() + 30]}…")
    return out, len(items)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("commit", nargs="?", default="HEAD")
    ap.add_argument("--base", default="origin/main")
    ap.add_argument("--all", action="store_true", help="check every line of the tree, not only the added lines")
    a = ap.parse_args()
    commit = git("rev-parse", "--verify", a.commit + "^{commit}").strip()
    base = None if a.all else git("merge-base", a.base, commit).strip()
    files = git("ls-tree", "-r", "--name-only", commit).splitlines()
    found = 0
    f1 = check_files(files)
    f2, nlinks = check_references(commit, files)
    if base is not None:                   # what the remote already holds is reported apart, not as a finding
        before = set(check_references(base, git("ls-tree", "-r", "--name-only", base).splitlines())[0])
        old = [x for x in f2 if x in before]
        f2 = [x for x in f2 if x not in before]
        if old:
            print(f"note: {len(old)} broken references the remote already holds (--all lists them)")
    f3, nlines = check_private(commit, base, files, private_patterns())
    for title, items in (("Files", f1), ("References", f2), ("What stays private", f3)):
        print(f"## {title}: {len(items)} finding{'s' * (len(items) != 1)}")
        print("\n".join(items[:200]) + ("\n…" if len(items) > 200 else ""))
        found += len(items)
    print(f"{len(files)} files, {nlinks} relative links, {nlines} lines read "
          f"({'the whole tree' if base is None else 'added since ' + a.base}); {found} findings")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
