"""bug_list.py: write bugs.json, every suspected bug and known limitation on the pages, for tools, and check
pycosmolike's references to them.

Each entry comes from its page's notes (notes/**/<file>.md): "## Bugs, by priority" (numbered items, each
"N. **(a)** ...", a to d) and "## Known limitations, documented by the developers" (numbered items, without a
grade). The links are those of bugs.html: a bug's anchor is b<N> on its file's page, a limitation's the page's
"limitations" section. With --check, every "`<file>`, suspected bug <n>" or "`<file>`, known limitation <n>" in
pycosmolike/pycosmolike/ must name an entry of bugs.json; mismatches are listed, and the exit code is 1.
Run after any change to the bugs in the notes (from any folder; paths are taken from the script's location):
    python3 scripts/bug_list.py [--check]"""
import json, re, sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
NOTES, JS, PY = REPO / "notes", REPO / "bugs.json", REPO / "pycosmolike" / "pycosmolike"
LIMITS = "## Known limitations, documented by the developers"
ITEM = re.compile(r"(?ms)^(\d+)\.\s+(.*?)(?=^\d+\.\s|\Z)")


def section(text, heading):
    """The section under a "## " heading, up to the next heading."""
    if heading + "\n" not in text:
        return ""
    return re.split(r"(?m)^#{2,3} ", text.split(heading + "\n", 1)[1], maxsplit=1)[0]


def title(body):
    """The item's bold title, else its first sentence, as plain text."""
    body = re.sub(r"^\*\*Suspected[^*]*\*\*[^*]*?(?=\*\*|[A-Z`\[])", "", body.strip(), count=1).strip()
    m = re.match(r"\*\*(.+?)\*\*", body)
    t = m.group(1) if m else re.split(r"(?<=[.;])\s+(?=[A-Z`$[])|\n", body, maxsplit=1)[0]
    t = re.sub(r"\[\[(?:[^\]|]*\|)?([^\]]*)\]\]", r"\1", t)  # [[target|text]] -> text
    t = re.sub(r"(?<!!)\[([^\[\]\n]*)\]\([^()\s]+\)", r"\1", t)  # [text](link), as the build writes links -> text
    t = re.sub(r"\$`\\displaystyle ([^`\n]+)`\$", r"$$\1$$", t)  # math as the build writes it for GitHub -> $…$
    t = re.sub(r"\$`([^`\n]+)`\$", r"$\1$", t)
    return re.sub(r"\s+", " ", t.replace("`", "").replace("**", "")).strip().rstrip(".:")


def entries():
    for p in sorted(NOTES.rglob("*.md")):
        rel = p.relative_to(NOTES).as_posix()[:-3]  # the file's path on the site
        s = p.read_text(encoding="utf-8")
        for m in ITEM.finditer(section(s, "## Bugs, by priority")):
            g = re.match(r"\*\*\(([a-d])\)\*\*\s*", m.group(2))
            if g:
                yield {"file": rel, "kind": "bug", "number": int(m.group(1)), "priority": g.group(1),
                       "title": title(m.group(2)[g.end():]), "write_up": f"files/{rel}.html#b{m.group(1)}"}
        for m in ITEM.finditer(section(s, LIMITS)):
            yield {"file": rel, "kind": "known limitation", "number": int(m.group(1)), "priority": None,
                   "title": title(m.group(2)), "write_up": f"files/{rel}.html#limitations"}


out = list(entries())
JS.write_text(json.dumps({"cocoa-cosmolike-core": "3ab49b0", "cocoa_roman_real": "0559522", "entries": out},
                         indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
nb = sum(e["kind"] == "bug" for e in out)
print(f"bugs.json: {nb} bugs, {len(out) - nb} known limitations")

if "--check" in sys.argv:
    have = {(e["file"], e["kind"], e["number"]) for e in out}
    ref = re.compile(r"`([\w./]+\.(?:c|h|cpp|hpp|py))`,\s*(?:#\s*)?(suspected bug|known limitation) (\d+)")
    bad = []
    for p in sorted(PY.rglob("*.py")):
        for m in ref.finditer(p.read_text(encoding="utf-8")):
            kind = "bug" if m.group(2) == "suspected bug" else "known limitation"
            if (m.group(1), kind, int(m.group(3))) not in have:
                line = p.read_text(encoding="utf-8")[:m.start()].count("\n") + 1
                bad.append(f"{p}:{line}: `{m.group(1)}`, {m.group(2)} {m.group(3)} is not in bugs.json")
    print(f"pycosmolike: {len(bad)} references not in bugs.json")
    print("\n".join(bad))
    sys.exit(1 if bad else 0)
