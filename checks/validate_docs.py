"""Validate repository-local Markdown links and the note and finite-check indexes."""
from collections import Counter
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit

from run_all import GROUPS


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "notes/README.md"
CHECKS = ROOT / "checks"
INDEX = CHECKS / "README.md"


def markdown_lines(path):
    """Skip fenced examples. The repository uses ATX headings and inline links."""
    fence = None
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if fence:
            if line.strip().startswith(fence):
                fence = None
        elif match := re.match(r"^ {0,3}(`{3,}|~{3,})", line):
            fence = match[1]
        else:
            yield number, line


def headings(lines):
    # The repository's heading anchors use Chinese/Latin letters and ASCII spaces.
    seen = set()
    for _, line in lines:
        match = re.match(r"^#{1,6}\s+(.+)", line)
        if match:
            name = re.sub(r"[^\w -]", "", match[1].strip().lower()).replace(" ", "-")
            anchor = name
            i = 0
            while anchor in seen:
                i += 1
                anchor = f"{name}-{i}"
            seen.add(anchor)
    return seen


def main():
    paths = [*ROOT.glob("*.md"), *CHECKS.glob("*.md"), *(ROOT / "notes").rglob("*.md")]
    docs = {p: list(markdown_lines(p)) for p in sorted(paths)}
    for p in (ROOT / "README.md", ROOT / "RESEARCH.md", INDEX, CATALOG):
        if p not in docs:
            print(f"Missing index: {p.relative_to(ROOT)}", file=sys.stderr)
            return 1
    anchors = {p: headings(lines) for p, lines in docs.items()}
    linked = {p: Counter() for p in docs}
    errors = []
    count = 0
    for path, lines in docs.items():
        for number, line in lines:
            for raw in re.findall(r"\[[^\]]*\]\(([^)\s]+)\)", line):
                url = urlsplit(raw)
                if url.scheme or url.netloc:
                    continue
                count += 1
                target = (path.parent / unquote(url.path)).resolve() if url.path else path
                where = f"{path.relative_to(ROOT)}:{number}"
                if not target.is_relative_to(ROOT) or not target.is_file():
                    errors.append(f"{where}: missing local file: {raw}")
                elif url.fragment and unquote(url.fragment) not in anchors.get(target, set()):
                    errors.append(f"{where}: unknown heading: {raw}")
                linked[path][target] += 1

    notes = [p for p in docs if p.is_relative_to(ROOT / "notes") and p.name != "README.md"]
    for p in notes:
        if linked[CATALOG][p] != 1:
            errors.append(f"{p.relative_to(ROOT)}: expected exactly one entry in notes/README.md")
    scripts = {p.stem for p in CHECKS.glob("*.py") if p.name.startswith(("audit_", "check_"))}
    grouped = Counter(name for group, names in GROUPS.items() if group != "mainline" for name in names)
    for name in sorted(scripts | grouped.keys()):
        if name not in scripts or grouped[name] != 1:
            errors.append(f"{name}: expected an existing script in exactly one topic group")
    # A script has one topic row and may also belong to the quick selection.
    topic = None
    listed, stars = Counter(), Counter()
    for _, line in docs[INDEX]:
        if line.startswith("## "):
            topic = None
        if header := re.match(r"\| `(\w+)` 组 ", line):
            topic = header[1]
        if row := re.match(r"\| (★ )?\[[^]]+\]\(((?:check|audit)_\w+)\.py\)", line):
            listed[topic, row[2]] += 1
            if row[1]:
                stars[row[2]] += 1
    expected = Counter((g, s) for g, names in GROUPS.items() if g != "mainline" for s in names)
    for group, name in (listed - expected) + (expected - listed):
        errors.append(f"checks/README.md: check topic row for {group}/{name}")
    if stars != Counter(GROUPS["mainline"]) or stars.keys() - scripts:
        errors.append("checks/README.md: starred scripts differ from mainline")
    for p in sorted(CHECKS.iterdir()):
        if p.suffix in {".py", ".txt"} and not linked[INDEX][p]:
            errors.append(f"{p.name}: missing from checks/README.md")
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(f"OK: {len(docs)} documents, {count} local links, {len(notes)} research notes, "
          f"{len(scripts)} finite checks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
