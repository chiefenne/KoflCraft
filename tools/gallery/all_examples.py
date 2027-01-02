"""Put every example of the gallery's pages on docs/gallery.md as well.

    python3 tools/gallery/all_examples.py [--check]

The pages in docs/gallery/ are the source. This script copies their entries
below the line `<!-- examples:start -->` of docs/gallery.md, page by page,
with the links made to fit, and writes the list by number. Run it after every
change of a page; --check only says whether docs/gallery.md is up to date.
"""

import posixpath
import re
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parents[2] / "docs"
START = "<!-- examples:start -->"
PAGES = ["polyhedral", "assemblies", "2d", "block", "proposed-blocks", "blocking-by-hand", "motion", "porous"]
# entries whose picture stays on their own page; here only a link
LINK_ONLY = {("motion", "engine-chamber-valve"), ("motion", "engine-planner")}
ENTRY = re.compile(r'<a id="([\w-]+)"></a>\n## (\w+)\. (.+)\n')


def relink(text, page, anchors):
    """Make the links of docs/gallery/<page>.md fit docs/gallery.md."""
    def fit(target):
        if re.match(r"[a-z]+:", target):
            return target
        path, _, anchor = target.partition("#")
        other = posixpath.splitext(path)[0] if path else page
        if anchor in anchors.get(other, ()) and "/" not in other:
            return f"#{other}-{anchor}"
        path = posixpath.normpath(posixpath.join("gallery", path or f"{page}.md"))
        return f"{path}#{anchor}" if anchor else path

    parts = re.split(r"(^```.*?^```$)", text, flags=re.S | re.M)
    for k in range(0, len(parts), 2):
        parts[k] = re.sub(r"\]\(([^)\s]+)\)", lambda m: f"]({fit(m[1])})", parts[k])
        parts[k] = re.sub(r'(src|href)="([^"]+)"', lambda m: f'{m[1]}="{fit(m[2])}"', parts[k])
    return "".join(parts)


def build():
    pages = {}
    for page in PAGES:
        text = (DOCS / "gallery" / f"{page}.md").read_text()
        found = list(ENTRY.finditer(text))
        ends = [m.start() for m in found[1:]] + [len(text)]
        entries = [(m[1], m[2], m[3], re.split(r"^---$", text[m.end():end], flags=re.M)[0].strip())
                   for m, end in zip(found, ends)]
        pages[page] = (re.match(r"# (.+)", text)[1], entries)
    anchors = {page: {e[0] for e in entries} for page, (_, entries) in pages.items()}

    rows = [(number, name, page, anchor) for page, (_, entries) in pages.items() for anchor, number, name, _ in entries]
    rows.sort(key=lambda r: (not r[0].startswith("M"), int(re.search(r"\d+", r[0])[0]), r[0]))
    out = [START, "<details>\n<summary><b>List of all examples by number</b></summary>\n",
           "| # | Example | Category |\n|---|---|---|"]
    out[-1] += "".join(f"\n| {n} | [{name}](#{page}-{a}) | [{pages[page][0]}](gallery/{page}.md) |" for n, name, page, a in rows)
    out.append("\n</details>\n\n## All examples\n")
    out.append("Scroll through everything, or jump to a category:\n"
               + " ·\n".join(f"[{title}](#all-{page})" for page, (title, _) in pages.items()) + ".\n")
    for page, (title, entries) in pages.items():
        out.append(f'---\n\n<a id="all-{page}"></a>\n## {title}\n\n'
                   f"[Only these examples, and how to run them →](gallery/{page}.md) · [to the top](#example-gallery)\n")
        for anchor, number, name, body in entries:
            if (page, anchor) in LINK_ONLY:
                body = f"[Picture and commands](gallery/{page}.md#{anchor})"
            else:
                body = relink(body, page, anchors)
            out.append(f'<a id="{page}-{anchor}"></a>\n### {number}. {name}\n\n{body}\n')
    return "\n".join(out)


def main():
    path = DOCS / "gallery.md"
    old = path.read_text()
    new = old[:old.index(START)] + build()
    if "--check" in sys.argv:
        sys.exit(0 if new == old else "docs/gallery.md is not up to date: run python3 tools/gallery/all_examples.py")
    path.write_text(new)


if __name__ == "__main__":
    main()
