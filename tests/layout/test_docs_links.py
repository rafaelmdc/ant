"""Every relative link in the tracked Markdown files must point to an existing path and heading.

data/sources/ is excluded: it holds verbatim third-party snapshots whose links point into the
upstream repositories, and their checksums forbid editing them.
"""

import re
import subprocess
from collections import Counter

from tests.conftest import ROOT

LINK = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")


def _markdown_files():
    out = subprocess.run(
        ["git", "ls-files", "*.md"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return [
        ROOT / p
        for p in out.split()
        if not p.startswith(("docs/development/superpowers/", "data/sources/"))
    ]


def _anchors(md):
    """The anchors GitHub gives a file's headings (a repeated heading gets -1, -2, ...)."""
    seen, out, fenced = Counter(), set(), False
    for line in md.read_text().splitlines():
        fenced ^= line.lstrip().startswith("```")
        heading = re.match(r"#{1,6} (.*)", line)
        if fenced or not heading:
            continue
        text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", heading[1]).strip().lower()
        slug = re.sub(r"[^\w\- ]", "", text).replace(" ", "-")
        out.add(f"{slug}-{seen[slug]}" if seen[slug] else slug)
        seen[slug] += 1
    return out


def test_anchors_resolve():
    broken = []
    for md in _markdown_files():
        for target in LINK.findall(md.read_text()):
            if target.startswith(("http://", "https://", "mailto:")) or "#" not in target:
                continue
            path, _, anchor = target.partition("#")
            page = (md.parent / path) if path else md
            if page.suffix == ".md" and page.exists() and anchor not in _anchors(page):
                broken.append(f"{md.relative_to(ROOT)} -> {target}")
    assert broken == []


def test_relative_markdown_links_resolve():
    broken = []
    for md in _markdown_files():
        for target in LINK.findall(md.read_text()):
            if target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            path = target.split("#", 1)[0]
            if path and not (md.parent / path).exists():
                broken.append(f"{md.relative_to(ROOT)} -> {target}")
    assert broken == []
