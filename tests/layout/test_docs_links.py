"""Every relative link in the tracked Markdown files must point to an existing path.

data/sources/ is excluded: it holds verbatim third-party snapshots whose links point into the
upstream repositories, and their checksums forbid editing them.
"""

import re
import subprocess

from tests.conftest import ROOT

LINK = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")


def _markdown_files():
    out = subprocess.run(
        ["git", "ls-files", "*.md"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return [
        ROOT / p for p in out.split() if not p.startswith(("docs/superpowers/", "data/sources/"))
    ]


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
