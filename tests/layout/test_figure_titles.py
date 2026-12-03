"""Report figures carry no pipeline figure number in their drawn titles (the paper numbers them)."""

import re

from tests.conftest import ROOT

# A drawn title is a string that starts with a figure label such as "Fig. S7a." or "Fig. 2.".
LABEL = re.compile(r"""["'](?:f")?Fig\. ?(?:S?\d|\{)""")


def test_no_drawn_title_starts_with_a_figure_number():
    hits = []
    for path in sorted(ROOT.glob("scripts/s*/figure*")) + sorted(
        ROOT.glob("scripts/s*/figure_data.py")
    ):
        for n, line in enumerate(path.read_text().splitlines(), 1):
            if LABEL.search(line) and not line.lstrip().startswith(("#", '"""')):
                hits.append(f"{path.relative_to(ROOT)}:{n}")
    assert hits == []
