"""Write paper/floats/<folder>.tex from each figure's caption.txt.

Escapes LaTeX, italicises genus and species names (genera from config/taxa_selection.tsv
plus the reference species), and turns figure citations into \\ref to the paper's numbering.
Run from the repository root: python3 paper/tools/make_floats.py
"""

import csv
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
LABEL = {
    "methods-1": "fig:overview",
    "figure-1": "fig:genesets",
    "figure-2": "fig:speciestree",
    "figure-3": "fig:genetrees",
    "figure-4": "fig:codon",
    "figure-5": "fig:events",
    "figure-6": "fig:reanalysis",
    "figure-7": "fig:traits",
    "methods-2": "fig:funnel",
    "methods-3": "fig:lossrule",
}
# Folder numbers as the captions cite them ("Fig. 5" = folder figure-5).
CITED = {f"{i}": LABEL[f"figure-{i}"] for i in range(1, 8)}

epithets = {
    "invicta",
    "vulgaris",
    "chinensis",
    "mellifera",
    "vitripennis",
    "canadensis",
    "dominula",
    "pilosula",
    "pharaonis",
    "humile",
}
genera = {
    "Solenopsis",
    "Vespula",
    "Brachyponera",
    "Nasonia",
    "Polistes",
    "Apis",
    "Mystrium",
    "Acromyrmex",
}
with open(ROOT / "config" / "taxa_selection.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        parts = row["species"].split()
        genera.add(parts[0])
        if len(parts) > 1:
            epithets.add(parts[1])

ESC = {"\\": r"\textbackslash{}", "%": r"\%", "&": r"\&", "_": r"\_", "#": r"\#", "$": r"\$"}


def esc(t):
    t = "".join(ESC.get(c, c) for c in t)
    t = (
        t.replace("≥", r"$\geq$")
        .replace("≤", r"$\leq$")
        .replace("×", r"$\times$")
        .replace("ψ", r"$\psi$")
    )
    SUP = {
        "⁻": r"\textminus{}",
        "⁰": "0",
        "¹": "1",
        "²": "2",
        "³": "3",
        "⁴": "4",
        "⁵": "5",
        "⁶": "6",
        "⁷": "7",
        "⁸": "8",
        "⁹": "9",
    }
    t = re.sub(
        "[" + "".join(SUP) + "]+",
        lambda m: r"\textsuperscript{" + "".join(SUP[c] for c in m.group(0)) + "}",
        t,
    )
    t = t.replace("−", r"\textminus{}").replace("†", r"\textdagger{}")
    return t


def italicise(t):
    g = "|".join(sorted(genera, key=len, reverse=True))
    # Genus + epithet (not 'sp.' / 'cf.'), genus alone, and abbreviated binomials (M. pharaonis).
    e = "|".join(sorted(epithets, key=len, reverse=True))
    t = re.sub(rf"\b({g})(\s+(?:{e}))?\b", lambda m: r"\textit{" + m.group(0) + "}", t)
    t = re.sub(
        r"\b([A-Z])\. ([a-z]{4,})\b",
        lambda m: (
            r"\textit{" + m.group(0) + "}"
            if m.group(1) in {x[0] for x in genera} and m.group(2) in epithets
            else m.group(0)
        ),
        t,
    )
    return t


def refs(t):
    t = re.sub(
        r"\bFig\. (\d)([a-d]?)", lambda m: "Fig.~\\ref{%s}%s" % (CITED[m.group(1)], m.group(2)), t
    )
    return t


def caption(folder):
    raw = (PAPER / "captions" / f"{folder}.txt").read_text(encoding="utf-8").strip()
    raw = re.sub(r"^(Figure|Table) [A-Z]?\d+\.\s*", "", raw)
    first, rest = re.match(r"(.+?\.)(\s.*|)$", raw, re.S).groups()
    body = refs(italicise(esc(first))), refs(italicise(esc(rest)))
    # Panel letters in bold, as in the figures.
    rest = re.sub(r"\(([a-d])\)", r"(\\textbf{\1})", body[1])
    return r"\textbf{" + body[0] + "}" + rest


def main():
    for folder, label in LABEL.items():
        tex = (
            "\\begin{figure*}[!tp]\n\\centering\n\\fig{%s}\n\\caption{%s}\\label{%s}\n\\end{figure*}\n"
            % (folder, caption(folder), label)
        )
        (PAPER / "floats" / f"{folder}.tex").write_text(tex, encoding="utf-8")
        print(folder, label)


if __name__ == "__main__":
    main()
