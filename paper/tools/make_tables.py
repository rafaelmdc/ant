"""Write the method choices and conclusions tables from s11_synthesis and the key-resources table from methods-4.
Run from the repository root: python3 paper/tools/make_tables.py
"""

import csv
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
sys.path.insert(0, str(PAPER / "tools"))
from make_floats import esc, italicise  # noqa: E402


def rows(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tx(s):
    s = italicise(esc(s.strip()))
    s = s.replace("->", r"$\to$").replace("→", r"$\to$")
    s = re.sub(r"`([^`]*)`", r"\\texttt{\1}", s)
    return s


T = ROOT / "docs/reports/s11_synthesis/tables"
a = rows(T / "table2_methods.tsv")
b = rows(T / "conclusions.tsv")
out = [
    r"\begin{table*}[t]",
    r"\caption{Method choices. For each step with alternative methods, the rule set in advance to choose between them and what the step found.\label{tab:method-choices}}",
    r"\footnotesize\tabcolsep=3pt",
    r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}c L{30mm} L{32mm} L{98mm}@{}}",
    r"\toprule",
    r"Step & Comparison & Decision rule & Finding\\",
    r"\midrule",
]
for r in a:
    out.append(
        f"{r['step']} & {tx(r['comparison'])} & {tx(r['decision_rule'])} & {tx(r['finding'])}\\\\"
    )
out += [r"\botrule", r"\end{tabular*}", r"\end{table*}"]
(PAPER / "floats/table-method-choices.tex").write_text("\n".join(out) + "\n", encoding="utf-8")

out = [
    r"\begin{table*}[!tp]",
    r"\caption{Robustness of conclusions across the applicable analyses.\label{tab:robustness}}",
    r"\footnotesize\tabcolsep=3pt",
    r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l L{80mm} l L{65mm}@{}}",
    r"\toprule",
    r"ID & Conclusion & Verdict & Depends on\\",
    r"\midrule",
]
for r in b:
    depends_on = tx(r["depends_on"]) or "---"
    out.append(f"{r['id']} & {tx(r['statement'])} & \\textbf{{{r['holds']}}} & {depends_on}\\\\")
out += [r"\botrule", r"\end{tabular*}", r"\end{table*}"]
(PAPER / "floats/table-robustness.tex").write_text("\n".join(out) + "\n", encoding="utf-8")

CITE = {
    "Vizueta et al. 2025": "vizueta2025",
    "O'Leary et al. 2016": "oleary2016",
    "UniProt Consortium": "uniprot2025",
    "Tegenfeldt et al. 2025": "tegenfeldt2025",
    "Manni et al. 2021": "manni2021",
    "Camacho et al. 2009": "camacho2009",
    "Eddy 2011": "eddy2011",
    "Mistry et al. 2021": "mistry2021",
    "Teufel et al. 2022": "teufel2022",
    "Katoh & Standley 2013": "katoh2013",
    "Capella-Gutiérrez et al. 2009": "capellagutierrez2009",
    "Minh et al. 2020": "minh2020a",
    "Kalyaanamoorthy et al. 2017": "kalyaanamoorthy2017",
    "Hoang et al. 2018": "hoang2018",
    "Price et al. 2010": "price2010",
    "Zhang et al. 2018": "zhang2018",
    "Ronquist et al. 2012": "ronquist2012",
    "Schliep 2011": "schliep2011",
    "Paradis & Schliep 2019": "paradis2019",
    "Suyama et al. 2006": "suyama2006",
    "Chen et al. 2000": "chen2000",
    "Stolzer et al. 2012": "stolzer2012",
    "Morel et al. 2020": "morel2020",
    "Li 2023": "li2023",
    "Revell 2024": "revell2024",
    "R Core Team": "rcore2025",
    "Cock et al. 2009": "cock2009",
}
k = rows(PAPER / "captions/key-resources.tsv")
out = [
    r"\begin{table*}[!tp]",
    r"\caption{Key resources. Versions are those pinned in the analysis environments.\label{tab:resources}}",
    r"\footnotesize\tabcolsep=3pt",
    r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l p{36mm} l p{50mm} p{42mm}@{}}",
    r"\toprule",
    r"Step & Resource & Version & Used for & Reference\\",
    r"\midrule",
]
prev = None
for r in k:
    keys = [CITE[c.strip()] for c in r["Reference"].split(";")]
    used = tx(r["Used for"]).replace("(Table 1)", r"(Table~\ref{tab:refs})")
    step = r["Step"] if r["Step"] != prev else ""
    prev = r["Step"]
    out.append(
        f"{step} & {tx(r['Resource'])} & {tx(r['Version'])} & {used} & \\citet{{{','.join(keys)}}}\\\\"
    )
out += [r"\botrule", r"\end{tabular*}", r"\end{table*}"]
(PAPER / "floats/table-resources.tex").write_text("\n".join(out) + "\n", encoding="utf-8")
print("tables written")
