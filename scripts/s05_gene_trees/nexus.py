"""The MrBayes input and its consensus tree (PDR, Steps 4-5 rules). Standard library only.

Taxon names must already be safe (t0001...; s04_alignment/names.py). The chains start from the ML
tree, without its support labels, perturbed `nperts` times each. sump and sumt run in the same
file after the MCMC; the consensus keeps every compatible split with its posterior probability.
"""

import re
from pathlib import Path

SAFE = re.compile(r"t\d{4}")


def nexus(records: list[tuple[str, str]], start_tree: str, model: tuple[str, str],
          settings: dict, ngen: int, seed: int) -> str:  # fmt: skip
    unsafe = [name for name, _ in records if not SAFE.fullmatch(name)]
    if unsafe:
        raise ValueError(f"taxon names must be safe (t0001...), not {unsafe[:3]}")
    matrix, rates = model
    tree = re.sub(r"\)[^:,();]+", ")", start_tree.strip())  # drop support labels
    rows = "\n".join(f"  {name} {seq}" for name, seq in records)
    s = settings
    return f"""#NEXUS
begin data;
  dimensions ntax={len(records)} nchar={len(records[0][1])};
  format datatype=protein gap=- missing=?;
  matrix
{rows}
  ;
end;

begin trees;
  tree mltree = [&U] {tree}
end;

begin mrbayes;
  set autoclose=yes nowarn=yes seed={seed} swapseed={seed};
  set usebeagle=yes beagledevice=cpu beagleprecision=double beaglesse=yes beaglescaling=dynamic;
  lset rates={rates} ngammacat=4;
  prset aamodelpr=fixed({matrix});
  mcmcp ngen={ngen} nruns={s["nruns"]} nchains={s["nchains"]} samplefreq={s["samplefreq"]}
        printfreq=1000 diagnfreq={s["diagnfreq"]} stoprule=yes stopval={s["stopval"]}
        burninfrac={s["burninfrac"]} relburnin=yes nperts={s["nperts"]} checkpoint=no;
  startvals tau=mltree V=mltree;
  mcmc;
  sump;
  sumt conformat=simple contype=allcompat;
end;
"""


def read_consensus(path: Path) -> str:
    """The first consensus tree of a .con.tre file (with probabilities), with taxon names."""
    text = path.read_text()
    block = text[
        text.index("translate") + len("translate") : text.index(";", text.index("translate"))
    ]
    names = dict(item.split() for item in block.replace(",", "\n").splitlines() if item.strip())
    tree = re.search(r"tree con_all_compat = (.*?;)", text).group(1)
    return re.sub(r"([(,])(\d+)(?=[:,)])", lambda m: m.group(1) + names[m.group(2)], tree)
