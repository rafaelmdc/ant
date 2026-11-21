"""A tiny repository for the s03_homologs tests: raw data, references and the tools' outputs.

GAGA-0001 (GAGA, ant) has one gene of each kind, and its RefSeq annotation (GCF_000000001.1,
refseq_comparison) two Ag5 genes on the same assembly. GAGA-0002 has no BLAST hit.

GAGA-0001 proteins and what the rules should make of them:
- g1_i1: complete CAP domain, signal peptide, in the family    -> included
- g1_i2: shorter isoform of g1                                   -> excluded:other_isoform
- g2_i1: CAP plus a separate Crisp domain, in the family         -> excluded:extra_domain_in_family
- g3_i1: no CAP domain                                           -> excluded:no_domain
- g4_i1: CAP, no signal peptide, starts with M                   -> excluded:not_secreted
- g5_i1: CAP, signal peptide, outside the family                 -> excluded:outside_clade
"""

import csv
import gzip
import sys
from pathlib import Path

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s00_preparation"))
from build_sample_manifest import MANIFEST_FIELDS  # noqa: E402

BASE = "GAGA-0001_final_annotation_repfilt_addreannot"
STEM = "GCF_000000001.1_T"
GENOME = "ACGT" * 1000
SEQ = {
    "g1_i1": "M" + "K" * 199, "g1_i2": "M" + "K" * 120, "g2_i1": "M" + "Q" * 299,
    "g3_i1": "M" + "V" * 99, "g4_i1": "M" + "L" * 149, "g5_i1": "M" + "A" * 179,
    "XP_1.1": "M" + "K" * 198, "XP_2.1": "M" + "R" * 190,
}  # fmt: skip
# g1 and g2 both lie inside the RefSeq gene GeneID:11 (100-900): a split in GAGA.
GAGA_GENES = {
    "g1": (100, 400), "g2": (500, 900), "g3": (1200, 1300), "g4": (1500, 1600),
    "g5": (2000, 2200), "x1": (100, 200),
}  # fmt: skip
FAMILY_LEAVES = [
    "GAGA-0001__gaga__g1_i1", "GAGA-0001__gaga__g2_i1",
    "GAGA-0001__refseq__XP_1.1", "GAGA-0001__refseq__XP_2.1",
]  # fmt: skip
TREE = (
    "((ANCHOR__H1,ANCHOR__H2)1.000,GAGA-0001__gaga__g5_i1,"
    "(ANCHOR__P1,(ANCHOR__P2," + ",".join(FAMILY_LEAVES) + ")0.990)0.980);"
)
BAD_TREE = (
    "((ANCHOR__H1,GAGA-0001__gaga__g5_i1)1.000,"
    "(ANCHOR__P1,(ANCHOR__P2,ANCHOR__H2," + ",".join(FAMILY_LEAVES) + ")1.000)1.000);"
)


def gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode(), mtime=0))


def fasta(records: dict[str, str], descriptions: dict[str, str] | None = None) -> str:
    descriptions = descriptions or {}
    return "".join(
        f">{k}{' ' + descriptions[k] if k in descriptions else ''}\n{v}\n"
        for k, v in records.items()
    )


def tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def raw_data(root: Path) -> None:
    gaga = {k: v for k, v in SEQ.items() if k.startswith("g")}
    for dataset, proteins in (("GAGA-0001", gaga), ("GAGA-0002", {"x1_i1": "MKV"})):
        d = root / f"data/raw/gaga/{dataset}/{dataset}"
        base = BASE.replace("GAGA-0001", dataset)
        gz(d / f"{base}.pep.fasta.gz", fasta(proteins))
        gz(d / f"{base}.cds.fasta.gz", fasta({k: "ATG" for k in proteins}))
        genes = {p.split("_")[0] for p in proteins}
        gff = "".join(
            f"scfA\tx\tgene\t{GAGA_GENES[g][0]}\t{GAGA_GENES[g][1]}\t.\t+\t.\tID={g};hmmer\n"
            for g in sorted(genes)
        ) + "".join(
            f"scfA\tx\tmRNA\t1\t9\t.\t+\t.\tID={p};Parent={p.split('_')[0]}\n" for p in proteins
        )
        gz(d / f"{base}_v3fixed.gff3.gz", gff)
        gz(d / f"{dataset}_asm.softMasked.fasta.gz", f">scfA\n{GENOME.lower()}\n")
    r = root / "data/raw/refseq/GCF_000000001.1"
    gz(
        r / f"{STEM}_protein.faa.gz",
        fasta(
            {"XP_1.1": SEQ["XP_1.1"], "XP_2.1": SEQ["XP_2.1"]},
            {"XP_1.1": "venom allergen 3 [Test ant]", "XP_2.1": "venom allergen 5-like [Test ant]"},
        ),
    )
    gz(
        r / f"{STEM}_cds_from_genomic.fna.gz",
        ">lcl|NC_1_cds_XP_1.1_1 [gene=LOC11] [db_xref=GeneID:11] [protein_id=XP_1.1]\nATG\n"
        ">lcl|NC_1_cds_XP_2.1_2 [gene=LOC12] [db_xref=GeneID:12] [protein_id=XP_2.1]\nATG\n",
    )
    gz(
        r / f"{STEM}_genomic.gff.gz",
        "##gff-version 3\n"
        "NC_1\tGnomon\tgene\t100\t900\t.\t+\t.\tID=gene-LOC11;Dbxref=GeneID:11\n"
        "NC_1\tGnomon\tgene\t3000\t3500\t.\t+\t.\tID=gene-LOC12;Dbxref=GeneID:12\n",
    )
    gz(r / f"{STEM}_genomic.fna.gz", f">NC_1\n{GENOME}\n")
    gz(
        root / "data/raw/pfam/Pfam-A.39.0/Pfam-A.clans.tsv.gz",
        "PF00188\tCL0659\tCAP\tCAP\tCAP domain\nPF08562\tCL0213\tShK-like\tCrisp\tCrisp\n",
    )


def inventory(root: Path) -> None:
    ftp = f"http://x/{STEM}"
    gaga = {"source": "GAGA study annotation (ERDA)", "annotation": "GAGA", "bundle_size_bytes": 1}
    tsv(
        root / "data/inventory/download_manifest.tsv",
        [
            {"dataset_id": "GAGA-0001", "species": "Test ant", "role": "ant", **gaga,
             "bundle_url": "http://x/GAGA-0001_T.tar.gz"},
            {"dataset_id": "GAGA-0002", "species": "Other ant", "role": "ant", **gaga,
             "bundle_url": "http://x/GAGA-0002_T.tar.gz"},
            {"dataset_id": "GAGA-0001", "species": "Test ant", "role": "refseq_comparison",
             "source": "NCBI RefSeq", "assembly_accession": "GCF_000000001.1", "annotation": "RS",
             "protein_url": f"{ftp}_protein.faa.gz", "cds_url": f"{ftp}_cds_from_genomic.fna.gz",
             "gff_url": f"{ftp}_genomic.gff.gz", "genome_url": f"{ftp}_genomic.fna.gz"},
        ],
        MANIFEST_FIELDS,
    )  # fmt: skip
    (root / "config").mkdir(parents=True, exist_ok=True)
    params = (ROOT / "config/params.toml").read_text()
    (root / "config/params.toml").write_text(
        params.replace('families = ["ag5", "pla1"]', 'families = ["ag5"]')
    )
    tsv(
        root / "config/families.tsv",
        [{"family": "ag5", "scope": "core", "in_anchors": "P1;P2", "out_anchors": "H1;H2",
          "default_query_fasta": "data/references/queries/ag5.faa",
          "optional_supporting_query_fasta": "data/references/supporting/ag5.faa"}],
    )  # fmt: skip
    anchors = root / "data/references/anchors/ag5.faa"
    anchors.parent.mkdir(parents=True, exist_ok=True)
    anchors.write_text(
        ">P1 family=ag5 role=in species=A\nMKKK\n>P2 family=ag5 role=in species=B\nMKKQ\n"
        ">H1 family=ag5 role=out species=C\nMQQQ\n>H2 family=ag5 role=out species=C\nMQQR\n"
    )
    query = root / "data/references/queries/ag5.faa"
    query.parent.mkdir(parents=True, exist_ok=True)
    query.write_text(">P1 family=ag5\nMKKK\n")
    tsv(
        root / "results/s02_busco_qc/busco_summary.tsv",
        [
            {"dataset_id": i, "source": s, "complete": c, "below_threshold": b}
            for i, s, c, b in (
                ("GAGA-0001", "gaga", "98.0", "no"),
                ("GAGA-0002", "gaga", "85.0", "yes"),
                ("GAGA-0001", "refseq", "99.0", "no"),
            )
        ],
    )
    tsv(
        root / "results/s01_download/genome_comparison.tsv",
        [{"dataset_id": "GAGA-0001", "refseq_accession": "GCF_000000001.1", "status": "compared",
          "pct_gaga_bp_identical": "100.0"}],
    )  # fmt: skip


BLAST = {
    "gaga_GAGA-0001": [("g1_i1", 1e-50, 200.0, 1), ("g1_i2", 1e-30, 150.0, 1),
                       ("g2_i1", 1e-40, 180.0, 1), ("g3_i1", 1e-6, 40.0, 1),
                       ("g4_i1", 1e-20, 100.0, 1), ("g5_i1", 1e-10, 60.0, 1)],
    "gaga_GAGA-0002": [],
    "refseq_GCF_000000001.1": [("XP_1.1", 1e-50, 199.0, 1), ("XP_2.1", 1e-45, 190.0, 1)],
}  # fmt: skip
DOMAINS = {  # leaf -> (pfam, hmm_from, hmm_to, hmm_len, env_from, env_to)
    "GAGA-0001__gaga__g1_i1": [("PF00188", 1, 120, 126, 20, 150)],
    "GAGA-0001__gaga__g1_i2": [("PF00188", 1, 60, 126, 20, 90)],
    "GAGA-0001__gaga__g2_i1": [("PF00188", 1, 120, 126, 20, 150), ("PF08562", 1, 40, 50, 200, 240)],
    "GAGA-0001__gaga__g4_i1": [("PF00188", 1, 120, 126, 20, 140)],
    "GAGA-0001__gaga__g5_i1": [("PF00188", 1, 120, 126, 20, 150)],
    "GAGA-0001__refseq__XP_1.1": [("PF00188", 1, 120, 126, 20, 150)],
    "GAGA-0001__refseq__XP_2.1": [("PF00188", 1, 120, 126, 20, 150)],
}  # fmt: skip
NOT_SECRETED = {"GAGA-0001__gaga__g4_i1", "GAGA-0001__gaga__g3_i1"}


def blast_table(hits) -> str:
    return "".join(f"{p}\t{e}\t{b}\t{q}\t200\t234\t{q}\n" for p, e, b, q in hits)


def domtbl(leaves: list[str]) -> str:
    lines = ["# hmmscan domtblout"]
    for leaf in leaves:
        for pfam, hf, ht, hl, ef, et in DOMAINS.get(leaf, []):
            name = "CAP" if pfam == "PF00188" else "Crisp"
            lines.append(
                f"{name} {pfam}.1 {hl} {leaf} - 300 1e-30 100 0.1 1 1 1e-30 1e-30 99 0.1 "
                f"{hf} {ht} {ef} {et} {ef} {et} 0.9 description"
            )
    return "\n".join(lines) + "\n"


def signalp(leaves: list[str]) -> str:
    rows = "".join(
        f"{leaf}\t{'OTHER' if leaf in NOT_SECRETED else 'SP'}\t0.5\t0.5\t\n" for leaf in leaves
    )
    return "# SignalP-6.0\n# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n" + rows


ANCHOR_DOMAINS = {a: [("PF00188", 1, 126, 126, 20, 160)] for a in ("P1", "P2", "H1", "H2")}


def anchor_domtbl(domains: dict | None = None) -> str:
    """hmmscan's table for the anchors: every anchor covers the whole CAP model by default."""
    table = dict(ANCHOR_DOMAINS, **(domains or {}))
    saved = dict(DOMAINS)
    DOMAINS.update(table)
    try:
        return domtbl(sorted(table))
    finally:
        DOMAINS.clear()
        DOMAINS.update(saved)


def tool_outputs(
    root: Path, interim: Path, tree: str = TREE, anchor_domains: dict | None = None
) -> None:
    """The BLAST, hmmscan, SignalP and FastTree outputs run.sh would leave in interim."""
    for name, hits in BLAST.items():
        path = interim / f"blast/ag5/{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(blast_table(hits))
    leaves = sorted(
        f"{'GAGA-0001' if n != 'gaga_GAGA-0002' else 'GAGA-0002'}__{n.split('_')[0]}__{p}"
        for n, hits in BLAST.items()
        for p, *_ in hits
    )
    family = interim / "ag5"
    family.mkdir(parents=True, exist_ok=True)
    (family / "domains.domtbl").write_text(domtbl(leaves))
    (family / "anchors.domtbl").write_text(anchor_domtbl(anchor_domains))
    (family / "signalp").mkdir(exist_ok=True)
    (family / "signalp/prediction_results.txt").write_text(signalp(leaves))
    (family / "tree").mkdir(exist_ok=True)
    (family / "tree/exploratory.treefile").write_text(tree + "\n")
    (family / "tree/exploratory.log").write_text("FastTree log\n")
    (family / "tree/tree_input.aln").write_text(">x\nM\n")
    (family / "tree/tree_input.trimmed.aln").write_text(">x\nM\n")
    (family / "tree/exploratory.iqtree").write_text("IQ-TREE report\n")


def set_method(root: Path, method: str) -> None:
    """Give ag5 this exploratory-tree method in the throwaway repository's params."""
    params = root / "config/params.toml"
    text, start = params.read_text(), "exploratory_method = {"
    head, rest = text.split(start, 1)
    params.write_text(f'{head}{start} ag5 = "{method}" }}{rest.split("}", 1)[1]}')


def repo(tmp_path: Path, method: str = "fasttree") -> Path:
    root = tmp_path / "repo"
    raw_data(root)
    inventory(root)
    set_method(root, method)
    return root
