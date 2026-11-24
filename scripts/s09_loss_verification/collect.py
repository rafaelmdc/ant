#!/usr/bin/env python3
"""Step 9's tables, from the genome searches (PDR, Step 9 rules).

    collect.py targets ROOT                            one line per genome: key, genome file
    collect.py genome-tables GENOME_FASTA MIN_GAP LENGTHS GAPS
    collect.py subjects ROOT OUT_FASTA OUT_TSV         proteins a locus is compared with
    collect.py loci ROOT ENTRIES OUT_DIR               the loci of every genome and their proteins
    collect.py tables ROOT ENTRIES WORK OUT_DIR        everything else (blastp.tsv in WORK)

ENTRIES is a table of target key and cache folder (tblastn.tsv, regions.tsv, miniprot.gff,
lengths.tsv, gaps.tsv). Standard library only.
"""

import csv
import importlib.util
import sys
import tomllib
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s01_download"))
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from consistency import fasta_digests  # noqa: E402
from loci import sequence_map  # noqa: E402


def _load(name: str):
    if f"s09_{name}" in sys.modules:
        return sys.modules[f"s09_{name}"]
    spec = importlib.util.spec_from_file_location(f"s09_{name}", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[f"s09_{name}"] = module
    spec.loader.exec_module(module)
    return module


genomes, loci9, classify = _load("genomes"), _load("loci9"), _load("classify")
lineages, verdicts = _load("lineages"), _load("verdicts")
comparison, controls, positions = _load("comparison"), _load("controls"), _load("positions")

FIELDS = {
    "loci": ["locus", "dataset_id", "source", "sample", "family", "scaffold", "start", "end",
             "strand", "query", "qstart", "qend", "qlen", "frameshifts", "stops", "status",
             "defects", "near_edge", "annotation", "genes", "call", "nearest", "top",
             "refseq_label"],
    "losses": ["family", "method", "species_tree", "root", "branch", "verdict", "statuses",
               "sister_copies"],
    "branch_verdicts": ["family", "branch", "label", "robust", "max", "verified", "refuted_max",
                        "unresolved_max", "ambiguous", "depends_on"],
    "surviving": ["family", "method", "species_tree", "root", "losses", "verified", "refuted",
                  "unresolved"],
    "absences": ["dataset_id", "species", "family", "busco_complete", "busco_below_threshold",
                 "class", "loci", "defects"],
    "missed_copies": ["locus", "dataset_id", "source", "sample", "family", "scaffold", "start",
                      "end", "strand", "nearest", "protein"],
    "comparison": ["dataset_id", "family", "class", "gaga_genes", "refseq_genes", "loci",
                   "loci_status", "refseq_labels", "verdict"],
    "queue": ["dataset_id", "source", "family", "reason", "item", "verdict", "loci"],
    "sensitivity": ["dataset_id", "family", "copies", "recovered", "missed"],
    "sensitivity_rates": ["family", "copies", "recovered", "rate", "passes"],
    "positions": ["dataset_id", "family", "gene", "copy", "scaffold", "start", "end", "strand",
                  "end_distance", "scaffold_n50", "cluster"],
    "merged_models": ["dataset_id", "source", "query", "scaffold", "start", "end", "strand",
                      "qstart", "qend", "qlen", "score", "separate_models", "genes"],
    "clusters": ["dataset_id", "family", "cluster", "genes", "size", "neighbour_pairs",
                 "sister_pairs"],
}  # fmt: skip


def _tsv(path: Path) -> list[dict]:
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(out: Path, name: str, rows: list[dict]) -> None:
    text = "\t".join(FIELDS[name]) + "\n"
    text += "".join("\t".join(str(r[f]) for f in FIELDS[name]) + "\n" for r in rows)
    (out / f"{name}.tsv").write_text(text)


def _params(root: Path) -> dict:
    return tomllib.loads((root / "config/params.toml").read_text())


def _families(root: Path) -> list[str]:
    return _params(root)["s03_homologs"]["families"]


def _candidates(root: Path) -> dict[str, list[dict]]:
    return {f: _tsv(root / f"results/s03_homologs/{f}/candidates.tsv") for f in _families(root)}


def subjects(root: Path) -> list[dict]:
    """Every protein a locus is compared with: name, family, kind (member, reject, undetermined)."""
    kinds = {"included": "member", "excluded:outside_clade": "reject"}
    wanted: dict[tuple[str, str], dict[str, tuple[str, str]]] = defaultdict(dict)
    for family, rows in _candidates(root).items():
        for r in rows:
            # Not secreted, without the domain, or with an extra domain: undetermined.
            kind = kinds.get(r["status"], "undetermined")
            if r["status"] != "excluded:other_isoform":
                found = wanted[(r["dataset_id"], r["source"])]
                if found.get(r["protein"], ("", ""))[0] != "member":
                    found[r["protein"]] = (kind, family)
    out = []
    for dataset, source, path in genomes.proteomes(root):
        mine = wanted.get((dataset, source), {})
        for name, seq in genomes.sequences(path):
            if name in mine:
                kind, family = mine[name]
                out.append({"name": f"{dataset}__{source}__{name}", "family": family,
                            "kind": kind, "sequence": seq.rstrip("*")})  # fmt: skip
    found = {r["name"] for r in out}
    missing = [f"{d}__{s}__{p}" for (d, s), m in wanted.items() for p in m
               if f"{d}__{s}__{p}" not in found]  # fmt: skip
    if missing:
        raise ValueError(f"candidate proteins without a sequence: {missing[:3]}")
    for family in _families(root):
        anchors = root / f"data/references/anchors/{family}.faa"
        for name, seq in genomes.sequences(anchors):
            header = next(x for x in anchors.read_text().splitlines()
                          if x.startswith(f">{name}"))  # fmt: skip
            kind = "reject" if "role=out" in header else "member"
            out.append({"name": f"ANCHOR__{name}", "family": family, "kind": kind,
                        "sequence": seq})  # fmt: skip
    return out


class Genome:
    """One searched genome: its loci and annotated genes."""

    def __init__(self, target, entry: Path, params: dict) -> None:
        self.target = target
        self.lengths = {r["scaffold"]: int(r["length"]) for r in _tsv(entry / "lengths.tsv")}
        self.gaps = defaultdict(list)
        for r in _tsv(entry / "gaps.tsv"):
            self.gaps[r["scaffold"]].append((int(r["start"]), int(r["end"])))
        self.entry = entry
        regions = loci9.read_regions(entry / "regions.tsv")
        self.models = loci9.parse_miniprot((entry / "miniprot.gff").read_text(), regions)
        kept, self.merged_models = loci9.set_aside(self.models, params["min_coverage"])
        self.loci = loci9.merge(kept, params["locus_overlap"])

    def names(self) -> list[str]:
        return [f"{self.target.key}__L{i:04d}" for i in range(1, len(self.loci) + 1)]


def _load_genomes(root: Path, entries: Path) -> list[Genome]:
    folder = {r["key"]: Path(r["entry"]) for r in _tsv(entries)}
    params = _params(root)["s09_loss_verification"]
    return [Genome(t, folder[t.key], params) for t in genomes.targets(root)]


def _query_family(root: Path) -> dict[str, str]:
    return {
        name: f
        for f in _families(root)
        for name, _ in genomes.sequences(root / f"results/s03_homologs/{f}/{f}.faa")
    }


def _refseq_accessions(root: Path) -> dict[str, str]:
    return {r["dataset_id"]: r["assembly_accession"]
            for r in _tsv(root / "data/inventory/download_manifest.tsv")
            if r["role"] == "refseq_comparison"}  # fmt: skip


class Tables:
    def __init__(self, root: Path, entries: Path, work: Path) -> None:
        self.root, self.work = root, work
        self.params = _params(root)["s09_loss_verification"]
        self.families, self.candidates = _families(root), _candidates(root)
        self.genomes = _load_genomes(root, entries)
        self.by_key = {g.target.key: g for g in self.genomes}
        self.subjects = {r["name"]: r for r in _tsv(work / "subjects.tsv")}
        self.kinds = {n: r["kind"] for n, r in self.subjects.items()}
        self.query_family = _query_family(root)
        self.copies = set(self.query_family)
        best = defaultdict(list)
        for line in (work / "blastp.tsv").read_text().splitlines():
            q, s, score = line.split("\t")
            best[q].append((s, float(score)))
        self.best = {q: list(v) for q, v in best.items()}
        self.shared_map: dict[str, dict[str, str]] = {}
        self.labels: dict[str, list] = {}
        self.accessions = _refseq_accessions(root)
        pairs = _tsv(root / "results/s03_homologs/annotation_comparison.tsv")
        shared = {r["dataset_id"] for r in pairs if r["shared_assembly"] == "yes"}
        for g in self.genomes:
            t = g.target
            if t.source == "refseq":
                self.labels[t.key] = comparison.refseq_labels(t.gff)
            elif t.dataset_id in shared:
                gff = genomes.refseq_gff(root, self.accessions[t.dataset_id])
                other = genomes._one(gff.parent, "*_genomic.fna.gz")
                self.shared_map[t.dataset_id] = sequence_map(fasta_digests(t.genome),
                                                             fasta_digests(other))  # fmt: skip
                self.labels[t.key] = comparison.refseq_labels(gff)
        self.rows = [r for g in self.genomes for r in self._loci(g)]
        self.sample = defaultdict(list)
        for r in self.rows:
            if r["sample"]:
                self.sample[r["dataset_id"]].append(r)

    def statuses(self, t) -> dict[str, dict[str, str]]:
        return {f: classify.gene_statuses(rows, t.dataset_id, t.source)
                for f, rows in self.candidates.items()}  # fmt: skip

    def _loci(self, g: Genome) -> list[dict]:
        t = g.target
        status = self.statuses(t)
        merged: dict[str, str] = {}
        for f in self.families:
            for gene, s in status[f].items():
                if merged.get(gene) != "member":
                    merged[gene] = s
        g.genes = classify.gff_genes(t.gff, t.source, merged)
        by_scaffold = defaultdict(list)
        for x in g.genes:
            by_scaffold[x.scaffold].append(x)
        out = []
        for name, locus in zip(g.names(), g.loci, strict=True):
            m, best = locus.model, self.best.get(name, [])
            kind, genes = classify.annotation(locus, by_scaffold[m.scaffold])
            state, defects = classify.status(locus, g.gaps, g.lengths, self.params)
            top_score = max((s for _, s in best), default=None)
            top = {s for s, score in best if score == top_score}
            families = {self.subjects[s]["family"] for s in top}
            family = sorted(families)[0] if families else self.query_family[m.query]
            near = classify.nearest(best, {c for c in self.copies
                                           if self.query_family[c] == family})  # fmt: skip
            scaffold = m.scaffold
            if t.dataset_id in self.shared_map and t.source == "gaga":
                scaffold = self.shared_map[t.dataset_id].get(m.scaffold, "")
            label = comparison.labels_on(self.labels.get(t.key, []), scaffold, m.strand, m.start,
                                         m.end)  # fmt: skip
            out.append({
                "locus": name, "dataset_id": t.dataset_id, "source": t.source,
                "sample": t.sample, "family": family, "scaffold": m.scaffold, "start": m.start,
                "end": m.end, "strand": m.strand, "query": m.query, "qstart": m.qstart,
                "qend": m.qend, "qlen": m.qlen, "frameshifts": m.frameshifts, "stops": m.stops,
                "status": state, "defects": defects,
                "near_edge": classify.near_edge(locus, g.gaps, g.lengths, self.params["edge_bp"]),
                "annotation": kind, "genes": genes,
                "call": classify.family_call(best, self.kinds), "nearest": frozenset(near),
                "top": frozenset(top), "refseq_label": label, "protein": m.protein,
            })  # fmt: skip
        return out

    def loci_rows(self) -> list[dict]:
        return [{**r, "sample": "yes" if r["sample"] else "no",
                 "near_edge": "yes" if r["near_edge"] else "no", "genes": ",".join(r["genes"]),
                 "nearest": ",".join(sorted(r["nearest"])), "top": ",".join(sorted(r["top"]))}
                for r in self.rows]  # fmt: skip

    def merged_models(self) -> list[dict]:
        """The models set aside because several whole genes lie inside them."""
        return [{"dataset_id": g.target.dataset_id, "source": g.target.source, "query": m.query,
                 "scaffold": m.scaffold, "start": m.start, "end": m.end, "strand": m.strand,
                 "qstart": m.qstart, "qend": m.qend, "qlen": m.qlen, "score": m.score,
                 "separate_models": n, "genes": ",".join(sorted(
                     x.name for x in g.genes if (x.scaffold, x.strand) == (m.scaffold, m.strand)
                     and loci9.overlap(m.cds, x.cds)))}
                for g in self.genomes for m, n in g.merged_models]  # fmt: skip

    def missed(self) -> list[dict]:
        return [{**r, "sample": "yes" if r["sample"] else "no",
                 "nearest": ",".join(sorted(r["nearest"]))}
                for r in self.rows if r["annotation"] == "none" and r["call"] == "family"
                and r["status"] == "intact"]  # fmt: skip

    def losses(self) -> tuple[list[dict], list[dict], list[dict]]:
        report = self.root / "docs/reports/s08_reconciliation/tables"
        branches = _tsv(report / "branches.tsv")
        ids = {frozenset(b["members"].split(",")): b["branch"] for b in branches}
        label = {b["branch"]: b["label"] for b in branches}
        robust = {(r["family"], r["branch"]): r for r in _tsv(report / "robust.tsv")
                  if r["event"] == "losses"}  # fmt: skip
        analyses = lineages.load_analyses(self.root)
        rows, per_branch, surviving = [], defaultdict(dict), []
        for run, found in analyses.items():
            family, method, tree, root_name = run
            tally: dict[str, int] = defaultdict(int)
            for x in found:
                status = {s: verdicts.species_status(self.sample[s], family, x.sister)
                          for s in sorted(x.clade)}  # fmt: skip
                verdict = verdicts.loss_verdict(status)
                tally[verdict] += 1
                per_branch[(family, ids[x.clade])].setdefault(run, []).append(verdict)
                rows.append({"family": family, "method": method, "species_tree": tree,
                             "root": root_name, "branch": ids[x.clade], "verdict": verdict,
                             "statuses": ",".join(f"{s}={v}" for s, v in status.items()),
                             "sister_copies": ",".join(sorted(x.sister))})  # fmt: skip
            surviving.append({"family": family, "method": method, "species_tree": tree,
                              "root": root_name, "losses": len(found),
                              **{k: tally[k] for k in
                                 ("verified", "refuted", "unresolved")}})  # fmt: skip
        branch_rows = []
        for (family, branch), r in sorted(robust.items()):
            runs = [run for run in analyses if run[0] == family]
            verdict = verdicts.branch([per_branch[(family, branch)].get(run, []) for run in runs],
                                      int(r["robust"]))  # fmt: skip
            branch_rows.append({"family": family, "branch": branch, "label": label[branch],
                                "robust": r["robust"], "max": r["max"], **verdict,
                                "depends_on": r["depends_on"]})  # fmt: skip
        return rows, branch_rows, surviving

    def absences(self) -> list[dict]:
        out = []
        for c in _tsv(self.root / "results/s03_homologs/copy_number.tsv"):
            if c["role"] == "refseq_comparison" or int(c["members"]):
                continue
            mine = [r for r in self.sample[c["dataset_id"]] if r["family"] == c["family"]
                    and r["annotation"] != "member" and r["call"] != "not_family"]  # fmt: skip
            out.append({**{k: c[k] for k in ("dataset_id", "species", "family", "busco_complete",
                                             "busco_below_threshold")},
                        "class": comparison.absence(self.sample[c["dataset_id"]], c["family"]),
                        "loci": ",".join(r["locus"] for r in mine),
                        "defects": ",".join(str(r["defects"]) for r in mine)})  # fmt: skip
        return out

    def _genome(self, dataset: str, source: str) -> Genome:
        """The genome an annotation's item is searched in: its own, or GAGA's when shared."""
        key = f"{dataset}__{source}"
        return self.by_key.get(key) or self.by_key[f"{dataset}__gaga"]

    def _of(self, g: Genome) -> list[dict]:
        t = g.target
        return [r for r in self.rows if (r["dataset_id"], r["source"]) == (t.dataset_id, t.source)]

    def _refseq_genes(self, dataset: str) -> dict[str, object]:
        """RefSeq genes in GAGA coordinates (shared assembly), by gene ID."""
        gff = genomes.refseq_gff(self.root, self.accessions[dataset])
        back = {v: k for k, v in self.shared_map[dataset].items()}
        return {x.name: x._replace(scaffold=back[x.scaffold])
                for x in classify.gff_genes(gff, "refseq", {}) if x.scaffold in back}  # fmt: skip

    def comparison(self) -> list[dict]:
        out = []
        for r in _tsv(self.root / "results/s03_homologs/locus_comparison.tsv"):
            if r["class"] == "match":
                continue
            g = self.by_key[f"{r['dataset_id']}__gaga"]
            own = {x.name: x for x in g.genes}
            other = self._refseq_genes(r["dataset_id"])
            names_g = [x for x in r["gaga_genes"].split(";") if x]
            names_r = [x for x in r["refseq_genes"].split(";") if x]
            spans = [own[x] for x in names_g if x in own]
            spans += [other[x] for x in names_r if x in other]
            row = {**r, "loci": "", "loci_status": "", "refseq_labels": "", "verdict": "unresolved"}
            if spans and len(spans) == len(names_g) + len(names_r):
                found = {x["locus"]: x for s in spans for x in comparison.in_span(
                    [y for y in self._of(g) if y["family"] == r["family"]],
                    s.scaffold, s.strand, s.cds[0][0], s.cds[-1][1])}  # fmt: skip
                loci = list(found.values())
                row |= {"loci": ",".join(found), "loci_status": ",".join(
                            f"{x['call']}:{x['status']}:{x['defects']}" for x in loci),
                        "refseq_labels": ",".join(sorted({x["refseq_label"] for x in loci} - {""})),
                        "verdict": comparison.locus_verdict(r["class"], loci, len(names_g),
                                                            len(names_r))}  # fmt: skip
            out.append(row)
        return out

    def queue(self) -> list[dict]:
        out = []
        for r in _tsv(self.root / "results/s03_homologs/step9_queue.tsv"):
            g = self._genome(r["dataset_id"], r["source"])
            mine = [x for x in self._of(g) if x["family"] == r["family"]]
            if r["reason"] == "absent":
                loci = [x for x in mine if x["annotation"] != "member"
                        and x["call"] != "not_family"]  # fmt: skip
                verdict = comparison.absence(mine, r["family"])
            elif r["reason"] == "refseq_surplus":
                loci = comparison.by_member(mine, f"{r['dataset_id']}__refseq__{r['item']}")
                verdict = comparison.surplus_verdict(loci)
            elif r["reason"] == "refseq_only_locus":
                row = next(x for x in self.comparison_rows if x["dataset_id"] == r["dataset_id"]
                           and r["item"] in x["refseq_genes"].split(";"))  # fmt: skip
                loci = [x for x in mine if x["locus"] in row["loci"].split(",")]
                verdict = row["verdict"]
            elif r["reason"] == "repeated_domain":
                loci = self._repeated(r, g, mine)
                verdict = "two_or_more_loci" if len(loci) > 1 else "one_locus"
            else:
                raise ValueError(f"no rule for queue reason {r['reason']}")
            out.append({**r, "verdict": verdict, "loci": ",".join(x["locus"] for x in loci)})
        return out

    def _repeated(self, r: dict, g: Genome, mine: list[dict]) -> list[dict]:
        gene = next(c["gene"] for c in self.candidates[r["family"]]
                    if (c["dataset_id"], c["source"], c["protein"])
                    == (r["dataset_id"], r["source"], r["item"]))  # fmt: skip
        own = {x.name: x for x in g.genes}
        if r["source"] != g.target.source:
            own = self._refseq_genes(r["dataset_id"])
        if gene not in own:
            return []
        s = own[gene]
        return comparison.in_span(mine, s.scaffold, s.strand, s.cds[0][0], s.cds[-1][1])

    def sensitivity(self) -> list[dict]:
        out = []
        for g in self.genomes:
            if not g.target.sample:
                continue
            status = self.statuses(g.target)
            hits = loci9.parse_tblastn((g.entry / "tblastn.tsv").read_text())
            regions = {f: controls.held_out_regions(
                hits, g.target.dataset_id, f, self.query_family, g.lengths,
                self.params["region_gap"], self.params["region_flank"])
                for f in self.families}  # fmt: skip
            for family in self.families:
                members = [x for x in g.genes if status[family].get(x.name) == "member"]
                if not members:
                    continue
                models = [m for m in g.models if self.query_family[m.query] == family]
                found = controls.recovered(models, members, g.target.dataset_id, regions[family])
                out.append(
                    {
                        "dataset_id": g.target.dataset_id,
                        "family": family,
                        "copies": len(members),
                        "recovered": len(found),
                        "missed": ",".join(sorted({x.name for x in members} - found)),
                    }
                )
        return out

    def positions(self) -> tuple[list[dict], list[dict]]:
        rows, cluster_rows = [], []
        for family in self.families:
            copy_of = {(c["dataset_id"], c["source"], c["gene"]): c["protein"]
                       for c in self.candidates[family] if c["status"] == "included"}  # fmt: skip
            tree = self.root / f"results/s06_codon_signal/{family}/ml_nt.treefile"
            sisters = positions.cherries(tree.read_text())
            for g in self.genomes:
                t = g.target
                if not t.sample:
                    continue
                names = {gene: f"{t.dataset_id}__{t.source}__{p}" for (d, s, gene), p
                         in copy_of.items() if (d, s) == (t.dataset_id, t.source)}  # fmt: skip
                found = positions.clusters(g.genes, set(names), self.params["cluster_max_genes"])
                where = {gene: f"{t.dataset_id}_{family}_{i}" for i, c in enumerate(found, 1)
                         for gene in c}  # fmt: skip
                n50 = positions.n50(list(g.lengths.values()))
                for x in sorted(g.genes, key=lambda x: (x.scaffold, x.cds[0][0])):
                    if x.name not in names:
                        continue
                    rows.append({
                        "dataset_id": t.dataset_id, "family": family, "gene": x.name,
                        "copy": names[x.name], "scaffold": x.scaffold, "start": x.cds[0][0],
                        "end": x.cds[-1][1], "strand": x.strand,
                        "end_distance": positions.end_distance(x, g.lengths),
                        "scaffold_n50": n50, "cluster": where.get(x.name, ""),
                    })  # fmt: skip
                for i, c in enumerate(found, 1):
                    pairs = list(zip(c, c[1:], strict=False))
                    sister = [p for p in pairs if frozenset(names[y] for y in p) in sisters]
                    cluster_rows.append({
                        "dataset_id": t.dataset_id, "family": family,
                        "cluster": f"{t.dataset_id}_{family}_{i}", "genes": ",".join(c),
                        "size": len(c), "neighbour_pairs": len(pairs), "sister_pairs": len(sister),
                    })  # fmt: skip
        return rows, cluster_rows

    def write(self, out: Path) -> None:
        self.comparison_rows = self.comparison()
        losses, branch_rows, surviving = self.losses()
        sensitivity = self.sensitivity()
        rates = controls.rates(sensitivity, self.params["min_sensitivity"])
        where, cluster_rows = self.positions()
        for name, rows in (
            ("loci", self.loci_rows()), ("losses", losses), ("branch_verdicts", branch_rows),
            ("surviving", surviving), ("absences", self.absences()),
            ("missed_copies", self.missed()),
            ("merged_models", self.merged_models()), ("comparison", self.comparison_rows),
            ("queue", self.queue()), ("sensitivity", sensitivity), ("sensitivity_rates", rates),
            ("positions", where), ("clusters", cluster_rows),
        ):  # fmt: skip
            _write(out, name, rows)


def main(argv: list[str]) -> int:
    command, *args = argv
    if command == "targets":
        for t in genomes.targets(Path(args[0])):
            print(t.key, t.genome, sep="\t")
    elif command == "genome-tables":
        fasta, min_gap, lengths, gaps = args
        size = genomes.lengths(Path(fasta))
        Path(lengths).write_text("scaffold\tlength\n" + "".join(
            f"{k}\t{v}\n" for k, v in size.items()))  # fmt: skip
        Path(gaps).write_text("scaffold\tstart\tend\n" + "".join(
            f"{k}\t{a}\t{b}\n" for k, v in genomes.gaps(Path(fasta), int(min_gap)).items()
            for a, b in v))  # fmt: skip
    elif command == "subjects":
        root, fasta, table = map(Path, args)
        rows = subjects(root)
        fasta.write_text("".join(f">{r['name']}\n{r['sequence']}\n" for r in rows))
        table.write_text("name\tfamily\tkind\n" + "".join(
            f"{r['name']}\t{r['family']}\t{r['kind']}\n" for r in rows))  # fmt: skip
    elif command == "loci":
        root, entries, out = map(Path, args)
        with (out / "loci.faa").open("w") as handle:
            for g in _load_genomes(root, entries):
                for name, locus in zip(g.names(), g.loci, strict=True):
                    protein = locus.model.protein.replace("*", "X")
                    if protein:
                        handle.write(f">{name}\n{protein}\n")
    elif command == "tables":
        root, entries, work, out = map(Path, args)
        Tables(root, entries, work).write(out)
    else:
        raise SystemExit(f"unknown command {command}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
