#!/usr/bin/env python3
"""Download, verify and lock the datasets in data/inventory/download_manifest.tsv (s01_download).

Each dataset is fetched into data/interim/s01_download/partial/, verified, moved into data/raw/
by a rename and made read-only. A dataset already in data/raw/ is checked against
data/checksums/raw.sha256 and never overwritten. See scripts/s01_download/README.md.
"""

import argparse
import csv
import os
import shutil
import stat
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify  # noqa: E402
from antpipe import params  # noqa: E402
from antpipe.checksums import sha256  # noqa: E402

HEADERS = {"User-Agent": "ant-s01-download/1.0"}
REFSEQ_FIELDS = ("protein_url", "cds_url", "gff_url", "genome_url")
OPTIONAL = {"annotation_hashes.txt"}
OK = {"downloaded", "skipped_verified"}
REPORT_FIELDS = [
    "dataset_id", "role", "source", "raw_path", "status", "files", "bytes", "detail",
    "annotation_source",
]  # fmt: skip


@dataclass(frozen=True)
class Dataset:
    dataset_id: str
    role: str
    source: str  # "gaga" | "refseq"
    key: str  # dataset_id for GAGA, accession for RefSeq
    urls: tuple[str, ...]
    bundle_size: int | None
    annotation: str
    md5: str = ""  # published MD5 of the bundle (BUSCO lineages)


class AnnotationChanged(Exception):
    """The RefSeq annotation differs from the one recorded in the manifest."""


class Altered(Exception):
    """A dataset already in data/raw/ no longer matches raw.sha256."""


def load_manifest(path: Path) -> list[Dataset]:
    datasets, accessions = [], set()
    with Path(path).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["source"].startswith("BUSCO"):
                datasets.append(
                    Dataset(
                        row["dataset_id"],
                        row["role"],
                        "busco",
                        f"{row['dataset_id']}.{row['annotation']}",
                        (row["bundle_url"],),
                        None,
                        row["annotation"],
                        row["md5"],
                    )  # fmt: skip
                )
                continue
            if row["source"].startswith("GAGA"):
                datasets.append(
                    Dataset(
                        row["dataset_id"],
                        row["role"],
                        "gaga",
                        row["dataset_id"],
                        (row["bundle_url"],),
                        int(row["bundle_size_bytes"]),
                        row["annotation"],
                    )  # fmt: skip
                )
                continue
            accession = row["assembly_accession"]
            if accession in accessions:
                raise ValueError(f"RefSeq accession listed twice in the manifest: {accession}")
            accessions.add(accession)
            urls = tuple(row[f] for f in REFSEQ_FIELDS)
            directory = urls[-1].rsplit("/", 1)[0]
            urls += (f"{directory}/md5checksums.txt", f"{directory}/annotation_hashes.txt")
            datasets.append(
                Dataset(
                    row["dataset_id"],
                    row["role"],
                    "refseq",
                    accession,
                    urls,
                    None,
                    row["annotation"],
                )  # fmt: skip
            )
    return datasets


def dataset_dir(raw: Path, d: Dataset) -> Path:
    return Path(raw) / d.source / d.key


def fetch(url: str, dest: Path, retries: int, timeout: int, optional: bool = False) -> bool:
    """Stream url to dest. Return False for a missing optional file; raise after retries."""
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(url, headers=HEADERS)
            with (
                urllib.request.urlopen(request, timeout=timeout) as response,
                dest.open("wb") as out,
            ):
                shutil.copyfileobj(response, out, verify.CHUNK)
            return True
        except urllib.error.HTTPError as error:
            if optional and error.code == 404:
                return False
            last = error
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            last = error
        if attempt < retries:
            time.sleep(2 * attempt)
    raise ConnectionError(f"{url}: {last}")


def lock(path: Path) -> None:
    """Make a dataset directory and everything in it read-only (files 0444, folders 0555)."""
    for child in sorted(path.rglob("*"), reverse=True):
        child.chmod(0o555 if child.is_dir() else 0o444)
    path.chmod(0o555)


def unlock(path: Path) -> None:
    path.chmod(path.stat().st_mode | stat.S_IWUSR)
    for child in path.rglob("*"):
        child.chmod(child.stat().st_mode | stat.S_IWUSR)


def hash_tree(path: Path, root: Path) -> dict[str, str]:
    return {str(p.relative_to(root)): sha256(p) for p in sorted(path.rglob("*")) if p.is_file()}


def verify_refseq(path: Path, d: Dataset) -> str:
    """Check every file against NCBI's MD5s and the annotation release; return the GFF line."""
    required = [u.rsplit("/", 1)[1] for u in d.urls if u.rsplit("/", 1)[1] not in OPTIONAL]
    missing = [name for name in required if not (path / name).is_file()]
    if missing:
        raise verify.VerifyError(f"missing files: {', '.join(missing)}")
    expected = verify.parse_md5_list((path / "md5checksums.txt").read_text())
    for file in sorted(path.iterdir()):
        if file.name == "md5checksums.txt":
            continue
        if file.name not in expected:
            raise verify.VerifyError(f"md5: {file.name} is not in md5checksums.txt")
        if verify.md5(file) != expected[file.name]:
            raise verify.VerifyError(f"md5: {file.name} does not match NCBI's checksum")
    gff = path / d.urls[REFSEQ_FIELDS.index("gff_url")].rsplit("/", 1)[1]
    found = verify.annotation_source(gff)
    # NCBI writes the same release three ways: as in the assembly report, prefixed with
    # "NCBI RefSeq ", or with "NCBI " replaced by "NCBI RefSeq " (legacy release names).
    accepted = {
        d.annotation,
        f"NCBI RefSeq {d.annotation}",
        f"NCBI RefSeq {d.annotation.removeprefix('NCBI ')}",
    }
    if found not in accepted:
        raise AnnotationChanged(f"GFF says {found!r}; the manifest says {d.annotation!r}")
    return found


def verify_gaga(path: Path, d: Dataset, unpack: bool) -> None:
    """Check the bundle; then unpack it (new download) or compare the unpacked files with it."""
    bundle = path / d.urls[0].rsplit("/", 1)[1]
    verify.check_bundle(bundle, d.bundle_size)
    if not unpack:
        verify.check_unpacked(bundle, path, ignore={bundle.name})
        return
    for member in verify.unpack_bundle(bundle, path):
        if member.name.endswith(".gz"):
            verify.check_gzip(member)


def verify_busco(path: Path, d: Dataset, unpack: bool) -> None:
    """Check a BUSCO lineage tarball against its published MD5, then like a GAGA bundle."""
    bundle = path / d.urls[0].rsplit("/", 1)[1]
    if verify.md5(bundle) != d.md5:
        raise verify.VerifyError(f"md5: {bundle.name} does not match the published checksum")
    verify.check_bundle(bundle, None)
    if unpack:
        verify.unpack_bundle(bundle, path)
    else:
        verify.check_unpacked(bundle, path, ignore={bundle.name})


def verify_dataset(path: Path, d: Dataset, unpack: bool) -> str:
    """Verify one dataset directory by its source; return the GFF annotation line (RefSeq)."""
    if d.source == "refseq":
        return verify_refseq(path, d)
    if d.source == "busco":
        verify_busco(path, d, unpack)
    else:
        verify_gaga(path, d, unpack)
    return ""


def _reason(error: Exception) -> str:
    if isinstance(error, ConnectionError):
        return "failed:http"
    if isinstance(error, verify.VerifyError):
        return "failed:md5" if str(error).startswith("md5") else "failed:verify"
    return "failed:error"


def process(d: Dataset, ctx: dict) -> tuple[dict, dict[str, str]]:
    """Skip, re-verify or download one dataset. Return its report row and file hashes."""
    root, target = ctx["root"], dataset_dir(ctx["raw"], d)
    row = {
        "dataset_id": d.dataset_id, "role": d.role, "source": d.source,
        "raw_path": str(target.relative_to(root)), "detail": "", "annotation_source": "",
    }  # fmt: skip
    try:
        if target.exists():
            prefix = row["raw_path"] + "/"
            listed = {k: v for k, v in ctx["listed"].items() if k.startswith(prefix)}
            hashes = hash_tree(target, root)
            if listed:
                if hashes != listed:
                    changed = sorted(set(hashes.items()) ^ set(listed.items()))
                    raise Altered(f"differs from raw.sha256: {changed[0][0]}")
                row["detail"] = "matches raw.sha256"
                if d.source == "refseq":
                    gff = target / d.urls[REFSEQ_FIELDS.index("gff_url")].rsplit("/", 1)[1]
                    row["annotation_source"] = verify.annotation_source(gff)
            else:
                row["annotation_source"] = verify_dataset(target, d, unpack=False)
                row["detail"] = "not in raw.sha256; re-verified from source information"
            lock(target)
            row["status"] = "skipped_verified"
        else:
            partial = ctx["partial"] / d.source / d.key
            if partial.exists():
                unlock(partial)
                shutil.rmtree(partial)
            partial.mkdir(parents=True)
            for url in d.urls:
                name = url.rsplit("/", 1)[1]
                fetch(url, partial / name, ctx["retries"], ctx["timeout"], name in OPTIONAL)
            row["annotation_source"] = verify_dataset(partial, d, unpack=True)
            target.parent.mkdir(parents=True, exist_ok=True)
            os.rename(partial, target)
            lock(target)
            hashes = hash_tree(target, root)
            row["status"] = "downloaded"
    except AnnotationChanged as error:
        row.update(status="annotation_changed", detail=str(error))
        return row, {}
    except Altered as error:
        row.update(status="failed:altered", detail=str(error))
        return row, {}
    except Exception as error:  # one dataset's failure must not stop the others
        row.update(status=_reason(error), detail=f"{type(error).__name__}: {error}")
        return row, {}
    row.update(files=len(hashes), bytes=sum((root / p).stat().st_size for p in hashes))
    return row, hashes


def required_bytes(datasets: list[Dataset], raw: Path, url_sizes: dict[str, int]) -> int:
    """Disk needed for datasets not yet in raw: GAGA bundles twice (unpacking), RefSeq files."""
    need = 0
    for d in datasets:
        if not dataset_dir(raw, d).exists():
            if d.source == "gaga":
                need += 2 * d.bundle_size
            elif d.source == "busco":
                need += 2 * url_sizes.get(d.urls[0], 0)
            else:
                need += sum(url_sizes.get(u, 0) for u in d.urls)
    return need


def read_listed(manifest: Path) -> dict[str, str]:
    if not manifest.is_file():
        return {}
    entries = {}
    for line in manifest.read_text().splitlines():
        if line.strip():
            digest, rel = line.split("  ", 1)
            entries[rel] = digest
    return entries


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--interim-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    config = root / "config/params.toml"
    raw, checksums = root / "data/raw", root / "data/checksums/raw.sha256"
    datasets = load_manifest(root / "data/inventory/download_manifest.tsv")

    url_sizes = {}
    checks = root / "data/inventory/url_checks.tsv"
    if checks.is_file():
        with checks.open(newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if r["content_length"]:
                    url_sizes[r["url"]] = int(r["content_length"])
    raw.mkdir(parents=True, exist_ok=True)
    need, free = required_bytes(datasets, raw, url_sizes), shutil.disk_usage(raw).free
    if need > free:
        print(
            f"stopping: need about {need / 1e9:.1f} GB, {free / 1e9:.1f} GB free", file=sys.stderr
        )
        return 1

    ctx = {
        "root": root, "raw": raw, "partial": args.interim_dir.resolve() / "partial",
        "listed": read_listed(checksums),
        "retries": params.get("s01_download.retries", config),
        "timeout": params.get("s01_download.timeout_s", config),
    }  # fmt: skip
    with ThreadPoolExecutor(params.get("s01_download.parallel", config)) as pool:
        results = list(pool.map(lambda d: process(d, ctx), datasets))

    rows = [row for row, _ in results]
    keys = {(d.source, d.key) for d in datasets}
    for source in ("gaga", "refseq", "busco"):
        for child in sorted((raw / source).glob("*")) if (raw / source).is_dir() else []:
            if (source, child.name) not in keys:
                rows.append(
                    {
                        "dataset_id": child.name,
                        "source": source,
                        "raw_path": str(child.relative_to(root)),
                        "status": "unexpected_in_raw",
                        "detail": "not in the download manifest",
                    }  # fmt: skip
                )

    # Start from the previous manifest, so a dataset that fails this run keeps its old entries
    # (an altered dataset must stay failed, not be re-verified next run); replace the entries of
    # every dataset that passed. Written atomically.
    hashes = dict(ctx["listed"])
    for row, h in results:
        if row["status"] in OK:
            prefix = row["raw_path"] + "/"
            hashes = {k: v for k, v in hashes.items() if not k.startswith(prefix)}
            hashes.update(h)
    checksums.parent.mkdir(parents=True, exist_ok=True)
    temporary = checksums.with_suffix(".sha256.tmp")
    temporary.write_text("".join(f"{hashes[rel]}  {rel}\n" for rel in sorted(hashes)))
    os.replace(temporary, checksums)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "download_report.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, REPORT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    bad = [r for r in rows if r["status"] not in OK]
    counts = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    print("s01_download:", ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    for r in bad:
        print(f"  {r['dataset_id']}: {r['status']} {r['detail']}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
