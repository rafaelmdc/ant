"""End-to-end tests for scripts/s01_download/download.py against a local HTTP server."""

import csv
import gzip
import hashlib
import http.server
import importlib.util
import io
import os
import shutil
import subprocess
import sys
import tarfile
import threading
from collections import namedtuple
from functools import partial
from pathlib import Path

import pytest

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


download = _load("s01_download_module", ROOT / "scripts/s01_download/download.py")
MANIFEST_FIELDS = _load(
    "s00_build_sample_manifest", ROOT / "scripts/s00_preparation/build_sample_manifest.py"
).MANIFEST_FIELDS

GAGA_ID = "GAGA-0001"
ACCESSION = "GCF_000000001.1"
ANNOTATION = f"{ACCESSION}-RS_2026_01"
STEM = f"{ACCESSION}_Test"
FTP_DIR = f"genomes/all/GCF/000/000/001/{STEM}"
LINEAGE = "hymenoptera_odb10.2024-01-08"


def gz(text: str) -> bytes:
    return gzip.compress(text.encode(), mtime=0)


def gaga_members() -> dict[str, bytes]:
    base = f"{GAGA_ID}_final_annotation_repfilt_addreannot"
    return {
        f"{GAGA_ID}/{base}.pep.fasta.gz": gz(">g1\nMKV\n"),
        f"{GAGA_ID}/{base}.cds.fasta.gz": gz(">g1\nATGAAAGTT\n"),
        f"{GAGA_ID}/{base}_v3fixed.gff3.gz": gz(
            "##gff-version 3\nscf1\tx\tgene\t1\t9\t.\t+\t.\tID=g1\n"
        ),
        f"{GAGA_ID}/{GAGA_ID}_test.softMasked.fasta.gz": gz(">scf1\nacgtACGTA\n"),
    }


def make_bundle(path: Path) -> None:
    with tarfile.open(path, "w:gz") as tar:
        for name, data in gaga_members().items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def refseq_files(annotation: str = ANNOTATION) -> dict[str, bytes]:
    gff = f"##gff-version 3\n#!annotation-source NCBI RefSeq {annotation}\n"
    return {
        f"{STEM}_protein.faa.gz": gz(">XP_1.1 protein\nMKV\n"),
        f"{STEM}_cds_from_genomic.fna.gz": gz(">lcl|NC_1_cds_XP_1.1_1 [protein_id=XP_1.1]\nATG\n"),
        f"{STEM}_genomic.gff.gz": gz(gff + "NC_1\tRefSeq\tgene\t1\t3\t.\t+\t.\tID=g1\n"),
        f"{STEM}_genomic.fna.gz": gz(">NC_1 chr\nacgtACGTA\n"),
    }


def write_md5s(directory: Path) -> None:
    lines = [
        f"{hashlib.md5(p.read_bytes()).hexdigest()}  ./{p.name}\n"
        for p in sorted(directory.iterdir())
        if p.name != "md5checksums.txt"
    ]
    (directory / "md5checksums.txt").write_text("".join(lines))


class Site:
    def __init__(self, tmp_path: Path):
        self.served = tmp_path / "server"
        self.root = tmp_path / "root"
        self.gets: list[str] = []
        self.bundle = self.served / "erda" / f"{GAGA_ID}_Test_ant.tar.gz"
        self.bundle.parent.mkdir(parents=True)
        make_bundle(self.bundle)
        self.ftp = self.served / FTP_DIR
        self.ftp.mkdir(parents=True)
        for name, data in refseq_files().items():
            (self.ftp / name).write_bytes(data)
        write_md5s(self.ftp)

        gets = self.gets

        class Handler(http.server.SimpleHTTPRequestHandler):
            def do_GET(self):
                gets.append(self.path)
                super().do_GET()

            def log_message(self, *args):
                pass

        self.server = http.server.ThreadingHTTPServer(
            ("127.0.0.1", 0), partial(Handler, directory=str(self.served))
        )
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}"

        (self.root / "config").mkdir(parents=True)
        (self.root / "config/params.toml").write_text(
            "[global]\nseed = 1\nthreads = 2\n\n[s01_download]\nparallel = 2\nretries = 1\n"
            "timeout_s = 5\naccepted_id_mismatches = []\n"
        )
        self.write_manifest()
        self.out = self.root / "results/s01_download"
        self.interim = self.root / "data/interim/s01_download"
        self.args = [
            "--root", str(self.root), "--out-dir", str(self.out),
            "--interim-dir", str(self.interim),
        ]  # fmt: skip

    def add_busco(self, md5: str | None = None) -> None:
        """Serve a small BUSCO lineage tarball and list it in the manifest."""
        self.lineage = self.served / "busco" / f"{LINEAGE}.tar.gz"
        self.lineage.parent.mkdir(parents=True)
        with tarfile.open(self.lineage, "w:gz") as tar:
            for name, data in [
                ("hymenoptera_odb10/dataset.cfg", b"name=hymenoptera_odb10\n"),
                ("hymenoptera_odb10/hmms/1at7399.hmm", b"HMMER3/f\n"),
            ]:
                info = tarfile.TarInfo(name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        self.busco_md5 = md5 or hashlib.md5(self.lineage.read_bytes()).hexdigest()
        self.write_manifest()

    def add_pfam(self, md5: str | None = None, corrupt: bool = False) -> None:
        """Serve the two small gzipped Pfam files and list them in the manifest."""
        folder = self.served / "pfam"
        folder.mkdir(parents=True)
        self.pfam = {
            "Pfam-A.hmm.gz": gz("HMMER3/f [3.4]\nNAME  CAP\nACC   PF00188.31\n//\n"),
            "Pfam-A.clans.tsv.gz": gz("PF00188\tCL0659\tCAP\tCAP\tCAP domain\n"),
        }
        if corrupt:
            data = bytearray(self.pfam["Pfam-A.hmm.gz"])
            data[-6] ^= 0xFF  # inside the CRC32 trailer
            self.pfam["Pfam-A.hmm.gz"] = bytes(data)
        for name, data in self.pfam.items():
            (folder / name).write_bytes(data)
        self.pfam_md5 = {n: md5 or hashlib.md5(d).hexdigest() for n, d in self.pfam.items()}
        self.write_manifest()

    def write_manifest(self, annotation: str = ANNOTATION, bundle_size: int | None = None) -> None:
        ftp = f"{self.url}/{FTP_DIR}/{STEM}"
        rows = [
            {
                "dataset_id": GAGA_ID, "species": "Test ant", "subfamily": "Testinae",
                "role": "ant", "source": "GAGA study annotation (ERDA)",
                "annotation": "GAGA final reannotation",
                "bundle_url": f"{self.url}/erda/{self.bundle.name}",
                "bundle_size_bytes": bundle_size or self.bundle.stat().st_size,
            },
            {
                "dataset_id": ACCESSION, "species": "Test wasp", "subfamily": "Testinae",
                "role": "outgroup", "source": "NCBI RefSeq", "assembly_accession": ACCESSION,
                "assembly_name": "Test", "annotation": annotation,
                "protein_url": f"{ftp}_protein.faa.gz",
                "cds_url": f"{ftp}_cds_from_genomic.fna.gz",
                "gff_url": f"{ftp}_genomic.gff.gz", "genome_url": f"{ftp}_genomic.fna.gz",
            },
        ]  # fmt: skip
        if getattr(self, "lineage", None):
            rows.append(
                {
                    "dataset_id": "hymenoptera_odb10",
                    "role": "busco_lineage",
                    "source": "BUSCO (ezlab)",
                    "annotation": "2024-01-08",
                    "bundle_url": f"{self.url}/busco/{self.lineage.name}",
                    "md5": self.busco_md5,
                }  # fmt: skip
            )
        if getattr(self, "pfam", None):
            rows.append(
                {
                    "dataset_id": "Pfam-A",
                    "role": "pfam_library",
                    "source": "Pfam (EBI)",
                    "annotation": "39.0",
                    "bundle_url": ";".join(f"{self.url}/pfam/{n}" for n in self.pfam),
                    "md5": ";".join(f"{n}={m}" for n, m in self.pfam_md5.items()),
                }  # fmt: skip
            )
        path = self.root / "data/inventory/download_manifest.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    def report(self) -> dict[str, dict]:
        with (self.out / "download_report.tsv").open() as handle:
            return {r["dataset_id"]: r for r in csv.DictReader(handle, delimiter="\t")}

    def status(self, dataset_id: str) -> str:
        return self.report()[dataset_id]["status"]


@pytest.fixture
def site(tmp_path):
    s = Site(tmp_path)
    yield s
    s.server.shutdown()
    subprocess.run(["chmod", "-R", "u+w", str(tmp_path)], check=False)


def raw(site, *parts) -> Path:
    return site.root.joinpath("data/raw", *parts)


def test_downloads_verifies_and_locks(site):
    from antpipe.checksums import verify_manifest

    assert download.main(site.args) == 0
    assert {r["status"] for r in site.report().values()} == {"downloaded"}
    gaga = raw(site, "gaga", GAGA_ID)
    assert (gaga / site.bundle.name).is_file()
    assert any(p.name.endswith(".pep.fasta.gz") for p in gaga.rglob("*"))
    assert (raw(site, "refseq", ACCESSION) / "md5checksums.txt").is_file()
    assert not os.access(gaga, os.W_OK)
    assert not os.access(gaga / site.bundle.name, os.W_OK)
    manifest = site.root / "data/checksums/raw.sha256"
    assert verify_manifest(manifest, site.root) == []
    assert len(manifest.read_text().splitlines()) == 1 + 4 + 5  # bundle + members + refseq


def test_missing_annotation_hashes_is_optional(site):
    assert download.main(site.args) == 0
    assert not (raw(site, "refseq", ACCESSION) / "annotation_hashes.txt").exists()


def test_second_run_skips_verified(site):
    assert download.main(site.args) == 0
    before = len(site.gets)
    assert download.main(site.args) == 0
    assert {r["status"] for r in site.report().values()} == {"skipped_verified"}
    assert len(site.gets) == before


def test_html_error_page_fails_dataset(site):
    size = site.bundle.stat().st_size
    site.bundle.write_bytes(b"<html>error</html>")
    site.write_manifest(bundle_size=size)  # the manifest keeps the size ERDA listed
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID).startswith("failed:")
    assert not raw(site, "gaga", GAGA_ID).exists()


def test_md5_mismatch_fails_dataset(site):
    (site.ftp / f"{STEM}_protein.faa.gz").write_bytes(gz(">XP_1.1\nMKVX\n"))
    assert download.main(site.args) == 1
    assert site.status(ACCESSION) == "failed:md5"
    assert not raw(site, "refseq", ACCESSION).exists()


def test_changed_annotation_is_not_accepted(site):
    site.write_manifest(annotation=f"{ACCESSION}-RS_2025_01")
    assert download.main(site.args) == 1
    assert site.status(ACCESSION) == "annotation_changed"
    assert not raw(site, "refseq", ACCESSION).exists()


def test_stale_partial_is_never_promoted(site):
    stale = site.interim / "partial/gaga" / GAGA_ID
    stale.mkdir(parents=True)
    (stale / "junk").write_text("x")
    site.server.shutdown()
    site.server.server_close()
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID).startswith("failed:")
    assert not raw(site, "gaga", GAGA_ID).exists()


def test_unlisted_raw_dataset_is_reverified(site):
    assert download.main(site.args) == 0
    manifest = site.root / "data/checksums/raw.sha256"
    manifest.unlink()
    assert download.main(site.args) == 0
    assert {r["status"] for r in site.report().values()} == {"skipped_verified"}
    assert len(manifest.read_text().splitlines()) == 10


def test_altered_raw_file_fails_and_is_untouched(site):
    assert download.main(site.args) == 0
    target = raw(site, "gaga", GAGA_ID, site.bundle.name)
    target.chmod(0o644)
    target.write_bytes(b"changed")
    target.chmod(0o444)
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID) == "failed:altered"
    assert target.read_bytes() == b"changed"


def test_unexpected_raw_directory_fails(site):
    raw(site, "refseq", "GCF_999999999.1").mkdir(parents=True)
    assert download.main(site.args) == 1
    assert site.status("GCF_999999999.1") == "unexpected_in_raw"
    assert site.status(GAGA_ID) == "downloaded"


def test_one_failure_does_not_block_others(site):
    (site.ftp / f"{STEM}_protein.faa.gz").unlink()
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID) == "downloaded"
    assert site.status(ACCESSION) == "failed:http"


def test_insufficient_disk_stops_before_download(site, monkeypatch):
    usage = namedtuple("usage", "total used free")
    monkeypatch.setattr(download.shutil, "disk_usage", lambda path: usage(1, 1, 0))
    assert download.main(site.args) == 1
    assert site.gets == []
    assert shutil.disk_usage  # restored by monkeypatch after the test


def test_annotation_prefix_is_not_a_match(site):
    site.write_manifest(annotation=ANNOTATION[:-1])  # "…-RS_2026_0" is a prefix of "…-RS_2026_01"
    assert download.main(site.args) == 1
    assert site.status(ACCESSION) == "annotation_changed"


def test_refseq_prefixed_legacy_release_name_matches(site):
    # NCBI writes some legacy releases as "NCBI RefSeq <species> Annotation Release 100" in the
    # GFF while the assembly report says "NCBI <species> Annotation Release 100".
    legacy = "NCBI Test wasp Annotation Release 100"
    gff = site.ftp / f"{STEM}_genomic.gff.gz"
    gff.write_bytes(
        gz("##gff-version 3\n#!annotation-source NCBI RefSeq Test wasp Annotation Release 100\n")
    )
    write_md5s(site.ftp)
    site.write_manifest(annotation=legacy)
    assert download.main(site.args) == 0
    assert site.status(ACCESSION) == "downloaded"


def test_other_release_number_still_changes(site):
    gff = site.ftp / f"{STEM}_genomic.gff.gz"
    gff.write_bytes(
        gz("##gff-version 3\n#!annotation-source NCBI RefSeq Test wasp Annotation Release 101\n")
    )
    write_md5s(site.ftp)
    site.write_manifest(annotation="NCBI Test wasp Annotation Release 100")
    assert download.main(site.args) == 1
    assert site.status(ACCESSION) == "annotation_changed"


def _replace(path: Path, data: bytes) -> None:
    path.parent.chmod(0o755)
    path.chmod(0o644)
    path.write_bytes(data)


def _gaga_lines(site) -> int:
    text = (site.root / "data/checksums/raw.sha256").read_text()
    return sum(f"data/raw/gaga/{GAGA_ID}/" in line for line in text.splitlines())


def test_altered_dataset_stays_failed_on_later_runs(site):
    assert download.main(site.args) == 0
    pep = next(raw(site, "gaga", GAGA_ID).rglob("*.pep.fasta.gz"))
    _replace(pep, gz(">g1\nMKVQ\n"))  # a different but valid gzip
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID) == "failed:altered"
    assert _gaga_lines(site) == 5  # entries kept, not dropped
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID) == "failed:altered"


def test_unlisted_dataset_with_substituted_member_is_rejected(site):
    assert download.main(site.args) == 0
    (site.root / "data/checksums/raw.sha256").unlink()
    pep = next(raw(site, "gaga", GAGA_ID).rglob("*.pep.fasta.gz"))
    _replace(pep, gz(">g1\nMKVQ\n"))
    assert download.main(site.args) == 1
    assert site.status(GAGA_ID).startswith("failed:")


def test_unlisted_refseq_with_missing_file_is_rejected(site):
    assert download.main(site.args) == 0
    (site.root / "data/checksums/raw.sha256").unlink()
    directory = raw(site, "refseq", ACCESSION)
    directory.chmod(0o755)
    (directory / f"{STEM}_protein.faa.gz").unlink()
    assert download.main(site.args) == 1
    assert site.status(ACCESSION).startswith("failed:")


def test_stale_partial_is_cleaned_before_download(site):
    stale = site.interim / "partial/gaga" / GAGA_ID
    stale.mkdir(parents=True)
    (stale / "junk").write_text("x")
    assert download.main(site.args) == 0
    assert site.status(GAGA_ID) == "downloaded"
    assert not any(p.name == "junk" for p in raw(site, "gaga", GAGA_ID).rglob("*"))


def test_skipped_refseq_still_reports_annotation_source(site):
    assert download.main(site.args) == 0
    assert download.main(site.args) == 0
    assert site.report()[ACCESSION]["annotation_source"] == f"NCBI RefSeq {ANNOTATION}"


def test_busco_lineage_downloads_and_locks(site):
    site.add_busco()
    assert download.main(site.args) == 0
    lineage = raw(site, "busco", LINEAGE)
    assert site.status("hymenoptera_odb10") == "downloaded"
    assert (lineage / f"{LINEAGE}.tar.gz").is_file()
    assert (lineage / "hymenoptera_odb10/dataset.cfg").is_file()
    assert not os.access(lineage, os.W_OK)
    assert download.main(site.args) == 0
    assert site.status("hymenoptera_odb10") == "skipped_verified"


def test_busco_wrong_md5_fails(site):
    site.add_busco(md5="0" * 32)
    assert download.main(site.args) == 1
    assert site.status("hymenoptera_odb10") == "failed:md5"
    assert not raw(site, "busco", LINEAGE).exists()


def test_unlisted_busco_dir_with_substituted_file_is_rejected(site):
    site.add_busco()
    assert download.main(site.args) == 0
    (site.root / "data/checksums/raw.sha256").unlink()
    _replace(raw(site, "busco", LINEAGE, "hymenoptera_odb10/dataset.cfg"), b"name=other\n")
    assert download.main(site.args) == 1
    assert site.status("hymenoptera_odb10").startswith("failed:")


def test_unexpected_busco_directory_fails(site):
    raw(site, "busco", "insecta_odb10.2024-01-08").mkdir(parents=True)
    assert download.main(site.args) == 1
    assert site.status("insecta_odb10.2024-01-08") == "unexpected_in_raw"


PFAM = "Pfam-A.39.0"


def test_pfam_downloads_and_locks(site):
    site.add_pfam()
    assert download.main(site.args) == 0
    pfam = raw(site, "pfam", PFAM)
    assert site.status("Pfam-A") == "downloaded"
    assert sorted(p.name for p in pfam.iterdir()) == ["Pfam-A.clans.tsv.gz", "Pfam-A.hmm.gz"]
    assert (pfam / "Pfam-A.hmm.gz").read_bytes() == site.pfam["Pfam-A.hmm.gz"]  # not unpacked
    assert not os.access(pfam, os.W_OK)
    listed = (site.root / "data/checksums/raw.sha256").read_text()
    assert f"data/raw/pfam/{PFAM}/Pfam-A.hmm.gz" in listed
    assert download.main(site.args) == 0
    assert site.status("Pfam-A") == "skipped_verified"


def test_pfam_wrong_md5_fails(site):
    site.add_pfam(md5="0" * 32)
    assert download.main(site.args) == 1
    assert site.status("Pfam-A") == "failed:md5"
    assert not raw(site, "pfam", PFAM).exists()


def test_pfam_corrupt_gzip_fails(site):
    site.add_pfam(corrupt=True)
    assert download.main(site.args) == 1
    assert site.status("Pfam-A") == "failed:verify"


def test_unlisted_pfam_dir_with_substituted_file_is_rejected(site):
    site.add_pfam()
    assert download.main(site.args) == 0
    (site.root / "data/checksums/raw.sha256").unlink()
    _replace(raw(site, "pfam", PFAM, "Pfam-A.clans.tsv.gz"), gz("PF00188\tCL9999\n"))
    assert download.main(site.args) == 1
    assert site.status("Pfam-A") == "failed:md5"


def test_unlisted_pfam_dir_with_extra_file_is_rejected(site):
    site.add_pfam()
    assert download.main(site.args) == 0
    (site.root / "data/checksums/raw.sha256").unlink()
    pfam = raw(site, "pfam", PFAM)
    subprocess.run(["chmod", "u+w", str(pfam)], check=True)
    (pfam / "extra.txt").write_text("x")
    assert download.main(site.args) == 1
    assert site.status("Pfam-A").startswith("failed:")
