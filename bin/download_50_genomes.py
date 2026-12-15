#!/usr/bin/env python3
"""
Download the 50-genome cohort automatically (FASTA assemblies/CDS and/or
paired-end forward/reverse FASTQ files from NCBI SRA / AWS S3 / SpudDB /
Figshare / Zenodo / NGDC).

Examples:
  # 1. Dry-run on the 50-genome global table (46 assemblies + 4 WGS):
  python3 bin/download_50_genomes.py --dry-run

  # 2. Download all 50 genomes as paired-end forward/reverse FASTQs (100 files):
  python3 bin/download_50_genomes.py \
      --input results/GAME9_50_paired_end_wgs.tsv \
      --mode paired-fastq \
      --outdir downloads/50_genomes_fastq \
      --threads 4

  # 3. Download the original 50 genomes (assemblies + WGS):
  python3 bin/download_50_genomes.py \
      --input results/GAME9_50_genomes_global.tsv \
      --mode auto \
      --outdir downloads/50_genomes_all
"""

import argparse
import csv
import glob
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path


# Verified GCA -> paired-end Illumina SRA run mapping (from NCBI BioSample -> SRA)
GCA_TO_PAIRED_SRA = {
    "GCA_037074985.1": "SRR26410373",
    "GCA_056278845.1": "SRR36908228",
    "GCA_029582245.1": "SRR17078416",
    "GCA_029582625.1": "SRR17078439",
    "GCA_009849625.1": "SRR10248511",
    "GCA_009849645.1": "SRR10248510",
    "GCA_015076265.1": "SRR12191833",
    "GCA_009887355.1": "SRR10398133",
    "GCA_031230405.1": "SRR18554188",
    "GCA_018258275.1": "SRR12407220",
    "GCA_022338065.1": "SRR14482391",
    "GCA_022337905.1": "SRR14482385",
    "GCA_009849725.1": "SRR10248514",
    "GCA_009827175.1": "SRR10398132",
    "GCA_009827155.1": "SRR10398131",
    "GCA_010127505.1": "SRR10479864",
    "GCA_049996095.1": "SRR31313151",
    "GCA_014182995.2": "SRR12496651",
    "GCA_014182985.2": "SRR12496652",
    "GCA_030418585.1": "SRR23459721",
    "GCA_030418685.1": "SRR23459712",
    "GCA_030418805.1": "SRR23459718",
}

REFSEQ_TRANSCRIPT_TO_GENOME = {
    "XM_006347894.2": "GCF_000226075.1",  # DM1-3 516 R44 (SolTub_3.0)
}


def load_repo_urls(data_dir: Path) -> dict:
    """Collect direct download URLs from data/*.csv."""
    urls = {}
    for csv_path in sorted(data_dir.glob("*.csv")):
        with open(csv_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                sid = row.get("sample_id", "")
                for col in ("fasta_url", "sra_url", "url", "cds_url", "download_url"):
                    val = row.get(col, "")
                    if val and val.startswith("http"):
                        urls[sid] = val
                        break
    return urls


def detect_table_rows(table_path: Path) -> list:
    delim = "\t" if table_path.suffix.lower() == ".tsv" else ","
    with open(table_path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def resolve_sra_accession(row: dict) -> str:
    """Return a paired-end SRA/ENA run accession if available for the row."""
    if row.get("sra_run_acc"):
        return row["sra_run_acc"].strip()
    acc = row.get("assembly_accession", "").strip()
    if row.get("data_type") == "Genomic_WGS" or acc.startswith(("SRR", "ERR", "DRR")):
        return acc
    return GCA_TO_PAIRED_SRA.get(acc, "")


def resolve_assembly_target(row: dict, repo_urls: dict) -> tuple:
    """Return (kind, value) for an assembly/CDS entry."""
    acc = row.get("assembly_accession", "").strip()
    sid = row["sample_id"].strip()
    if acc in REFSEQ_TRANSCRIPT_TO_GENOME:
        return ("ncbi_datasets", REFSEQ_TRANSCRIPT_TO_GENOME[acc])
    if acc.startswith(("GCA_", "GCF_")):
        return ("ncbi_datasets", acc)
    base_sid = sid.replace("_H1", "").replace("_H2", "")
    url = repo_urls.get(sid) or repo_urls.get(base_sid)
    if url:
        return ("direct_url", url)
    return ("none", "")


def compress_file(src: Path, dst_gz: Path, threads: int):
    pigz = shutil.which("pigz")
    if pigz:
        subprocess.run([pigz, "-f", "-p", str(threads), str(src)], check=True)
        generated = Path(str(src) + ".gz")
        if generated != dst_gz:
            generated.replace(dst_gz)
    else:
        with open(src, "rb") as f_in, gzip.open(dst_gz, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
        src.unlink()


def download_paired_fastq(sample_id: str, sra_acc: str, sra_url: str, outdir: Path, threads: int, skip_existing: bool) -> tuple:
    """Download paired-end _1.fastq.gz and _2.fastq.gz for an SRA accession."""
    fq_dir = outdir / "fastq_paired"
    fq_dir.mkdir(parents=True, exist_ok=True)
    r1_gz = fq_dir / f"{sample_id}_1.fastq.gz"
    r2_gz = fq_dir / f"{sample_id}_2.fastq.gz"

    if skip_existing and r1_gz.exists() and r2_gz.exists() and r1_gz.stat().st_size > 0 and r2_gz.stat().st_size > 0:
        return ("SKIPPED_EXISTS", f"{r1_gz};{r2_gz}")

    fasterq = shutil.which("fasterq-dump")
    if not fasterq:
        raise RuntimeError("fasterq-dump not found in PATH")

    work_dir = fq_dir / f"_tmp_{sample_id}"
    work_dir.mkdir(parents=True, exist_ok=True)
    sra_input = sra_acc

    try:
        # Prefer AWS S3 public mirror if URL is available (often faster than prefetch)
        sra_local = work_dir / f"{sra_acc}.sra"
        url = sra_url or f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{sra_acc}/{sra_acc}"
        dl = subprocess.run(
            ["curl", "-fSL", "--retry", "3", "--retry-delay", "3", url, "-o", str(sra_local)],
            capture_output=True, text=True
        )
        if dl.returncode == 0 and sra_local.exists() and sra_local.stat().st_size > 10000:
            sra_input = str(sra_local)
        else:
            if sra_local.exists():
                sra_local.unlink()
            prefetch = shutil.which("prefetch")
            if prefetch:
                subprocess.run([prefetch, "--max-size", "100G", "-O", str(work_dir), sra_acc], check=True)
                cand = work_dir / sra_acc / f"{sra_acc}.sra"
                if cand.exists():
                    sra_input = str(cand)

        subprocess.run(
            [fasterq, "--split-files", "-e", str(threads), "-t", str(work_dir), "-O", str(work_dir), sra_input],
            check=True
        )

        raw_r1 = work_dir / f"{sra_acc}_1.fastq"
        raw_r2 = work_dir / f"{sra_acc}_2.fastq"
        if not (raw_r1.exists() and raw_r2.exists()):
            # Fallback if fasterq-dump named files after local .sra stem
            fastqs = sorted(work_dir.glob("*_1.fastq"))
            fastqs2 = sorted(work_dir.glob("*_2.fastq"))
            if fastqs and fastqs2:
                raw_r1, raw_r2 = fastqs[0], fastqs2[0]
            else:
                return ("FAILED_NOT_PAIRED", f"Expected _1/_2 FASTQ for {sra_acc}")

        compress_file(raw_r1, r1_gz, threads)
        compress_file(raw_r2, r2_gz, threads)
        return ("DOWNLOADED_FASTQ_PAIRED", f"{r1_gz};{r2_gz}")
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def download_ncbi_assembly(sample_id: str, acc: str, outdir: Path, skip_existing: bool) -> tuple:
    """Download genome FASTA for a GCA_/GCF_ accession using NCBI Datasets v2 API."""
    asm_dir = outdir / "assemblies"
    asm_dir.mkdir(parents=True, exist_ok=True)
    out_fna = asm_dir / f"{sample_id}_{acc}_genomic.fna"
    if skip_existing and out_fna.exists() and out_fna.stat().st_size > 0:
        return ("SKIPPED_EXISTS", str(out_fna))

    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{urllib.parse.quote(acc)}/download?include_annotation_type=GENOME_FASTA"
    tmp_zip = asm_dir / f"_tmp_{sample_id}_{acc}.zip"
    try:
        subprocess.run(
            ["curl", "-fSL", "--retry", "3", "--retry-delay", "3", url, "-o", str(tmp_zip)],
            check=True
        )
        with zipfile.ZipFile(tmp_zip) as zf:
            fna_members = [m for m in zf.namelist() if m.endswith("_genomic.fna") or m.endswith(".fna")]
            if not fna_members:
                return ("FAILED_NO_FNA_IN_ZIP", acc)
            with zf.open(fna_members[0]) as src, open(out_fna, "wb") as dst:
                shutil.copyfileobj(src, dst)
        return ("DOWNLOADED_NCBI_FASTA", str(out_fna))
    finally:
        if tmp_zip.exists():
            tmp_zip.unlink()


def download_direct_url(sample_id: str, url: str, outdir: Path, skip_existing: bool) -> tuple:
    """Download FASTA/CDS file from SpudDB, Figshare, Zenodo, or NGDC."""
    asm_dir = outdir / "assemblies"
    asm_dir.mkdir(parents=True, exist_ok=True)
    suffix = ".fa.gz" if url.endswith(".gz") or "content" in url or "figshare" in url else ".fa"
    out_file = asm_dir / f"{sample_id}{suffix}"
    if skip_existing and out_file.exists() and out_file.stat().st_size > 0:
        return ("SKIPPED_EXISTS", str(out_file))

    subprocess.run(
        ["curl", "-fSL", "--retry", "3", "--retry-delay", "3", "-A", "Mozilla/5.0", url, "-o", str(out_file)],
        check=True
    )
    return ("DOWNLOADED_DIRECT_URL", str(out_file))


def main():
    ap = argparse.ArgumentParser(description="Download 50-genome cohort (FASTQ paired-end and/or FASTA assemblies).")
    ap.add_argument("--input", type=Path, default=Path("results/GAME9_50_genomes_global.tsv"),
                    help="Input TSV/CSV table (default: results/GAME9_50_genomes_global.tsv)")
    ap.add_argument("--data-dir", type=Path, default=Path("data"),
                    help="Directory containing cohort CSVs with external repository URLs")
    ap.add_argument("--outdir", type=Path, default=Path("downloads/50_genomes"),
                    help="Output directory for downloaded genomes")
    ap.add_argument("--mode", choices=["auto", "paired-fastq", "assemblies"], default="auto",
                    help="auto: WGS->paired FASTQ + assemblies->FASTA; paired-fastq: only _1/_2 FASTQ pairs; assemblies: only FASTA")
    ap.add_argument("--threads", type=int, default=4, help="Threads for fasterq-dump and pigz")
    ap.add_argument("--limit", type=int, default=0, help="Optional max number of samples to process (0 = all)")
    ap.add_argument("--skip-existing", action="store_true", default=True, help="Skip already-downloaded non-empty files")
    ap.add_argument("--dry-run", action="store_true", help="Print planned downloads without downloading files")
    args = ap.parse_args()

    rows = detect_table_rows(args.input)
    if args.limit > 0:
        rows = rows[:args.limit]
    repo_urls = load_repo_urls(args.data_dir)
    args.outdir.mkdir(parents=True, exist_ok=True)

    manifest = []
    for idx, row in enumerate(rows, 1):
        sid = row["sample_id"].strip()
        sra_acc = resolve_sra_accession(row)
        sra_url = row.get("sra_url", "").strip()
        asm_kind, asm_val = resolve_assembly_target(row, repo_urls)

        if args.mode == "paired-fastq":
            action = ("paired_fastq", sra_acc) if sra_acc else ("unavailable_paired_fastq", row.get("original_accession") or row.get("assembly_accession", ""))
        elif args.mode == "assemblies":
            action = (asm_kind, asm_val)
        else:
            if row.get("data_type") == "Genomic_WGS" or (row.get("sra_run_acc") and not row.get("assembly_accession")):
                action = ("paired_fastq", sra_acc)
            elif asm_kind != "none":
                action = (asm_kind, asm_val)
            elif sra_acc:
                action = ("paired_fastq", sra_acc)
            else:
                action = ("none", "")

        if args.dry_run:
            print(f"[{idx:02d}/{len(rows)}] {sid} | {row.get('country','')} | {action[0]} -> {action[1]}")
            manifest.append({"sample_id": sid, "action": action[0], "target": action[1], "status": "DRY_RUN", "files": ""})
            continue

        try:
            if action[0] == "paired_fastq":
                status, files = download_paired_fastq(sid, action[1], sra_url, args.outdir, args.threads, args.skip_existing)
            elif action[0] == "ncbi_datasets":
                status, files = download_ncbi_assembly(sid, action[1], args.outdir, args.skip_existing)
            elif action[0] == "direct_url":
                status, files = download_direct_url(sid, action[1], args.outdir, args.skip_existing)
            else:
                status, files = ("SKIPPED_NO_PAIRED_SRA", action[1])
        except Exception as exc:
            status, files = (f"ERROR:{exc}", "")

        print(f"[{idx:02d}/{len(rows)}] {sid}: {status} {files}")
        manifest.append({"sample_id": sid, "action": action[0], "target": action[1], "status": status, "files": files})

    manifest_path = args.outdir / "download_manifest.tsv"
    with open(manifest_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample_id", "action", "target", "status", "files"], delimiter="\t")
        w.writeheader()
        w.writerows(manifest)
    print(f"Manifest written to {manifest_path}")


if __name__ == "__main__":
    main()
