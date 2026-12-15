#!/usr/bin/env python3
"""
Download the official NCBI reference/representative genome assembly for each
unique species listed in a genome metadata TSV/CSV table.

Examples:
  # Preview planned reference genome downloads:
  python3 bin/download_species_references.py --dry-run

  # Download genomic FASTA + GFF3 annotations for all species:
  python3 bin/download_species_references.py --include-gff3 --outdir downloads/species_references
"""

import argparse
import csv
import json
import re
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path


# Verified NCBI reference/representative genome accessions per species (NCBI Datasets v2)
SPECIES_REFERENCE_MAP = {
    "Solanum acaule": "GCA_046563305.1",
    "Solanum boliviense": "GCA_029582625.1",
    "Solanum bulbocastanum": "GCA_037074985.1",
    "Solanum candolleanum": "GCA_052675075.1",
    "Solanum chacoense": "GCA_052575675.1",
    "Solanum chaucha": "GCA_009849625.1",
    "Solanum commersonii": "GCA_052674965.1",
    "Solanum demissum": "GCA_056278845.1",
    "Solanum etuberosum": "GCA_029582245.1",
    "Solanum microdontum": "GCA_054051385.1",
    "Solanum pinnatisectum": "GCA_035578085.1",
    "Solanum stenotomum": "GCF_019186545.1",
    "Solanum stoloniferum": "GCA_045791845.1",
    "Solanum tuberosum": "GCF_000226075.1",
    "Solanum tuberosum subsp. andigenum": "GCA_009849705.1",
    "Solanum verrucosum": "GCF_900185275.1",
    "Solanum x curtilobum": "GCA_009849645.1",
}


def clean_species_name(raw_species: str) -> str:
    s = raw_species.strip()
    s = re.sub(r"\s*\((Landrace|Wild)\)\s*$", "", s)
    s = re.sub(r"\s+Group\s+Phureja\s*$", "", s)
    return s.strip()


def resolve_reference_via_api(species: str) -> str:
    """Query NCBI Datasets v2 API for a reference/representative genome accession."""
    q = urllib.parse.quote(species)
    for ref_only in ("true", "false"):
        url = (
            f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{q}/dataset_report"
            f"?page_size=5&filters.reference_only={ref_only}"
        )
        try:
            with urllib.request.urlopen(url, timeout=15) as resp:
                reps = json.loads(resp.read().decode()).get("reports", [])
            if reps:
                return reps[0].get("accession", "")
        except Exception:
            pass
        time.sleep(0.4)
    return ""


def slugify_species(species: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", species).strip("_")


def download_reference(species: str, acc: str, outdir: Path, include_gff3: bool, skip_existing: bool) -> tuple:
    slug = slugify_species(species)
    fna_out = outdir / f"{slug}_{acc}_genomic.fna"
    gff_out = outdir / f"{slug}_{acc}_genomic.gff"

    if skip_existing and fna_out.exists() and fna_out.stat().st_size > 0 and (not include_gff3 or (gff_out.exists() and gff_out.stat().st_size > 0)):
        files = f"{fna_out};{gff_out}" if include_gff3 and gff_out.exists() else str(fna_out)
        return ("SKIPPED_EXISTS", files)

    ann_types = "GENOME_FASTA,GENOME_GFF" if include_gff3 else "GENOME_FASTA"
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{urllib.parse.quote(acc)}/download?include_annotation_type={ann_types}"
    tmp_zip = outdir / f"_tmp_{slug}_{acc}.zip"

    try:
        subprocess.run(
            ["curl", "-fSL", "--retry", "3", "--retry-delay", "3", url, "-o", str(tmp_zip)],
            check=True
        )
        extracted = []
        with zipfile.ZipFile(tmp_zip) as zf:
            fna_members = [m for m in zf.namelist() if m.endswith("_genomic.fna") or m.endswith(".fna")]
            if fna_members:
                with zf.open(fna_members[0]) as src, open(fna_out, "wb") as dst:
                    shutil.copyfileobj(src, dst)
                extracted.append(str(fna_out))
            if include_gff3:
                gff_members = [m for m in zf.namelist() if m.endswith(".gff") or m.endswith(".gff3")]
                if gff_members:
                    with zf.open(gff_members[0]) as src, open(gff_out, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                    extracted.append(str(gff_out))
        return ("DOWNLOADED", ";".join(extracted)) if extracted else ("FAILED_EMPTY_ZIP", "")
    finally:
        if tmp_zip.exists():
            tmp_zip.unlink()


def main():
    ap = argparse.ArgumentParser(description="Download reference genome assemblies for each species in a cohort table.")
    ap.add_argument("--input", type=Path, default=Path("results/GAME9_50_genomes_global.tsv"),
                    help="Input TSV/CSV table containing a 'species' column")
    ap.add_argument("--outdir", type=Path, default=Path("downloads/species_references"),
                    help="Output directory for species reference genomes")
    ap.add_argument("--include-gff3", action="store_true", help="Also download GFF3 annotation if available")
    ap.add_argument("--limit", type=int, default=0, help="Optional max number of species to download (0 = all)")
    ap.add_argument("--skip-existing", action="store_true", default=True, help="Skip already-downloaded non-empty files")
    ap.add_argument("--dry-run", action="store_true", help="List species and reference accessions without downloading")
    args = ap.parse_args()

    delim = "\t" if args.input.suffix.lower() == ".tsv" else ","
    with open(args.input, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))

    species_list = sorted({clean_species_name(r["species"]) for r in rows if r.get("species")})
    if args.limit > 0:
        species_list = species_list[:args.limit]

    args.outdir.mkdir(parents=True, exist_ok=True)
    manifest = []

    for idx, sp in enumerate(species_list, 1):
        if sp in {"Solanum sect. Petota", "Outgroup"}:
            print(f"[{idx:02d}/{len(species_list)}] {sp}: SKIPPED_NON_SPECIES_PLACEHOLDER")
            manifest.append({"species": sp, "reference_accession": "", "status": "SKIPPED_PLACEHOLDER", "files": ""})
            continue

        acc = SPECIES_REFERENCE_MAP.get(sp) or resolve_reference_via_api(sp)
        if not acc:
            print(f"[{idx:02d}/{len(species_list)}] {sp}: NO_REFERENCE_FOUND")
            manifest.append({"species": sp, "reference_accession": "", "status": "NO_REFERENCE_FOUND", "files": ""})
            continue

        if args.dry_run:
            print(f"[{idx:02d}/{len(species_list)}] {sp} -> {acc} (DRY_RUN)")
            manifest.append({"species": sp, "reference_accession": acc, "status": "DRY_RUN", "files": ""})
            continue

        try:
            status, files = download_reference(sp, acc, args.outdir, args.include_gff3, args.skip_existing)
        except Exception as exc:
            status, files = (f"ERROR:{exc}", "")
        print(f"[{idx:02d}/{len(species_list)}] {sp} ({acc}): {status} {files}")
        manifest.append({"species": sp, "reference_accession": acc, "status": status, "files": files})

    manifest_path = args.outdir / "reference_genomes_manifest.tsv"
    with open(manifest_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["species", "reference_accession", "status", "files"], delimiter="\t")
        w.writeheader()
        w.writerows(manifest)
    print(f"Manifest written to {manifest_path}")


if __name__ == "__main__":
    main()
