#!/usr/bin/env python3
"""
Automatically extract conserved microsynteny (+/- window_kb around a target gene)
across reference Solanum genomes using GFF3 annotations + CDS FASTA files.

Supports both NCBI GFF3/CDS (gene features + [gene=...] headers) and SpudDB GFF3/CDS
(mRNA features + transcript IDs, collapsing isoforms by locus root).
Outputs a TSV compatible with plot_phylodrop_graphics.R:
  species  gene_id  start_kb  end_kb  forward  is_target
"""

import argparse
import csv
import gzip
import hashlib
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def locus_root(seq_id: str) -> str:
    s = re.sub(r"^(gene-|rna-|transcript:)", "", seq_id.strip())
    return re.sub(r"(\.t\d+|\.\d+|_T\d+|_mRNA\d*|-mRNA-\d+)$", "", s)


def resolve_input(path_or_url: str, cache_dir: Path, label: str) -> Path:
    if not path_or_url.startswith(("http://", "https://")):
        p = Path(path_or_url)
        if not p.exists():
            raise FileNotFoundError(f"Missing local file: {p}")
        return p

    cache_dir.mkdir(parents=True, exist_ok=True)
    h = hashlib.md5(path_or_url.encode()).hexdigest()[:10]
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", label)
    ext = ".gz" if path_or_url.endswith(".gz") else ""
    dest = cache_dir / f"{safe}_{h}{ext}"
    if dest.exists() and dest.stat().st_size > 1000:
        return dest

    tmp = cache_dir / f".tmp_{safe}_{h}{ext}"
    subprocess.run(
        ["curl", "-fSL", "--retry", "3", "--retry-delay", "2", "--max-time", "300", path_or_url, "-o", str(tmp)],
        check=True,
    )
    tmp.replace(dest)
    return dest


def open_text_maybe_gz(path: Path):
    with open(path, "rb") as fb:
        magic = fb.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def decompress_fasta_if_gz(path: Path, work_dir: Path, tag: str) -> Path:
    with open(path, "rb") as fb:
        magic = fb.read(2)
    if magic != b"\x1f\x8b":
        return path
    out_fa = work_dir / f"{tag}.fa"
    with gzip.open(path, "rb") as f_in, open(out_fa, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)
    return out_fa


def parse_gff3_loci(gff3_path: Path):
    """Parse gene intervals (preferring 'gene' features, falling back to collapsed 'mRNA' features)."""
    gene_rows = []
    mrna_rows = []
    with open_text_maybe_gz(gff3_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2]
            if ftype not in ("gene", "mRNA"):
                continue
            seqid = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs = {}
            for kv in parts[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = v
            raw_id = attrs.get("ID", "")
            name = attrs.get("Name", "")
            gene_attr = attrs.get("gene", "")
            dbxref = attrs.get("Dbxref", "")
            # Clean display gene ID
            disp_id = gene_attr or name or re.sub(r"^gene-", "", raw_id)
            disp_id = locus_root(disp_id) if ftype == "mRNA" else re.sub(r"^gene-", "", disp_id)
            keys = set()
            for val in (raw_id, name, gene_attr):
                if val:
                    keys.add(val)
                    keys.add(re.sub(r"^gene-", "", val))
                    keys.add(locus_root(val))
            for m in re.findall(r"GeneID:\d+", dbxref):
                keys.add(m)
            entry = {
                "seqid": seqid,
                "start": start,
                "end": end,
                "strand": strand,
                "disp_id": disp_id,
                "keys": keys,
            }
            if ftype == "gene":
                gene_rows.append(entry)
            else:
                mrna_rows.append(entry)

    if gene_rows:
        return gene_rows

    # Collapse mRNA isoforms by (seqid, locus_root)
    collapsed = {}
    for r in mrna_rows:
        k = (r["seqid"], r["disp_id"])
        if k not in collapsed:
            collapsed[k] = dict(r)
        else:
            collapsed[k]["start"] = min(collapsed[k]["start"], r["start"])
            collapsed[k]["end"] = max(collapsed[k]["end"], r["end"])
            collapsed[k]["keys"].update(r["keys"])
    return list(collapsed.values())


def find_target_keys_via_blast(query_cds: Path, cds_fa: Path, work_dir: Path, tag: str):
    """Blast query_cds against species CDS FASTA, chain non-overlapping query HSPs per subject
    (preventing large internal indels from losing to tandem paralogs), and return candidate keys."""
    plain_fa = decompress_fasta_if_gz(cds_fa, work_dir, f"{tag}_cds")
    db_prefix = work_dir / f"{tag}_db"
    blast_tsv = work_dir / f"{tag}_blast.tsv"

    subprocess.run(["makeblastdb", "-in", str(plain_fa), "-dbtype", "nucl", "-out", str(db_prefix)],
                   check=True, capture_output=True)
    for task in ("dc-megablast", "blastn"):
        subprocess.run([
            "blastn", "-task", task,
            "-query", str(query_cds), "-db", str(db_prefix),
            "-evalue", "1e-10", "-max_target_seqs", "25",
            "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore",
            "-out", str(blast_tsv),
        ], check=True, capture_output=True)
        if blast_tsv.exists() and blast_tsv.stat().st_size > 0:
            break

    if not blast_tsv.exists() or blast_tsv.stat().st_size == 0:
        return []

    hsps_by_subj = defaultdict(list)
    for line in blast_tsv.read_text().splitlines():
        if not line.strip():
            continue
        p = line.split("\t")
        sseqid = p[1]
        pident = float(p[2])
        qs, qe = min(int(p[4]), int(p[5])), max(int(p[4]), int(p[5]))
        ss_raw, se_raw = int(p[6]), int(p[7])
        strand = "+" if ss_raw <= se_raw else "-"
        ss, se = min(ss_raw, se_raw), max(ss_raw, se_raw)
        bs = float(p[8])
        hsps_by_subj[(sseqid, strand)].append((bs, pident, qs, qe, ss, se))

    scored_subjects = []
    for (sseqid, _), hsps in hsps_by_subj.items():
        hsps.sort(key=lambda x: x[0], reverse=True)
        q_covered = set()
        s_covered = set()
        chained_bs = 0.0
        weighted_pid = 0.0
        weighted_len = 0
        for bs, pid, qs, qe, ss, se in hsps:
            q_span = set(range(qs, qe + 1))
            s_span = set(range(ss, se + 1))
            # Skip HSPs that re-use the exact same subject region
            s_new = len(s_span - s_covered) / max(1, len(s_span))
            if s_new < 0.25:
                continue
            q_new = len(q_span - q_covered) / max(1, len(q_span))
            if q_new <= 0.05:
                continue
            chained_bs += bs * q_new
            q_covered.update(q_span)
            s_covered.update(s_span)
            nbp = int(round(len(q_span) * q_new))
            weighted_pid += pid * nbp
            weighted_len += nbp
        mean_pid = weighted_pid / max(1, weighted_len)
        scored_subjects.append((chained_bs, mean_pid, sseqid))

    scored_subjects.sort(reverse=True)
    top_sseqid = scored_subjects[0][2]

    # Inspect full FASTA header of top hit for [gene=...] / [db_xref=...]
    keys = [top_sseqid, locus_root(top_sseqid)]
    with open(plain_fa, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">") and top_sseqid in line.split()[0]:
                for pat in (r"\[gene=([^\]]+)\]", r"\[locus_tag=([^\]]+)\]", r"GeneID:\d+"):
                    for m in re.findall(pat, line):
                        keys.append(m)
                break
    return keys


def extract_window_for_species(species: str, gff3_path: Path, cds_path: Path, query_cds: Path, window_kb: float, work_dir: Path):
    tag = re.sub(r"[^A-Za-z0-9]+", "_", species).strip("_")
    keys = find_target_keys_via_blast(query_cds, cds_path, work_dir, tag)
    if not keys:
        print(f"[WARN] {species}: no BLAST hit found for query CDS.", file=sys.stderr)
        return []

    loci = parse_gff3_loci(gff3_path)
    target = None
    for k in keys:
        for loc in loci:
            if k in loc["keys"]:
                target = loc
                break
        if target is not None:
            break

    if target is None:
        print(f"[WARN] {species}: BLAST hit {keys[:2]} not matched in GFF3.", file=sys.stderr)
        return []

    win_bp = int(window_kb * 1000)
    center = (target["start"] + target["end"]) / 2.0
    win_lo = center - win_bp
    win_hi = center + win_bp
    flip = (target["strand"] == "-")

    neighbors = [
        loc for loc in loci
        if loc["seqid"] == target["seqid"] and loc["end"] >= win_lo and loc["start"] <= win_hi
    ]
    neighbors.sort(key=lambda x: x["start"], reverse=flip)

    rows = []
    for loc in neighbors:
        s_clamped = max(win_lo, float(loc["start"]))
        e_clamped = min(win_hi, float(loc["end"]))
        if not flip:
            s_kb = (s_clamped - win_lo) / 1000.0
            e_kb = (e_clamped - win_lo) / 1000.0
            fwd = (loc["strand"] == "+")
        else:
            s_kb = (win_hi - e_clamped) / 1000.0
            e_kb = (win_hi - s_clamped) / 1000.0
            fwd = (loc["strand"] == "-")

        is_tgt = (loc is target)
        rows.append({
            "species": species,
            "gene_id": loc["disp_id"],
            "start_kb": f"{max(0.0, s_kb):.2f}",
            "end_kb": f"{min(2 * window_kb, e_kb):.2f}",
            "forward": "True" if fwd else "False",
            "is_target": "True" if is_tgt else "False",
        })
    print(f"[OK] {species}: target={target['disp_id']} ({target['seqid']}:{target['start']}-{target['end']} {target['strand']}), {len(rows)} genes in +/-{window_kb:.0f} kb.")
    return rows


def main():
    ap = argparse.ArgumentParser(description="Extract microsynteny TSV from reference GFF3 + CDS annotations.")
    ap.add_argument("--manifest", required=True, help="TSV with columns: species, gff3_path, cds_path")
    ap.add_argument("--query-cds", required=True, help="Query reference CDS FASTA")
    ap.add_argument("--window-kb", type=float, default=70.0, help="Half-window size in kb (+/- window_kb)")
    ap.add_argument("--cache-dir", default="synteny_cache", help="Cache directory for downloaded GFF3/CDS URLs")
    ap.add_argument("--out-tsv", required=True, help="Output synteny TSV")
    args = ap.parse_args()

    work_dir = Path("_synteny_work")
    work_dir.mkdir(exist_ok=True)
    cache_dir = Path(args.cache_dir)
    all_rows = []

    try:
        with open(args.manifest, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                sp = row["species"].strip()
                if not sp or sp.startswith("#"):
                    continue
                gff3_p = resolve_input(row["gff3_path"].strip(), cache_dir, f"{sp}_gff3")
                cds_p = resolve_input(row["cds_path"].strip(), cache_dir, f"{sp}_cds")
                sp_rows = extract_window_for_species(sp, gff3_p, cds_p, Path(args.query_cds), args.window_kb, work_dir)
                all_rows.extend(sp_rows)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    with open(args.out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["species", "gene_id", "start_kb", "end_kb", "forward", "is_target"], delimiter="\t")
        w.writeheader()
        w.writerows(all_rows)
    print(f"[OK] Wrote {len(all_rows)} synteny features to {args.out_tsv}")


if __name__ == "__main__":
    main()
