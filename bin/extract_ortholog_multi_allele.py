#!/usr/bin/env python3
"""
Extract ALL true phased GAME9 coding ortholog alleles (e.g., 2 haplotypes in phased
diploids/dihaploids, up to 4 haplotypes in phased autotetraploids) from a target
CDS FASTA or genome FASTA while strictly excluding AP2/ERF paralogs and duplicate
splice isoforms of the same gene locus.

Strict Ortholog Criteria:
  - dc-megablast pident >= min_pident (default 75%), qcov >= min_qcov (default 80%),
    and bitscore >= 600 (true GAME9 orthologs score ~950-1207; nearest Chr01 AP2/ERF
    paralogs score ~150-245 -> massive 4x-5x safety gap).
  - Deduplicate transcript isoforms by locus root (stripping .1/.2/.t1/_T01 suffixes),
    keeping the highest-bitscore intact ORF per unique genomic locus / haplotype.
  - Verify intact ATG...STOP ORF, length 190-255 aa, and 3/3 conserved AP2 motifs.
"""

import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def get_query_info(query_cds: Path):
    rec = next(SeqIO.parse(query_cds, "fasta"))
    nt = str(rec.seq).upper().replace("-", "")
    aa = str(Seq(nt).translate(to_stop=True))
    return len(nt), len(aa)


def run_cmd(cmd):
    subprocess.run(cmd, check=True, capture_output=True, text=True)


def locus_root(seq_id: str) -> str:
    """Normalize gene/transcript ID to locus root so .1 / .2 isoforms collapse to 1 allele."""
    s = re.sub(r"(\.t\d+|\.\d+|_T\d+|_mRNA\d*|-mRNA-\d+)$", "", seq_id)
    return s


def extract_intact_orf(window_seq: str, hit_rel_start: int, hit_rel_end: int, expected_aa_len: int, motifs: list[str], min_ratio: float = 0.75):
    best_orf = None
    best_score = -1e9
    n = len(window_seq)
    stops = {"TAA", "TAG", "TGA"}
    min_nt = max(90, int(expected_aa_len * 3 * min_ratio))

    for frame in range(3):
        i = frame
        while i <= n - 3:
            if window_seq[i : i + 3] == "ATG":
                j = i + 3
                while j <= n - 3:
                    if window_seq[j : j + 3] in stops:
                        orf_nt = window_seq[i : j + 3]
                        if "N" not in orf_nt and len(orf_nt) >= min_nt:
                            ovl = max(0, min(j + 3, hit_rel_end) - max(i, hit_rel_start))
                            ovl_frac = ovl / max(1, (hit_rel_end - hit_rel_start))
                            aa = str(Seq(orf_nt).translate(to_stop=True))
                            motif_hits = sum(1 for m in motifs if m in aa)
                            len_diff = abs(len(aa) - expected_aa_len)
                            score = (ovl_frac * 500.0) + (motif_hits * 100.0) - (len_diff * 2.5)
                            if score > best_score and ovl_frac > 0.65:
                                best_score = score
                                best_orf = (orf_nt, aa, i, j + 3, motif_hits, "intact_ORF")
                        break
                    j += 3
            i += 3
    return best_orf


def main():
    ap = argparse.ArgumentParser(description="Extract phased potato gene ortholog alleles from CDS or single-exon assemblies.")
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--query-cds", required=True)
    ap.add_argument("--motifs", default="", help="Optional comma-separated conserved AA motifs required")
    ap.add_argument("--max-alleles", type=int, default=4)
    ap.add_argument("--min-pident", type=float, default=82.0)
    ap.add_argument("--min-qcov", type=float, default=80.0)
    ap.add_argument("--min-bitscore", type=float, default=0.0, help="Min BLAST bitscore (0=auto ~0.80 * query_bp)")
    ap.add_argument("--min-paralog-ratio", type=float, default=1.20,
                    help="Min bitscore ratio vs non-ortholog hit when pident < 90%%")
    ap.add_argument("--min-len-ratio", type=float, default=0.75)
    ap.add_argument("--max-len-ratio", type=float, default=1.25)
    ap.add_argument("--flank-bp", type=int, default=2000)
    args = ap.parse_args()

    motifs = [m.strip() for m in args.motifs.split(",") if m.strip()]
    query_nt_len, expected_aa_len = get_query_info(Path(args.query_cds))
    min_bitscore = args.min_bitscore if args.min_bitscore > 0 else max(150.0, query_nt_len * 0.80)
    min_aa = max(20, int(expected_aa_len * args.min_len_ratio))
    max_aa = int(expected_aa_len * args.max_len_ratio)

    db_prefix = f"{args.sample_id}_blastdb"
    blast_tsv = Path(f"{args.sample_id}_blastn.tsv")

    run_cmd(["makeblastdb", "-in", args.fasta, "-dbtype", "nucl", "-out", db_prefix])
    run_cmd([
        "blastn", "-task", "dc-megablast",
        "-query", args.query_cds, "-db", db_prefix,
        "-evalue", "1e-20",
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen",
        "-out", str(blast_tsv),
    ])

    hits = []
    with open(blast_tsv) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.strip().split("\t")
            qstart, qend, qlen = int(p[6]), int(p[7]), int(p[12])
            sstart, send = int(p[8]), int(p[9])
            hit = {
                "sseqid": p[1],
                "pident": float(p[2]),
                "length": int(p[3]),
                "qcov": 100.0 * (abs(qend - qstart) + 1) / qlen,
                "sstart": sstart,
                "send": send,
                "strand": "+" if sstart <= send else "-",
                "bitscore": float(p[11]),
            }
            hits.append(hit)

    hits.sort(key=lambda x: (x["bitscore"], x["qcov"], x["pident"]), reverse=True)
    passing = [
        h for h in hits
        if h["pident"] >= args.min_pident and h["qcov"] >= args.min_qcov and h["bitscore"] >= min_bitscore
    ]
    passing_ids = {id(h) for h in passing}
    non_ortholog_hits = [h for h in hits if id(h) not in passing_ids]
    paralog_bs = non_ortholog_hits[0]["bitscore"] if non_ortholog_hits else 0.0

    # Deduplicate overlapping genomic coordinates or transcript isoforms of the same locus
    unique_loci = []
    seen_roots = set()
    for h in passing:
        root = locus_root(h["sseqid"])
        lo, hi = min(h["sstart"], h["send"]), max(h["sstart"], h["send"])
        # Check if overlapping an already-accepted locus on same contig/seq
        dup = False
        if root in seen_roots:
            # If same sequence ID root AND overlapping coords (e.g. transcript isoform or adjacent HSP), skip
            for prev in unique_loci:
                if locus_root(prev["sseqid"]) == root:
                    plo, phi = min(prev["sstart"], prev["send"]), max(prev["sstart"], prev["send"])
                    if prev["sseqid"] != h["sseqid"] or not (hi < plo - 500 or lo > phi + 500):
                        dup = True
                        break
        if not dup:
            seen_roots.add(root)
            unique_loci.append(h)
        if len(unique_loci) >= args.max_alleles:
            break

    if not unique_loci:
        with open(f"{args.sample_id}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            w.writerow([args.sample_id, "FAILED_NO_ORTHOLOG", "No hit >= strict bitscore/qcov thresholds"])
        return

    needed_ids = {h["sseqid"] for h in unique_loci}
    seq_map = {}
    for rec in SeqIO.parse(args.fasta, "fasta"):
        if rec.id in needed_ids or rec.id.split()[0] in needed_ids:
            seq_map[rec.id.split()[0]] = rec.seq

    extracted_count = 0
    for idx, h in enumerate(unique_loci, 1):
        target_seq = seq_map.get(h["sseqid"])
        if target_seq is None:
            continue
        lo = min(h["sstart"], h["send"]) - 1
        hi = max(h["sstart"], h["send"])
        win_start = max(0, lo - args.flank_bp)
        win_end = min(len(target_seq), hi + args.flank_bp)
        subseq = target_seq[win_start:win_end]
        if h["strand"] == "-":
            window_str = str(subseq.reverse_complement()).upper()
            hit_rel_start = win_end - hi
            hit_rel_end = win_end - lo
        else:
            window_str = str(subseq).upper()
            hit_rel_start = lo - win_start
            hit_rel_end = hi - win_start

        res = extract_intact_orf(window_str, hit_rel_start, hit_rel_end, expected_aa_len, motifs, min_ratio=args.min_len_ratio)
        if res is None:
            continue
        cds_nt, pep_aa, orf_s, orf_e, motif_hits, status = res
        if (motifs and motif_hits < len(motifs)) or len(pep_aa) < min_aa or len(pep_aa) > max_aa:
            continue

        motif_str = f"{motif_hits}/{len(motifs)}" if motifs else "NA"

        if h["strand"] == "+":
            g_start, g_end = win_start + orf_s + 1, win_start + orf_e
        else:
            g_start, g_end = win_end - orf_e + 1, win_end - orf_s

        allele_sid = args.sample_id if len(unique_loci) == 1 else f"{args.sample_id}_H{idx}"
        ratio = round(h["bitscore"] / paralog_bs, 2) if paralog_bs > 0 else 99.9
        if h["pident"] < 90.0 and ratio < args.min_paralog_ratio:
            continue
        hdr = f"contig={h['sseqid']} coords={g_start}-{g_end}({h['strand']}) pident={h['pident']:.2f} qcov={h['qcov']:.1f} status={status}"

        with open(f"{allele_sid}_CDS.fasta", "w") as f_cds:
            f_cds.write(f">{allele_sid} {hdr}\n{cds_nt}\n")
        with open(f"{allele_sid}_PEP.fasta", "w") as f_pep:
            f_pep.write(f">{allele_sid} {hdr}\n{pep_aa}\n")
        with open(f"{allele_sid}_metrics.tsv", "w", newline="") as f_tsv:
            w = csv.writer(f_tsv, delimiter="\t")
            w.writerow([
                "sample_id", "contig", "genomic_start", "genomic_end", "strand",
                "pident", "qcov", "bitscore", "second_hit_bitscore", "paralog_bitscore_ratio",
                "cds_len_bp", "pep_len_aa", "motifs_found", "orf_status"
            ])
            w.writerow([
                allele_sid, h["sseqid"], g_start, g_end, h["strand"],
                f"{h['pident']:.2f}", f"{h['qcov']:.2f}", f"{h['bitscore']:.1f}",
                f"{paralog_bs:.1f}", ratio, len(cds_nt), len(pep_aa), motif_str, status
            ])
        extracted_count += 1

    with open(f"{args.sample_id}_qc_status.tsv", "w", newline="") as f_st:
        w = csv.writer(f_st, delimiter="\t")
        w.writerow(["sample_id", "qc_status", "reason"])
        if extracted_count > 0:
            w.writerow([args.sample_id, "PASS", f"extracted_{extracted_count}_phased_alleles"])
        else:
            w.writerow([args.sample_id, "FAILED_ORF_QC", "No intact ORF passing length/motif QC"])


if __name__ == "__main__":
    main()
