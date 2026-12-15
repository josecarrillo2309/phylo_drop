#!/usr/bin/env python3
"""
Extract ALL true coding ortholog alleles (e.g., 2 haplotypes in diploids, up to 4
haplotypes in autotetraploids) from either a multi-haplotype CDS FASTA or a
multi-haplotype genome assembly FASTA while excluding paralogs and duplicate
splice isoforms of the same locus.

Supports:
  - Spliced multi-exon (or single-exon) extraction on genomic assemblies via miniprot.
  - Fast dc-megablast extraction on pre-spliced multi-allele CDS transcriptomes.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def get_query_info(query_cds: Path):
    rec = next(SeqIO.parse(query_cds, "fasta"))
    nt = str(rec.seq).upper().replace("-", "")
    aa = str(Seq(nt).translate(to_stop=True))
    return len(nt), len(aa), aa


def run_cmd(cmd):
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return res.stdout


def locus_root(seq_id: str) -> str:
    """Normalize gene/transcript ID to locus root so .1 / .2 isoforms collapse to 1 allele."""
    return re.sub(r"(\.t\d+|\.\d+|_T\d+|_mRNA\d*|-mRNA-\d+)$", "", seq_id)


def is_genomic_assembly(fasta_path: Path, threshold_bp: int = 15000) -> bool:
    """Detect whether target FASTA contains genomic contigs/chromosomes rather than spliced CDS transcripts."""
    for idx, rec in enumerate(SeqIO.parse(fasta_path, "fasta")):
        if len(rec.seq) >= threshold_bp:
            return True
        if idx >= 25:
            break
    return False


def extract_multi_via_miniprot(
    fasta_path: Path,
    sample_id: str,
    query_aa: str,
    expected_aa_len: int,
    max_alleles: int,
    min_pident: float,
    min_len_ratio: float,
    max_len_ratio: float,
    min_paralog_ratio: float,
    motifs: list[str],
) -> int:
    """Extract up to max_alleles distinct spliced ortholog alleles from a genomic assembly using miniprot."""
    pep_tmp = Path(f"{sample_id}_query_pep.fa")
    pep_tmp.write_text(f">query\n{query_aa}\n")
    try:
        gff_txt = run_cmd([
            "miniprot", "--gff", "-p", "0.5", "--outs=0.5",
            "-N", str(max(12, max_alleles * 3)), str(fasta_path), str(pep_tmp),
        ])
    finally:
        pep_tmp.unlink(missing_ok=True)

    models = []
    cur = None
    for line in gff_txt.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) < 9:
            continue
        if p[2] == "mRNA":
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            cur = {
                "contig": p[0],
                "start": int(p[3]),
                "end": int(p[4]),
                "score": float(p[5]) if p[5] != "." else 0.0,
                "strand": p[6],
                "identity": float(attrs.get("Identity", "0")) * 100.0,
                "cds": [],
            }
            models.append(cur)
        elif p[2] == "CDS" and cur is not None:
            cur["cds"].append((int(p[3]), int(p[4])))

    if not models:
        return 0

    models.sort(key=lambda m: (m["score"], m["identity"]), reverse=True)

    # Deduplicate overlapping models at the same physical genomic locus
    unique_models = []
    for m in models:
        dup = False
        for prev in unique_models:
            if prev["contig"] == m["contig"] and not (m["end"] < prev["start"] - 500 or m["start"] > prev["end"] + 500):
                dup = True
                break
        if not dup:
            unique_models.append(m)

    needed = {m["contig"] for m in unique_models}
    seq_map = {}
    for rec in SeqIO.parse(fasta_path, "fasta"):
        sid = rec.id.split()[0]
        if sid in needed or rec.id in needed:
            seq_map[sid] = rec.seq

    min_aa = max(20, int(expected_aa_len * min_len_ratio))
    max_aa = int(expected_aa_len * max_len_ratio)

    valid_alleles = []
    rejected_scores = []
    top_score = unique_models[0]["score"] if unique_models else 0.0

    for m in unique_models:
        seq_obj = seq_map.get(m["contig"])
        if seq_obj is None or not m["cds"]:
            continue
        exons = sorted(m["cds"], key=lambda x: x[0])
        raw_nt = "".join(str(seq_obj[s - 1 : e]).upper() for s, e in exons)
        cds_nt = str(Seq(raw_nt).reverse_complement()) if m["strand"] == "-" else raw_nt
        if len(cds_nt) % 3 == 0 and cds_nt[-3:] not in {"TAA", "TAG", "TGA"}:
            if m["strand"] == "+":
                tail = str(seq_obj[exons[-1][1] : exons[-1][1] + 3]).upper()
            else:
                tail = str(seq_obj[max(0, exons[0][0] - 4) : exons[0][0] - 1].reverse_complement()).upper()
            if tail in {"TAA", "TAG", "TGA"}:
                cds_nt += tail

        if len(cds_nt) % 3 != 0 or "N" in cds_nt or not cds_nt.startswith("ATG"):
            rejected_scores.append(m["score"])
            continue
        pep_aa = str(Seq(cds_nt).translate(to_stop=True))
        motif_hits = sum(1 for mt in motifs if mt in pep_aa)
        if len(pep_aa) < min_aa or len(pep_aa) > max_aa or m["identity"] < min_pident or (motifs and motif_hits < len(motifs)):
            rejected_scores.append(m["score"])
            continue
        # Guard against lower-scoring paralogs being accepted as extra alleles
        if m["identity"] < 90.0 and top_score > 0 and (top_score / max(1.0, m["score"])) > min_paralog_ratio:
            rejected_scores.append(m["score"])
            continue

        m["cds_nt"] = cds_nt
        m["pep_aa"] = pep_aa
        m["motif_hits"] = motif_hits
        m["qcov"] = min(100.0, 100.0 * len(pep_aa) / max(1, expected_aa_len))
        valid_alleles.append(m)

    if len(valid_alleles) > max_alleles:
        for extra in valid_alleles[max_alleles:]:
            rejected_scores.append(extra["score"])
        valid_alleles = valid_alleles[:max_alleles]

    paralog_sc = max(rejected_scores) if rejected_scores else 0.0
    kept = []
    for m in valid_alleles:
        ratio = round(m["score"] / paralog_sc, 2) if paralog_sc > 0 else 99.9
        if m["identity"] < 88.0 and paralog_sc > 0 and ratio < min_paralog_ratio:
            continue
        m["ratio"] = ratio
        kept.append(m)

    for idx, m in enumerate(kept, 1):
        allele_sid = sample_id if len(kept) == 1 else f"{sample_id}_H{idx}"
        motif_str = f"{m['motif_hits']}/{len(motifs)}" if motifs else "NA"
        hdr = (
            f"contig={m['contig']} coords={m['start']}-{m['end']}({m['strand']}) "
            f"pident={m['identity']:.2f} qcov={m['qcov']:.1f} status=miniprot_spliced_ORF"
        )
        with open(f"{allele_sid}_CDS.fasta", "w") as f_cds:
            f_cds.write(f">{allele_sid} {hdr}\n{m['cds_nt']}\n")
        with open(f"{allele_sid}_PEP.fasta", "w") as f_pep:
            f_pep.write(f">{allele_sid} {hdr}\n{m['pep_aa']}\n")
        with open(f"{allele_sid}_metrics.tsv", "w", newline="") as f_tsv:
            w = csv.writer(f_tsv, delimiter="\t")
            w.writerow([
                "sample_id", "contig", "genomic_start", "genomic_end", "strand",
                "pident", "qcov", "bitscore", "second_hit_bitscore", "paralog_bitscore_ratio",
                "cds_len_bp", "pep_len_aa", "motifs_found", "orf_status",
            ])
            w.writerow([
                allele_sid, m["contig"], m["start"], m["end"], m["strand"],
                f"{m['identity']:.2f}", f"{m['qcov']:.2f}", f"{m['score']:.1f}",
                f"{paralog_sc:.1f}", m["ratio"],
                len(m["cds_nt"]), len(m["pep_aa"]), motif_str, "miniprot_spliced_ORF",
            ])
    return len(kept)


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
    ap = argparse.ArgumentParser(description="Extract multi-allele potato gene orthologs from CDS or multi-haplotype assemblies.")
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--query-cds", required=True)
    ap.add_argument("--mode", choices=["auto", "blast", "miniprot"], default="auto",
                    help="auto: use miniprot for genomic assemblies (>=15 kb contigs) and dc-megablast for CDS files")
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
    fasta_path = Path(args.fasta)
    query_nt_len, expected_aa_len, query_aa = get_query_info(Path(args.query_cds))

    use_mp = (args.mode == "miniprot") or (
        args.mode == "auto" and shutil.which("miniprot") is not None and is_genomic_assembly(fasta_path)
    )
    if use_mp:
        if shutil.which("miniprot") is None:
            sys.exit("[ERROR] --mode miniprot requested but 'miniprot' is not installed in PATH.")
        n_mp = extract_multi_via_miniprot(
            fasta_path, args.sample_id, query_aa, expected_aa_len,
            args.max_alleles, args.min_pident, args.min_len_ratio, args.max_len_ratio,
            args.min_paralog_ratio, motifs,
        )
        with open(f"{args.sample_id}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            if n_mp > 0:
                w.writerow([args.sample_id, "PASS", f"extracted_{n_mp}_miniprot_alleles"])
            else:
                w.writerow([args.sample_id, "FAILED_MINIPROT_QC", "No intact spliced ortholog alleles passing thresholds"])
        return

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
        dup = False
        if root in seen_roots:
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

    extracted_candidates = []
    for h in unique_loci:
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
        ratio = round(h["bitscore"] / paralog_bs, 2) if paralog_bs > 0 else 99.9
        if h["pident"] < 90.0 and ratio < args.min_paralog_ratio:
            continue
        g_start, g_end = (win_start + orf_s + 1, win_start + orf_e) if h["strand"] == "+" else (win_end - orf_e + 1, win_end - orf_s)
        extracted_candidates.append((h, cds_nt, pep_aa, g_start, g_end, motif_hits, status, ratio))

    for idx, (h, cds_nt, pep_aa, g_start, g_end, motif_hits, status, ratio) in enumerate(extracted_candidates, 1):
        allele_sid = args.sample_id if len(extracted_candidates) == 1 else f"{args.sample_id}_H{idx}"
        motif_str = f"{motif_hits}/{len(motifs)}" if motifs else "NA"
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
                "cds_len_bp", "pep_len_aa", "motifs_found", "orf_status",
            ])
            w.writerow([
                allele_sid, h["sseqid"], g_start, g_end, h["strand"],
                f"{h['pident']:.2f}", f"{h['qcov']:.2f}", f"{h['bitscore']:.1f}",
                f"{paralog_bs:.1f}", ratio, len(cds_nt), len(pep_aa), motif_str, status,
            ])

    with open(f"{args.sample_id}_qc_status.tsv", "w", newline="") as f_st:
        w = csv.writer(f_st, delimiter="\t")
        w.writerow(["sample_id", "qc_status", "reason"])
        if extracted_candidates:
            w.writerow([args.sample_id, "PASS", f"extracted_{len(extracted_candidates)}_phased_alleles"])
        else:
            w.writerow([args.sample_id, "FAILED_ORF_QC", "No intact ORF passing length/motif QC"])


if __name__ == "__main__":
    main()
