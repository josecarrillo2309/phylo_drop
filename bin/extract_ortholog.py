#!/usr/bin/env python3
"""
Extract the true single-copy GAME9 coding ortholog (CDS & translated peptide)
from a target potato genome/chromosome FASTA while discriminating against
closely related AP2/ERF cluster paralogs on Chromosome 1.

Strategy:
  1. Parse blastn (megablast/dc-megablast) and tblastn tabular hits against StGAME9.
  2. Identify the best genomic locus by bitscore, query coverage, and percent identity
     (AP2/ERF paralogs only align across the ~180 bp AP2 domain; true GAME9 orthologs
      align across >85% of the full 669 bp single-coding-exon CDS).
  3. Extract the genomic window (+/- flank_bp) around the top locus using Biopython.
  4. Locate the exact in-frame coding ORF (ATG ... TAA/TAG/TGA) overlapping the
     BLAST alignment coordinates, verify intact AP2/ERF conserved motif
     (YRG / WLG / RAYD), and write clean CDS + PEP FASTA + QC summary TSV.
"""

import argparse
import csv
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


def write_extended_locus(
    out_prefix: str, sample_id: str, contig: str, contig_seq, exons_1based: list[tuple[int, int]],
    strand: str, up_bp: int, down_bp: int
):
    """Extract 5'->3' extended locus (Promoter + Exons + Introns + 3' Downstream) and region table."""
    seq_len = len(contig_seq)
    exons_sorted = sorted(exons_1based, key=lambda x: x[0])
    gene_start = exons_sorted[0][0]
    gene_end = exons_sorted[-1][1]

    if strand == "+":
        loc_g_start = max(1, gene_start - up_bp)
        loc_g_end = min(seq_len, gene_end + down_bp)
        locus_seq = str(contig_seq[loc_g_start - 1 : loc_g_end]).upper()
        ex_loc = [(gs - loc_g_start + 1, ge - loc_g_start + 1) for gs, ge in exons_sorted]
        actual_up = gene_start - loc_g_start
        actual_down = loc_g_end - gene_end
    else:
        loc_g_start = max(1, gene_start - down_bp)
        loc_g_end = min(seq_len, gene_end + up_bp)
        locus_seq = str(contig_seq[loc_g_start - 1 : loc_g_end].reverse_complement()).upper()
        ex_loc = [(loc_g_end - ge + 1, loc_g_end - gs + 1) for gs, ge in reversed(exons_sorted)]
        actual_up = loc_g_end - gene_end
        actual_down = gene_start - loc_g_start

    atg_pos = ex_loc[0][0]  # 1-based position of A in ATG (relative coord = 0)
    regions = []
    if atg_pos > 1:
        regions.append(("Promoter", "Promoter_5p", 1, atg_pos - 1))
    prev_end = atg_pos - 1
    for i, (es, ee) in enumerate(ex_loc, 1):
        if i > 1 and es > prev_end + 1:
            regions.append(("Intron", f"Intron_{i - 1}", prev_end + 1, es - 1))
        regions.append(("Exon", f"Exon_{i}", es, ee))
        prev_end = ee
    if prev_end < len(locus_seq):
        regions.append(("Downstream_3p", "Downstream_3p", prev_end + 1, len(locus_seq)))

    hdr = (
        f"contig={contig} coords={loc_g_start}-{loc_g_end}({strand}) "
        f"up_bp={actual_up} down_bp={actual_down} locus_len={len(locus_seq)} exons={len(ex_loc)}"
    )
    with open(f"{out_prefix}_locus.fasta", "w") as f_loc:
        f_loc.write(f">{sample_id} {hdr}\n{locus_seq}\n")

    with open(f"{out_prefix}_locus_regions.tsv", "w", newline="") as f_reg:
        w = csv.writer(f_reg, delimiter="\t")
        w.writerow([
            "sample_id", "region_type", "feature_name",
            "locus_start", "locus_end", "length_bp", "rel_start_atg", "rel_end_atg"
        ])
        for rtype, fname, ls, le in regions:
            w.writerow([
                sample_id, rtype, fname, ls, le, le - ls + 1, ls - atg_pos, le - atg_pos
            ])


def extract_via_miniprot(genome: Path, query_aa: str, expected_aa_len: int, min_pident: float, min_ratio: float, max_ratio: float, min_paralog_ratio: float, motifs: list[str], out_prefix: str):
    """Extract best spliced (multi-exon or single-exon) CDS ortholog using miniprot."""
    pep_tmp = Path(f"{out_prefix}_query_pep.fa")
    pep_tmp.write_text(f">query\n{query_aa}\n")
    try:
        gff_txt = run_cmd(["miniprot", "--gff", "-p", "0.5", "--outs=0.5", "-N", "8", str(genome), str(pep_tmp)])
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
        ftype = p[2]
        if ftype == "mRNA":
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
        elif ftype == "CDS" and cur is not None:
            cur["cds"].append((int(p[3]), int(p[4])))

    if not models:
        return None, 0.0
    models.sort(key=lambda m: (m["score"], m["identity"]), reverse=True)
    second_score = 0.0
    if models:
        m0 = models[0]
        for cand in models[1:]:
            same_loc = (cand["contig"] == m0["contig"]) and not (cand["end"] < m0["start"] - 500 or cand["start"] > m0["end"] + 500)
            if not same_loc:
                second_score = cand["score"]
                break
    if models and second_score > 0:
        top_ratio = models[0]["score"] / second_score
        if models[0]["identity"] < 88.0 and top_ratio < min_paralog_ratio:
            return None, second_score

    needed = {m["contig"] for m in models}
    seq_map = {}
    for rec in SeqIO.parse(genome, "fasta"):
        sid = rec.id.split()[0]
        if sid in needed or rec.id in needed:
            seq_map[sid] = rec.seq

    min_aa = max(20, int(expected_aa_len * min_ratio))
    max_aa = int(expected_aa_len * max_ratio)
    for m in models:
        seq_obj = seq_map.get(m["contig"])
        if seq_obj is None or not m["cds"]:
            continue
        exons = sorted(m["cds"], key=lambda x: x[0])
        parts = [str(seq_obj[s - 1 : e]).upper() for s, e in exons]
        raw_nt = "".join(parts)
        cds_nt = str(Seq(raw_nt).reverse_complement()) if m["strand"] == "-" else raw_nt
        # Ensure stop codon included if immediately downstream
        if len(cds_nt) % 3 == 0 and cds_nt[-3:] not in {"TAA", "TAG", "TGA"}:
            if m["strand"] == "+":
                tail = str(seq_obj[exons[-1][1] : exons[-1][1] + 3]).upper()
                if tail in {"TAA", "TAG", "TGA"}:
                    cds_nt += tail
                    exons[-1] = (exons[-1][0], exons[-1][1] + 3)
            else:
                tail = str(seq_obj[max(0, exons[0][0] - 4) : exons[0][0] - 1].reverse_complement()).upper()
                if tail in {"TAA", "TAG", "TGA"}:
                    cds_nt += tail
                    exons[0] = (max(1, exons[0][0] - 3), exons[0][1])
        if len(cds_nt) % 3 != 0 or "N" in cds_nt:
            continue
        pep_aa = str(Seq(cds_nt).translate(to_stop=True))
        motif_hits = sum(1 for mt in motifs if mt in pep_aa)
        if not cds_nt.startswith("ATG") or len(pep_aa) < min_aa or len(pep_aa) > max_aa:
            continue
        if m["identity"] < min_pident:
            continue
        if motifs and motif_hits < len(motifs):
            continue
        m["cds"] = exons
        m["contig_seq"] = seq_obj
        m["cds_nt"] = cds_nt
        m["pep_aa"] = pep_aa
        m["motif_hits"] = motif_hits
        m["qcov"] = min(100.0, 100.0 * len(pep_aa) / max(1, expected_aa_len))
        return m, second_score
    return None, second_score


def find_best_hit(blastn_tsv: Path, min_pident: float, min_qcov: float):
    hits = []
    with open(blastn_tsv) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen
            hit = {
                "qseqid": parts[0],
                "sseqid": parts[1],
                "pident": float(parts[2]),
                "length": int(parts[3]),
                "qstart": int(parts[6]),
                "qend": int(parts[7]),
                "sstart": int(parts[8]),
                "send": int(parts[9]),
                "evalue": float(parts[10]),
                "bitscore": float(parts[11]),
                "qlen": int(parts[12]),
                "slen": int(parts[13]),
            }
            hit["qcov"] = 100.0 * (abs(hit["qend"] - hit["qstart"]) + 1) / hit["qlen"]
            hit["strand"] = "+" if hit["sstart"] <= hit["send"] else "-"
            hits.append(hit)

    hits.sort(key=lambda x: (x["bitscore"], x["qcov"], x["pident"]), reverse=True)
    passing = [h for h in hits if h["pident"] >= min_pident and h["qcov"] >= min_qcov]
    second_bitscore = 0.0
    if passing:
        best = passing[0]
        blo, bhi = min(best["sstart"], best["send"]), max(best["sstart"], best["send"])
        for h in hits:
            if h is best:
                continue
            hlo, hhi = min(h["sstart"], h["send"]), max(h["sstart"], h["send"])
            same_locus = (h["sseqid"] == best["sseqid"]) and not (hhi < blo - 500 or hlo > bhi + 500)
            if not same_locus:
                second_bitscore = h["bitscore"]
                break
    return (passing[0] if passing else None), second_bitscore, len(hits)


def extract_intact_orf(window_seq: str, hit_rel_start: int, hit_rel_end: int, expected_aa_len: int, motifs: list[str], min_ratio: float = 0.70):
    """
    Search all 3 forward frames of the strand-oriented genomic window for an intact
    ATG...STOP ORF that overlaps the BLAST hit and best matches expected gene length
    and optional conserved motifs.
    """
    best_orf = None
    best_score = -1e9
    n = len(window_seq)
    stops = {"TAA", "TAG", "TGA"}
    min_nt = max(90, int(expected_aa_len * 3 * min_ratio))

    for frame in range(3):
        i = frame
        while i <= n - 3:
            codon = window_seq[i : i + 3]
            if codon == "ATG":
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
                            if score > best_score and ovl_frac > 0.6:
                                best_score = score
                                best_orf = (orf_nt, aa, i, j + 3, motif_hits, "intact_ORF")
                        break
                    j += 3
            i += 3

    if best_orf is not None:
        return best_orf

    # Fallback: use exact BLAST-aligned coordinates trimmed to codon boundary
    aligned_nt = window_seq[hit_rel_start:hit_rel_end]
    trim_len = (len(aligned_nt) // 3) * 3
    aligned_nt = aligned_nt[:trim_len]
    aa = str(Seq(aligned_nt).translate(to_stop=False))
    motif_hits = sum(1 for m in motifs if m in aa)
    return aligned_nt, aa.rstrip("*"), hit_rel_start, hit_rel_start + trim_len, motif_hits, "blast_aligned_CDS"


def main():
    ap = argparse.ArgumentParser(description="Identify and extract a potato gene CDS ortholog (uni-exon or multi-exon via miniprot).")
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--query-cds", required=True)
    ap.add_argument("--mode", choices=["auto", "blast", "miniprot"], default="auto",
                    help="auto: use miniprot if installed, else dc-megablast single-exon ORF")
    ap.add_argument("--motifs", default="", help="Optional comma-separated conserved AA motifs required")
    ap.add_argument("--min-pident", type=float, default=82.0)
    ap.add_argument("--min-qcov", type=float, default=80.0)
    ap.add_argument("--min-paralog-ratio", type=float, default=1.20,
                    help="Min top/second score ratio required when identity < 88%% (guards against paralogs)")
    ap.add_argument("--min-len-ratio", type=float, default=0.75)
    ap.add_argument("--max-len-ratio", type=float, default=1.25)
    ap.add_argument("--flank-bp", type=int, default=1500)
    ap.add_argument("--save-locus", action="store_true",
                    help="Also extract 5'->3' extended locus (promoter + exons/introns + 3' downstream) and regions TSV")
    ap.add_argument("--locus-upstream-bp", type=int, default=2000)
    ap.add_argument("--locus-downstream-bp", type=int, default=1000)
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()

    motifs = [m.strip() for m in args.motifs.split(",") if m.strip()]
    _, expected_aa_len, query_aa = get_query_info(Path(args.query_cds))
    min_aa = max(20, int(expected_aa_len * args.min_len_ratio))
    max_aa = int(expected_aa_len * args.max_len_ratio)

    use_mp = (args.mode == "miniprot") or (args.mode == "auto" and shutil.which("miniprot") is not None)
    if use_mp:
        if shutil.which("miniprot") is None:
            sys.exit("[ERROR] --mode miniprot requested but 'miniprot' is not installed in PATH.")
        mp_hit, second_score = extract_via_miniprot(
            Path(args.genome), query_aa, expected_aa_len, args.min_pident,
            args.min_len_ratio, args.max_len_ratio, args.min_paralog_ratio, motifs, args.out_prefix
        )
        if mp_hit is None:
            with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
                w = csv.writer(f_st, delimiter="\t")
                w.writerow(["sample_id", "qc_status", "reason"])
                w.writerow([args.sample_id, "FAILED_MINIPROT_QC", "No intact spliced ortholog passing thresholds"])
            return
        motif_str = f"{mp_hit['motif_hits']}/{len(motifs)}" if motifs else "NA"
        ratio = round(mp_hit["score"] / second_score, 2) if second_score > 0 else 99.9
        hdr = (
            f"contig={mp_hit['contig']} coords={mp_hit['start']}-{mp_hit['end']}({mp_hit['strand']}) "
            f"pident={mp_hit['identity']:.2f} qcov={mp_hit['qcov']:.1f} status=miniprot_spliced_ORF"
        )
        with open(f"{args.out_prefix}_CDS.fasta", "w") as f_cds:
            f_cds.write(f">{args.sample_id} {hdr}\n{mp_hit['cds_nt']}\n")
        with open(f"{args.out_prefix}_PEP.fasta", "w") as f_pep:
            f_pep.write(f">{args.sample_id} {hdr}\n{mp_hit['pep_aa']}\n")
        with open(f"{args.out_prefix}_metrics.tsv", "w", newline="") as f_tsv:
            writer = csv.writer(f_tsv, delimiter="\t")
            writer.writerow([
                "sample_id", "contig", "genomic_start", "genomic_end", "strand",
                "pident", "qcov", "bitscore", "second_hit_bitscore", "paralog_bitscore_ratio",
                "cds_len_bp", "pep_len_aa", "motifs_found", "orf_status"
            ])
            writer.writerow([
                args.sample_id, mp_hit["contig"], mp_hit["start"], mp_hit["end"], mp_hit["strand"],
                f"{mp_hit['identity']:.2f}", f"{mp_hit['qcov']:.2f}", f"{mp_hit['score']:.1f}",
                f"{second_score:.1f}", ratio,
                len(mp_hit["cds_nt"]), len(mp_hit["pep_aa"]), motif_str, "miniprot_spliced_ORF"
            ])
        with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            w.writerow([args.sample_id, "PASS", f"miniprot_spliced_{len(mp_hit['pep_aa'])}aa_exons_{len(mp_hit['cds'])}"])
        if args.save_locus:
            write_extended_locus(
                args.out_prefix, args.sample_id, mp_hit["contig"], mp_hit["contig_seq"],
                mp_hit["cds"], mp_hit["strand"], args.locus_upstream_bp, args.locus_downstream_bp
            )
        return

    db_prefix = f"{args.out_prefix}_blastdb"
    blast_tsv = Path(f"{args.out_prefix}_blastn.tsv")

    run_cmd(["makeblastdb", "-in", args.genome, "-dbtype", "nucl", "-out", db_prefix])
    run_cmd([
        "blastn",
        "-task", "dc-megablast",
        "-query", args.query_cds,
        "-db", db_prefix,
        "-evalue", "1e-20",
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen",
        "-out", str(blast_tsv),
    ])

    best, second_bitscore, total_hits = find_best_hit(blast_tsv, args.min_pident, args.min_qcov)
    if best is None:
        with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            w.writerow([args.sample_id, "FAILED_NO_ORTHOLOG", f"No hit >= {args.min_pident}% pident & {args.min_qcov}% qcov"])
        print(f"[WARN] {args.sample_id}: No ortholog meeting strict thresholds. Skipping cleanly.", file=sys.stderr)
        return
    if second_bitscore > 0 and best["pident"] < 88.0 and (best["bitscore"] / second_bitscore) < args.min_paralog_ratio:
        with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            w.writerow([args.sample_id, "FAILED_PARALOG_AMBIGUITY", f"pident={best['pident']:.1f} ratio={best['bitscore']/second_bitscore:.2f}"])
        print(f"[WARN] {args.sample_id}: Ambiguous paralog bitscore ratio. Skipping cleanly.", file=sys.stderr)
        return

    # Extract target scaffold/chromosome sequence
    target_seq = None
    for rec in SeqIO.parse(args.genome, "fasta"):
        if rec.id == best["sseqid"] or rec.id.split()[0] == best["sseqid"] or best["sseqid"] in rec.id:
            target_seq = rec.seq
            break
    if target_seq is None:
        with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            w.writerow([args.sample_id, "FAILED_CONTIG_NOT_FOUND", best["sseqid"]])
        return

    lo = min(best["sstart"], best["send"]) - 1  # 0-based inclusive
    hi = max(best["sstart"], best["send"])      # 0-based exclusive
    win_start = max(0, lo - args.flank_bp)
    win_end = min(len(target_seq), hi + args.flank_bp)

    subseq = target_seq[win_start:win_end]
    if best["strand"] == "-":
        window_str = str(subseq.reverse_complement()).upper()
        hit_rel_start = win_end - hi
        hit_rel_end = win_end - lo
    else:
        window_str = str(subseq).upper()
        hit_rel_start = lo - win_start
        hit_rel_end = hi - win_start

    cds_nt, pep_aa, orf_s, orf_e, motif_hits, status = extract_intact_orf(
        window_str, hit_rel_start, hit_rel_end, expected_aa_len, motifs, min_ratio=args.min_len_ratio
    )

    motif_ok = (not motifs) or (motif_hits >= len(motifs))
    motif_str = f"{motif_hits}/{len(motifs)}" if motifs else "NA"
    if status != "intact_ORF" or not motif_ok or len(pep_aa) < min_aa or len(pep_aa) > max_aa:
        with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
            w = csv.writer(f_st, delimiter="\t")
            w.writerow(["sample_id", "qc_status", "reason"])
            w.writerow([args.sample_id, "FAILED_ORF_QC", f"status={status}, motifs={motif_str}, aa={len(pep_aa)} (expected {min_aa}-{max_aa})"])
        print(f"[WARN] {args.sample_id}: Failed strict ORF QC ({status}, motifs={motif_str}, aa={len(pep_aa)}).", file=sys.stderr)
        return

    with open(f"{args.out_prefix}_qc_status.tsv", "w", newline="") as f_st:
        w = csv.writer(f_st, delimiter="\t")
        w.writerow(["sample_id", "qc_status", "reason"])
        w.writerow([args.sample_id, "PASS", f"intact_ORF_{len(pep_aa)}aa_motifs_{motif_str}"])

    if best["strand"] == "+":
        genomic_start = win_start + orf_s + 1
        genomic_end = win_start + orf_e
    else:
        genomic_start = win_end - orf_e + 1
        genomic_end = win_end - orf_s

    header_meta = (
        f"contig={best['sseqid']} coords={genomic_start}-{genomic_end}({best['strand']}) "
        f"pident={best['pident']:.2f} qcov={best['qcov']:.1f} status={status}"
    )

    with open(f"{args.out_prefix}_CDS.fasta", "w") as f_cds:
        f_cds.write(f">{args.sample_id} {header_meta}\n{cds_nt}\n")

    with open(f"{args.out_prefix}_PEP.fasta", "w") as f_pep:
        f_pep.write(f">{args.sample_id} {header_meta}\n{pep_aa}\n")

    paralog_margin_ratio = round(best["bitscore"] / second_bitscore, 2) if second_bitscore > 0 else 99.9

    with open(f"{args.out_prefix}_metrics.tsv", "w", newline="") as f_tsv:
        writer = csv.writer(f_tsv, delimiter="\t")
        writer.writerow([
            "sample_id", "contig", "genomic_start", "genomic_end", "strand",
            "pident", "qcov", "bitscore", "second_hit_bitscore", "paralog_bitscore_ratio",
            "cds_len_bp", "pep_len_aa", "motifs_found", "orf_status"
        ])
        writer.writerow([
            args.sample_id, best["sseqid"], genomic_start, genomic_end, best["strand"],
            f"{best['pident']:.2f}", f"{best['qcov']:.2f}", f"{best['bitscore']:.1f}",
            f"{second_bitscore:.1f}", paralog_margin_ratio,
            len(cds_nt), len(pep_aa), motif_str, status
        ])
    if args.save_locus:
        write_extended_locus(
            args.out_prefix, args.sample_id, best["sseqid"], target_seq,
            [(genomic_start, genomic_end)], best["strand"],
            args.locus_upstream_bp, args.locus_downstream_bp
        )


if __name__ == "__main__":
    main()
