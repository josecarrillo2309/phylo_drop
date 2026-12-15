#!/usr/bin/env python3
"""
Extended-locus population genetics analysis (5' Promoter + Exons + Introns + 3' Downstream)
for the phylodrop pipeline.

Maps MAFFT-aligned extended locus sequences onto reference 5'->3' compartment coordinates
relative to ATG (= 0 bp), computes compartment-level summary statistics (S, indels, h, Hd,
pi/kb, thetaW/kb, Tajima's D, Hudson Fst vs Wild), and generates sliding-window profiles.
"""

import argparse
import csv
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO


def normalize_cultivar_key(species: str, cultivar: str) -> tuple[str, str]:
    """Collapse phased haplotype suffixes or accession numbers for deduplicated check."""
    c = (cultivar or "").strip().lower()
    c = re.sub(r"\s*\((hap\d+|h\d+|\d{4}|ref)\)\s*$", "", c)
    c = re.sub(r"[\s_\-]+", " ", c).strip()
    return ((species or "").strip().lower(), c)


def pop_window_stats(seqs: list[str], max_missing_frac: float = 0.25) -> tuple[int, float, float, float, int]:
    """Compute S, Watterson's theta (/kb), nucleotide diversity pi (/kb), Tajima's D, and usable sites."""
    n = len(seqs)
    if n < 2 or not seqs[0]:
        return 0, 0.0, 0.0, 0.0, 0
    length = len(seqs[0])
    seg_sites = 0
    pi_sum = 0.0
    usable_sites = 0
    valid_counts = []
    for pos in range(length):
        bases = [sq[pos] for sq in seqs if sq[pos] in ("A", "C", "G", "T")]
        m = len(bases)
        if m < 2 or (1.0 - m / n) > max_missing_frac:
            continue
        usable_sites += 1
        valid_counts.append(m)
        counts = Counter(bases)
        if len(counts) > 1:
            seg_sites += 1
        diff_pairs = m * (m - 1) / 2.0 - sum(v * (v - 1) / 2.0 for v in counts.values())
        pi_sum += diff_pairs / (m * (m - 1) / 2.0)

    if usable_sites == 0:
        return 0, 0.0, 0.0, 0.0, 0

    n_eff = max(2, int(round(float(np.mean(valid_counts)))))
    a1 = sum(1.0 / i for i in range(1, n_eff))
    a2 = sum(1.0 / (i * i) for i in range(1, n_eff))
    theta_kb = (seg_sites / a1) * (1000.0 / usable_sites)
    pi_kb = pi_sum * (1000.0 / usable_sites)
    if seg_sites == 0 or n_eff < 4:
        tajima_d = 0.0
    else:
        b1 = (n_eff + 1.0) / (3.0 * (n_eff - 1.0))
        b2 = 2.0 * (n_eff * n_eff + n_eff + 3.0) / (9.0 * n_eff * (n_eff - 1.0))
        c1 = b1 - 1.0 / a1
        c2 = b2 - (n_eff + 2.0) / (a1 * n_eff) + a2 / (a1 * a1)
        e1 = c1 / a1
        e2 = c2 / (a1 * a1 + a2)
        denom = math.sqrt(max(1e-12, e1 * seg_sites + e2 * seg_sites * (seg_sites - 1)))
        tajima_d = (pi_sum - seg_sites / a1) / denom
    return seg_sites, theta_kb, pi_kb, tajima_d, usable_sites


def hudson_fst(seqs_a: list[str], seqs_b: list[str]) -> float:
    """Compute Hudson's Fst between two aligned sequence cohorts."""
    if not seqs_a or not seqs_b:
        return 0.0
    length = len(seqs_a[0])
    num = 0.0
    den = 0.0
    for pos in range(length):
        ba = [s[pos] for s in seqs_a if s[pos] in ("A", "C", "G", "T")]
        bb = [s[pos] for s in seqs_b if s[pos] in ("A", "C", "G", "T")]
        if len(ba) < 2 or len(bb) < 2:
            continue
        ca = Counter(ba)
        cb = Counter(bb)
        na, nb = len(ba), len(bb)
        pi_a = (na * (na - 1) - sum(v * (v - 1) for v in ca.values())) / (na * (na - 1))
        pi_b = (nb * (nb - 1) - sum(v * (v - 1) for v in cb.values())) / (nb * (nb - 1))
        same_ab = sum(ca[b] * cb[b] for b in ("A", "C", "G", "T"))
        pi_xy = 1.0 - same_ab / (na * nb)
        if pi_xy > 0:
            num += pi_xy - 0.5 * (pi_a + pi_b)
            den += pi_xy
    if den <= 0:
        return 0.0
    return max(0.0, num / den)


def count_haplotypes(seqs: list[str], max_missing_frac: float = 0.25) -> tuple[int, float]:
    """Compute haplotypes (h) and Nei's haplotype diversity (Hd), imputing N to column mode so low-cov Ns do not split haplotypes."""
    n = len(seqs)
    if n < 2 or not seqs[0]:
        return (1 if n == 1 else 0), 0.0
    length = len(seqs[0])
    kept_cols = []
    col_modes = []
    for pos in range(length):
        col = [sq[pos] for sq in seqs]
        valid = [b for b in col if b in ("A", "C", "G", "T")]
        if len(valid) < 2 or (1.0 - len(valid) / n) > max_missing_frac:
            continue
        kept_cols.append(pos)
        col_modes.append(Counter(valid).most_common(1)[0][0])

    if not kept_cols:
        return 1, 0.0

    hap_strings = []
    for sq in seqs:
        chars = []
        for pos, mode_b in zip(kept_cols, col_modes):
            ch = sq[pos]
            chars.append(mode_b if ch == "N" else ch)
        hap_strings.append("".join(chars))

    hap_counts = Counter(hap_strings)
    h = len(hap_counts)
    hd = (n / (n - 1.0)) * (1.0 - sum((c / n) ** 2 for c in hap_counts.values()))
    return h, max(0.0, hd)


def count_indel_columns(aln_seqs: dict[str, str], ids: list[str], col_spans: list[tuple[int, int]]) -> int:
    """Count alignment columns inside compartment spans that exhibit gap/base indel polymorphism."""
    if len(ids) < 2 or not col_spans:
        return 0
    seen = set()
    indel_cols = 0
    for c_start, c_end in col_spans:
        for c in range(c_start, c_end + 1):
            if c in seen:
                continue
            seen.add(c)
            has_gap = False
            has_base = False
            for sid in ids:
                ch = aln_seqs[sid][c]
                if ch == "-":
                    has_gap = True
                elif ch in ("A", "C", "G", "T"):
                    has_base = True
                if has_gap and has_base:
                    indel_cols += 1
                    break
    return indel_cols


def load_regions(regions_tsv: Path) -> dict[str, list[dict]]:
    """Load *_locus_regions.tsv grouped by sample_id."""
    by_sid: dict[str, list[dict]] = {}
    with open(regions_tsv, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sid = r["sample_id"]
            by_sid.setdefault(sid, []).append({
                "region_type": r["region_type"],
                "feature_name": r["feature_name"],
                "locus_start": int(r["locus_start"]),
                "locus_end": int(r["locus_end"]),
                "length_bp": int(r["length_bp"]),
                "rel_start_atg": int(r["rel_start_atg"]),
                "rel_end_atg": int(r["rel_end_atg"]),
            })
    for sid in by_sid:
        by_sid[sid].sort(key=lambda x: x["locus_start"])
    return by_sid


def choose_reference(aln_seqs: dict[str, str], regions_by_sid: dict[str, list[dict]], ref_id: str, outgroup_id: str) -> str:
    """Select best reference sample present in both alignment and regions table."""
    if ref_id in aln_seqs and ref_id in regions_by_sid:
        return ref_id
    for sid in aln_seqs:
        if sid != outgroup_id and sid in regions_by_sid and "DM1-3" in sid:
            return sid
    for sid in aln_seqs:
        if sid != outgroup_id and sid in regions_by_sid:
            return sid
    for sid in aln_seqs:
        if sid != outgroup_id:
            return sid
    return next(iter(aln_seqs))


def main():
    ap = argparse.ArgumentParser(description="Analyze extended potato locus (promoter + gene body + 3' downstream) alignment.")
    ap.add_argument("--gene", required=True)
    ap.add_argument("--locus-aln", required=True, help="MAFFT-aligned FASTA of 5'->3' extended loci")
    ap.add_argument("--regions-tsv", required=True, help="Combined TSV of *_locus_regions.tsv rows")
    ap.add_argument("--metadata", required=True, help="Cohort CSV with sample_id, broad_class, species, cultivar_or_line")
    ap.add_argument("--ref-id", default="Stub_DM1-3_v6.1_Ref")
    ap.add_argument("--outgroup-id", default="Slyc_Ref_Outgroup")
    ap.add_argument("--window-bp", type=int, default=0, help="Sliding window size in bp (0 = auto)")
    ap.add_argument("--step-bp", type=int, default=0, help="Sliding window step in bp (0 = auto)")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    aln_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(args.locus_aln, "fasta")}
    if len(aln_seqs) < 2:
        raise SystemExit("[ERROR] Need at least 2 aligned locus sequences for population genetics.")

    meta_by_sid = {}
    with open(args.metadata, newline="") as fh:
        for r in csv.DictReader(fh):
            meta_by_sid[r["sample_id"]] = r

    regions_by_sid = load_regions(Path(args.regions_tsv))
    chosen_ref = choose_reference(aln_seqs, regions_by_sid, args.ref_id, args.outgroup_id)

    ref_aln = aln_seqs[chosen_ref]
    ref_cols = [i for i, ch in enumerate(ref_aln) if ch != "-"]
    ref_len = len(ref_cols)

    ref_feats = regions_by_sid.get(chosen_ref, [])
    if not ref_feats:
        ref_feats = [{
            "region_type": "Full_Locus",
            "feature_name": "Full_Locus",
            "locus_start": 1,
            "locus_end": ref_len,
            "length_bp": ref_len,
            "rel_start_atg": 0,
            "rel_end_atg": ref_len - 1,
        }]

    # Save chosen reference locus features for R structural plotting
    ref_feat_out = outdir / f"{args.gene}_locus_regions_ref.tsv"
    with open(ref_feat_out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "region_type", "feature_name", "locus_start", "locus_end", "length_bp", "rel_start_atg", "rel_end_atg"])
        for f in ref_feats:
            w.writerow([chosen_ref, f["region_type"], f["feature_name"], f["locus_start"], f["locus_end"], f["length_bp"], f["rel_start_atg"], f["rel_end_atg"]])

    # Map every 1-based ref ungapped position -> (region_type, rel_pos_atg)
    pos_region = ["Unannotated"] * ref_len
    pos_rel_atg = list(range(ref_len))
    for f in ref_feats:
        s0 = max(0, f["locus_start"] - 1)
        e0 = min(ref_len, f["locus_end"])
        atg_offset = f["rel_start_atg"] - (f["locus_start"] - 1)
        for p0 in range(s0, e0):
            pos_region[p0] = f["region_type"]
            pos_rel_atg[p0] = p0 + atg_offset

    # Partition Petota subsets (excluding outgroup)
    all_ids = [sid for sid in aln_seqs if sid != args.outgroup_id]
    wild_ids = [s for s in all_ids if meta_by_sid.get(s, {}).get("broad_class", "") == "Wild"]
    cult_all_ids = [s for s in all_ids if s in meta_by_sid and meta_by_sid[s].get("broad_class", "") != "Wild"]
    andean_ids = [s for s in all_ids if meta_by_sid.get(s, {}).get("broad_class", "") == "Cultivated_Andean"]
    global_ids = [s for s in all_ids if meta_by_sid.get(s, {}).get("broad_class", "") == "Cultivated_Global"]

    seen_cult = set()
    dedup_ids = []
    for s in all_ids:
        r = meta_by_sid.get(s, {})
        key = normalize_cultivar_key(r.get("species", s), r.get("cultivar_or_line", s))
        if key not in seen_cult:
            seen_cult.add(key)
            dedup_ids.append(s)

    subsets = [
        ("All_Petota", all_ids),
        ("All_Petota_Dedup_Cultivar", dedup_ids),
        ("Wild", wild_ids),
        ("Cultivated_All", cult_all_ids),
        ("Cultivated_Andean", andean_ids),
        ("Cultivated_Global", global_ids),
    ]

    # Define compartments to summarize (only include compartments present in reference)
    compartments = [("Full_Locus", list(ref_cols), [(ref_cols[0], ref_cols[-1])])]
    region_groups = [
        ("Promoter", "Promoter"),
        ("Exons_CDS", "Exon"),
        ("Introns", "Intron"),
        ("Downstream_3p", "Downstream_3p"),
    ]
    for label, rtype in region_groups:
        cols = [ref_cols[p0] for p0 in range(ref_len) if pos_region[p0] == rtype]
        if cols:
            spans = []
            for f in ref_feats:
                if f["region_type"] == rtype:
                    s0 = max(0, f["locus_start"] - 1)
                    e0 = min(ref_len - 1, f["locus_end"] - 1)
                    if s0 <= e0:
                        spans.append((ref_cols[s0], ref_cols[e0]))
            compartments.append((label, cols, spans))

    def slice_cols(ids: list[str], cols: list[int]) -> list[str]:
        return ["".join(aln_seqs[s][c] for c in cols) for s in ids]

    summary_rows = []
    for comp_name, cols, col_spans in compartments:
        wild_sliced = slice_cols(wild_ids, cols) if len(wild_ids) >= 2 else []
        for sub_name, id_list in subsets:
            if len(id_list) < 2:
                continue
            sliced = slice_cols(id_list, cols)
            S, theta_kb, pi_kb, taj_d, usable = pop_window_stats(sliced)
            indel_c = count_indel_columns(aln_seqs, id_list, col_spans)
            h, hd = count_haplotypes(sliced)
            fst_w = hudson_fst(sliced, wild_sliced) if (sub_name not in ("Wild", "All_Petota", "All_Petota_Dedup_Cultivar") and wild_sliced) else float("nan")
            summary_rows.append({
                "gene": args.gene,
                "region": comp_name,
                "ref_bp": len(cols),
                "subset": sub_name,
                "n_seqs": len(id_list),
                "usable_nt_sites": usable,
                "segregating_sites_S": S,
                "indel_cols": indel_c,
                "haplotypes_h": h,
                "haplotype_diversity_Hd": round(hd, 4),
                "pi_per_kb": round(pi_kb, 4),
                "theta_W_per_kb": round(theta_kb, 4),
                "tajima_D": round(taj_d, 4),
                "fst_vs_wild": round(fst_w, 4) if not math.isnan(fst_w) else "NA",
            })

    sum_out = outdir / f"{args.gene}_locus_popgen_summary.tsv"
    sum_fields = [
        "gene", "region", "ref_bp", "subset", "n_seqs", "usable_nt_sites",
        "segregating_sites_S", "indel_cols", "haplotypes_h", "haplotype_diversity_Hd",
        "pi_per_kb", "theta_W_per_kb", "tajima_D", "fst_vs_wild",
    ]
    with open(sum_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sum_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    # Sliding window along reference ungapped coordinates
    win_bp = args.window_bp if args.window_bp > 0 else max(120, min(300, round(ref_len * 0.06)))
    win_bp = min(win_bp, max(30, ref_len))
    step_bp = args.step_bp if args.step_bp > 0 else max(30, round(win_bp / 5))

    win_rows = []
    starts = list(range(0, max(1, ref_len - win_bp + 1), step_bp))
    if starts and starts[-1] + win_bp < ref_len and ref_len >= win_bp:
        starts.append(ref_len - win_bp)

    for w0 in starts:
        w1 = min(ref_len, w0 + win_bp)
        cols = ref_cols[w0:w1]
        reg_counts = Counter(pos_region[w0:w1])
        reg_maj = reg_counts.most_common(1)[0][0]
        rel_s = pos_rel_atg[w0]
        rel_e = pos_rel_atg[w1 - 1]
        rel_mid = 0.5 * (rel_s + rel_e)

        s_all = slice_cols(all_ids, cols)
        _, th_all, pi_all, td_all, usable = pop_window_stats(s_all)

        pi_w, td_w, s_w = 0.0, 0.0, []
        if len(wild_ids) >= 2:
            s_w = slice_cols(wild_ids, cols)
            _, _, pi_w, td_w, _ = pop_window_stats(s_w)

        pi_c, td_c, fst_wc = 0.0, 0.0, 0.0
        if len(cult_all_ids) >= 2:
            s_c = slice_cols(cult_all_ids, cols)
            _, _, pi_c, td_c, _ = pop_window_stats(s_c)
            if s_w:
                fst_wc = hudson_fst(s_w, s_c)

        pi_and, fst_wa = 0.0, 0.0
        if len(andean_ids) >= 2:
            s_and = slice_cols(andean_ids, cols)
            _, _, pi_and, _, _ = pop_window_stats(s_and)
            if s_w:
                fst_wa = hudson_fst(s_w, s_and)

        pi_glb, fst_wg = 0.0, 0.0
        if len(global_ids) >= 2:
            s_glb = slice_cols(global_ids, cols)
            _, _, pi_glb, _, _ = pop_window_stats(s_glb)
            if s_w:
                fst_wg = hudson_fst(s_w, s_glb)

        win_rows.append({
            "gene": args.gene,
            "win_start_bp": w0 + 1,
            "win_end_bp": w1,
            "win_mid_bp": round(0.5 * (w0 + 1 + w1), 1),
            "rel_start_atg": rel_s,
            "rel_end_atg": rel_e,
            "rel_mid_atg": round(rel_mid, 1),
            "region_majority": reg_maj,
            "usable_sites": usable,
            "pi_all_kb": round(pi_all, 4),
            "pi_wild_kb": round(pi_w, 4),
            "pi_cult_kb": round(pi_c, 4),
            "pi_andean_kb": round(pi_and, 4),
            "pi_global_kb": round(pi_glb, 4),
            "theta_all_kb": round(th_all, 4),
            "tajima_d_all": round(td_all, 4),
            "tajima_d_wild": round(td_w, 4),
            "tajima_d_cult": round(td_c, 4),
            "fst_wild_cult": round(fst_wc, 4),
            "fst_wild_andean": round(fst_wa, 4),
            "fst_wild_global": round(fst_wg, 4),
        })

    win_out = outdir / f"{args.gene}_locus_sliding_window.tsv"
    win_fields = [
        "gene", "win_start_bp", "win_end_bp", "win_mid_bp",
        "rel_start_atg", "rel_end_atg", "rel_mid_atg", "region_majority", "usable_sites",
        "pi_all_kb", "pi_wild_kb", "pi_cult_kb", "pi_andean_kb", "pi_global_kb",
        "theta_all_kb", "tajima_d_all", "tajima_d_wild", "tajima_d_cult",
        "fst_wild_cult", "fst_wild_andean", "fst_wild_global",
    ]
    with open(win_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=win_fields, delimiter="\t")
        w.writeheader()
        w.writerows(win_rows)

    print(
        f"[LOCUS_POPGEN] gene={args.gene} ref={chosen_ref} ({ref_len} bp, {len(ref_feats)} features) "
        f"n_petota={len(all_ids)} (Wild={len(wild_ids)}, Cult={len(cult_all_ids)}) "
        f"windows={len(win_rows)} ({win_bp}bp/step {step_bp}bp)"
    )


if __name__ == "__main__":
    main()
