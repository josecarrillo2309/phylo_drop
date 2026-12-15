#!/usr/bin/env python3
"""
Selective Pressure Analysis (dN/dS, omega, Codon-Site Selection & Sliding-Window Profile)
for the GAME9 coding sequence alignment across Solanum cohorts.

Combines three complementary molecular-evolution approaches:
  1. Phylogenetic Maximum-Likelihood Codon Model (IQ-TREE2 GY+F3X4):
     - Full alignment (all potatoes + tomato outgroup)
     - Potato-only clade (Solanum section Petota)
     - Wild relatives vs. Cultivated S. tuberosum subsets
  2. Exact Nei-Gojobori (1986) with Jukes-Cantor correction (NG86-JC) pairwise
     dN, dS, and dN/dS (omega) matrix + Z-test of selection (purifying vs. neutral)
     between functional groups (Wild, Cultivated Andean, Cultivated Global, Outgroup).
  3. Sliding-window dN/dS (15-codon window, step 3) & per-codon non-synonymous
     vs. synonymous substitution profiling across functional domains of GAME9:
     - N-terminal Acidic / Transactivation Region (aa 1-82)
     - Conserved AP2/ERF DNA-Binding Domain (aa 83-147)
     - Poly-Serine / C-terminal Regulatory Tail (aa 148-222)
"""

import argparse
import csv
import math
import re
import subprocess
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


BASES = ("A", "C", "G", "T")
STOPS = {"TAA", "TAG", "TGA"}

# Precompute synonymous/nonsynonymous site fractions for all 61 sense codons (Nei-Gojobori 1986)
CODON_AA = {}
S_SITES = {}
N_SITES = {}
for b1 in BASES:
    for b2 in BASES:
        for b3 in BASES:
            c = b1 + b2 + b3
            aa = str(Seq(c).translate())
            CODON_AA[c] = aa
            if c in STOPS:
                continue
            s_frac = 0.0
            n_frac = 0.0
            for pos in range(3):
                syn_mut = 0
                non_mut = 0
                valid_mut = 0
                for alt in BASES:
                    if alt == c[pos]:
                        continue
                    c_alt = c[:pos] + alt + c[pos + 1 :]
                    if c_alt in STOPS:
                        continue
                    valid_mut += 1
                    if str(Seq(c_alt).translate()) == aa:
                        syn_mut += 1
                    else:
                        non_mut += 1
                if valid_mut > 0:
                    s_frac += syn_mut / valid_mut
                    n_frac += non_mut / valid_mut
            S_SITES[c] = s_frac
            N_SITES[c] = n_frac


def ng86_codon_diffs(c1: str, c2: str):
    """Exact Nei-Gojobori (1986) fractional synonymous (sd) and nonsynonymous (nd) differences."""
    if c1 == c2:
        return 0.0, 0.0
    diffs = [i for i in range(3) if c1[i] != c2[i]]
    k = len(diffs)
    if k == 1:
        return (1.0, 0.0) if CODON_AA[c1] == CODON_AA[c2] else (0.0, 1.0)

    # Enumerate all mutational pathways (2 for k=2, 6 for k=3), averaging over non-stop pathways
    from itertools import permutations
    valid_paths = 0
    sd_sum = 0.0
    nd_sum = 0.0
    for perm in permutations(diffs):
        cur = c1
        path_sd = 0.0
        path_nd = 0.0
        hit_stop = False
        for pos in perm:
            nxt = cur[:pos] + c2[pos] + cur[pos + 1 :]
            if nxt in STOPS:
                hit_stop = True
                break
            if CODON_AA[cur] == CODON_AA[nxt]:
                path_sd += 1.0
            else:
                path_nd += 1.0
            cur = nxt
        if not hit_stop:
            valid_paths += 1
            sd_sum += path_sd
            nd_sum += path_nd
    if valid_paths == 0:
        return 0.0, float(k)
    return sd_sum / valid_paths, nd_sum / valid_paths


def jc_correct(p: float) -> float:
    if p <= 0.0:
        return 0.0
    if p >= 0.749:
        return float("nan")
    return -0.75 * math.log(1.0 - (4.0 / 3.0) * p)


def pairwise_ng86(seq1: str, seq2: str):
    """Compute NG86 S, N, Sd, Nd, pS, pN, dS, dN, omega (dN/dS), and Z-test p-value."""
    S_tot = 0.0
    N_tot = 0.0
    Sd_tot = 0.0
    Nd_tot = 0.0
    codons_compared = 0

    for i in range(0, min(len(seq1), len(seq2)) - 2, 3):
        c1 = seq1[i : i + 3]
        c2 = seq2[i : i + 3]
        if c1 not in S_SITES or c2 not in S_SITES:
            continue
        codons_compared += 1
        S_tot += 0.5 * (S_SITES[c1] + S_SITES[c2])
        N_tot += 0.5 * (N_SITES[c1] + N_SITES[c2])
        sd, nd = ng86_codon_diffs(c1, c2)
        Sd_tot += sd
        Nd_tot += nd

    if S_tot == 0 or N_tot == 0:
        return dict(codons=codons_compared, S=0, N=0, Sd=0, Nd=0, dS=float("nan"), dN=float("nan"), omega=float("nan"), z_stat=float("nan"), p_val=float("nan"))

    pS = Sd_tot / S_tot
    pN = Nd_tot / N_tot
    dS = jc_correct(pS)
    dN = jc_correct(pN)
    omega = (dN / dS) if (dS and dS > 0 and not math.isnan(dS) and not math.isnan(dN)) else float("nan")

    # Approximate variance of dN and dS (Nei & Kumar 2000) for Z-test of H0: dN = dS
    var_dS = (pS * (1.0 - pS)) / (S_tot * (1.0 - (4.0 / 3.0) * pS) ** 2) if (0 < pS < 0.74) else 0.0
    var_dN = (pN * (1.0 - pN)) / (N_tot * (1.0 - (4.0 / 3.0) * pN) ** 2) if (0 < pN < 0.74) else 0.0
    denom = math.sqrt(var_dN + var_dS)
    if denom > 0 and not math.isnan(dN) and not math.isnan(dS):
        z_stat = (dN - dS) / denom
        p_val = 2.0 * (1.0 - stats.norm.cdf(abs(z_stat)))
    else:
        z_stat = 0.0
        p_val = 1.0

    return dict(
        codons=codons_compared, S=S_tot, N=N_tot, Sd=Sd_tot, Nd=Nd_tot,
        dS=dS, dN=dN, omega=omega, z_stat=z_stat, p_val=p_val
    )


def run_iqtree_codon_model(fasta_path: Path, prefix: str, threads: int = 1):
    """
    Estimate ML omega (dN/dS) and kappa under GY+F3X4 in IQ-TREE2 cleanly without
    numerical instability:
      1. Deduplicate identical codon sequences (identical tips add zero phylogenetic
         information for omega and cause zero-length-branch numerical assertions in
         IQ-TREE2 codon tree search).
      2. Infer a fast nucleotide ML topology first (HKY+F), then optimize GY+F3X4
         codon parameters on that fixed tree (-te) with 1 thread.
    """
    unique_recs = []
    seen_seqs = set()
    for rec in SeqIO.parse(fasta_path, "fasta"):
        s = str(rec.seq).upper()
        if s not in seen_seqs:
            seen_seqs.add(s)
            unique_recs.append(rec)

    if len(unique_recs) < 3:
        return dict(omega_ML=float("nan"), kappa=float("nan"), logL=float("nan"), tree_length=float("nan"), n_unique=len(unique_recs), returncode=0)

    dedup_fa = Path(f"{prefix}_dedup.fasta")
    SeqIO.write(unique_recs, dedup_fa, "fasta")

    # Step 1: Fast nucleotide tree (always stable)
    nt_prefix = f"{prefix}_nt"
    nt_cmd = [
        "iqtree2", "-s", str(dedup_fa),
        "-m", "HKY+F", "--prefix", nt_prefix,
        "-redo", "-T", "1", "--quiet"
    ]
    r_nt = subprocess.run(nt_cmd, capture_output=True, text=True)
    nt_tree = Path(f"{nt_prefix}.treefile")

    # Step 2: Optimize GY+F3X4 codon model on the fixed topology (no tree-search SIGABRT)
    cmd = [
        "iqtree2", "-s", str(dedup_fa),
        "-st", "CODON", "-m", "GY+F3X4",
        "--prefix", prefix, "-redo", "-T", "1", "--quiet"
    ]
    if r_nt.returncode == 0 and nt_tree.exists():
        cmd.extend(["-te", str(nt_tree)])

    res = subprocess.run(cmd, capture_output=True, text=True)
    log_path = Path(f"{prefix}.log")
    iq_path = Path(f"{prefix}.iqtree")
    omega = kappa = logl = tree_len = float("nan")
    if log_path.exists():
        txt = log_path.read_text()
        m = re.search(r"Nonsynonymous/synonymous ratio \(omega\):\s+([0-9.eE+-]+)", txt)
        if m:
            omega = float(m.group(1))
        m = re.search(r"Transition/transversion ratio \(kappa\):\s+([0-9.eE+-]+)", txt)
        if m:
            kappa = float(m.group(1))
        m = re.search(r"Optimal log-likelihood:\s+([0-9.eE+-]+)", txt)
        if m:
            logl = float(m.group(1))
    if iq_path.exists():
        txt2 = iq_path.read_text()
        m = re.search(r"Total tree length \(sum of branch lengths\):\s+([0-9.eE+-]+)", txt2)
        if m:
            tree_len = float(m.group(1))
    return dict(omega_ML=omega, kappa=kappa, logL=logl, tree_length=tree_len, n_unique=len(unique_recs), returncode=res.returncode)


def load_domains_tsv(domains_tsv: Path | None, ref_aa_len: int):
    """Load major functional domains (1-based inclusive AA coords) from optional TSV."""
    if domains_tsv and domains_tsv.exists():
        doms = []
        fallback = []
        with open(domains_tsv, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                lvl = (row.get("level") or "domain").strip().lower()
                s = max(1, int(row["aa_start"]))
                e = min(ref_aa_len, int(row["aa_end"]))
                if s > e:
                    continue
                entry = (row["name"].strip(), s, e)
                if lvl == "domain":
                    doms.append(entry)
                elif lvl == "subdomain":
                    fallback.append(entry)
        if doms:
            return doms
        if fallback:
            return fallback
    return [(f"Full CDS (aa 1-{ref_aa_len})", 1, ref_aa_len)]


def compute_domain_and_site_profiles(
    seqs: dict,
    potato_ids: list,
    ref_id: str,
    outgroup_id: str,
    domains_list: list,
    win_size: int = 0,
    step: int = 0,
):
    """Compute per-codon variability across all potatoes and sliding-window dN/dS using ungapped ref coordinates."""
    ref_seq = seqs[ref_id]
    n_msa_codons = len(ref_seq) // 3
    ref_cols = [c for c in range(n_msa_codons) if ref_seq[c * 3 : c * 3 + 3] != "---"]
    ref_aa_len = len(ref_cols)
    has_outgroup = bool(outgroup_id and outgroup_id in seqs)

    def get_domain(ref_aa_pos: int) -> str:
        for dname, s_aa, e_aa in domains_list:
            if s_aa <= ref_aa_pos <= e_aa:
                return dname
        return "Other"

    site_rows = []
    cur_ref_pos = 0
    for c_idx in range(n_msa_codons):
        start = c_idx * 3
        ref_codon = ref_seq[start : start + 3]
        is_ins = ref_codon == "---"
        if not is_ins:
            cur_ref_pos += 1
        ref_pos_use = max(1, cur_ref_pos)
        ref_aa = CODON_AA.get(ref_codon, "-")

        codons = [seqs[s][start : start + 3] for s in potato_ids if seqs[s][start : start + 3] in S_SITES]
        uniq_codons = sorted(set(codons))
        uniq_aas = sorted({CODON_AA[c] for c in uniq_codons})

        syn_alleles = max(0, len(uniq_codons) - len(uniq_aas))
        nonsyn_alleles = max(0, len(uniq_aas) - 1)

        pair_sd = []
        pair_nd = []
        for a, b in combinations(codons, 2):
            sd, nd = ng86_codon_diffs(a, b)
            pair_sd.append(sd)
            pair_nd.append(nd)
        mean_sd = float(np.mean(pair_sd)) if pair_sd else 0.0
        mean_nd = float(np.mean(pair_nd)) if pair_nd else 0.0

        out_c = seqs[outgroup_id][start : start + 3] if has_outgroup else "---"
        if out_c in S_SITES and ref_codon in S_SITES:
            out_sd, out_nd = ng86_codon_diffs(ref_codon, out_c)
        else:
            out_sd, out_nd = 0.0, 0.0

        site_rows.append(dict(
            codon_pos=ref_pos_use,
            msa_codon_pos=c_idx + 1,
            is_ref_insertion=is_ins,
            domain=get_domain(ref_pos_use),
            ref_codon=ref_codon,
            ref_aa=ref_aa,
            unique_codons=",".join(uniq_codons),
            unique_aas=",".join(uniq_aas),
            is_polymorphic_potato=(len(uniq_codons) > 1),
            syn_alleles=syn_alleles,
            nonsyn_alleles=nonsyn_alleles,
            mean_pair_sd=round(mean_sd, 5),
            mean_pair_nd=round(mean_nd, 5),
            outgroup_sd=round(out_sd, 3),
            outgroup_nd=round(out_nd, 3),
        ))

    # Sliding window over ungapped reference codons (adaptive if win_size/step <= 0)
    if win_size <= 0:
        win_size = max(12, min(30, round(ref_aa_len * 0.08)))
    if win_size > ref_aa_len:
        win_size = max(3, ref_aa_len)
    if step <= 0:
        step = max(2, round(win_size / 6))

    uniq_pot_seqs = list(dict.fromkeys(seqs[s] for s in potato_ids))

    def slice_by_cols(seq_str: str, cols: list[int]) -> str:
        return "".join(seq_str[c * 3 : c * 3 + 3] for c in cols)

    win_rows = []
    for w_start in range(0, ref_aa_len - win_size + 1, step):
        w_end = w_start + win_size
        cols = ref_cols[w_start:w_end]
        ref_slice = slice_by_cols(ref_seq, cols)
        st_out = (
            pairwise_ng86(ref_slice, slice_by_cols(seqs[outgroup_id], cols))
            if has_outgroup
            else dict(dN=float("nan"), dS=float("nan"), omega=float("nan"))
        )
        pot_dNs, pot_dSs = [], []
        win_uniq = list(dict.fromkeys(slice_by_cols(sq, cols) for sq in uniq_pot_seqs))
        for a_seq, b_seq in combinations(win_uniq, 2):
            res = pairwise_ng86(a_seq, b_seq)
            if not math.isnan(res["dN"]) and not math.isnan(res["dS"]):
                pot_dNs.append(res["dN"])
                pot_dSs.append(res["dS"])
        mean_pot_dN = float(np.mean(pot_dNs)) if pot_dNs else 0.0
        mean_pot_dS = float(np.mean(pot_dSs)) if pot_dSs else 0.0
        pot_omega = (mean_pot_dN / mean_pot_dS) if mean_pot_dS > 1e-6 else float("nan")

        win_rows.append(dict(
            window_center_aa=(w_start + 1 + w_end) / 2.0,
            aa_start=w_start + 1,
            aa_end=w_end,
            outgroup_dN=st_out["dN"],
            outgroup_dS=st_out["dS"],
            outgroup_omega=st_out["omega"],
            potato_mean_dN=mean_pot_dN,
            potato_mean_dS=mean_pot_dS,
            potato_omega=pot_omega,
        ))

    # Domain-level NG86 summary using exact ungapped reference codon coordinates
    domain_summary = []
    for dname, s_aa, e_aa in domains_list:
        cols = ref_cols[s_aa - 1 : min(e_aa, ref_aa_len)]
        if not cols:
            continue
        ref_dom = slice_by_cols(ref_seq, cols)
        vs_out = (
            pairwise_ng86(ref_dom, slice_by_cols(seqs[outgroup_id], cols))
            if has_outgroup
            else dict(dN=float("nan"), dS=float("nan"), omega=float("nan"), z_stat=float("nan"), p_val=float("nan"))
        )
        dom_uniq = list(dict.fromkeys(slice_by_cols(sq, cols) for sq in uniq_pot_seqs))
        p_dN, p_dS = [], []
        for a_seq, b_seq in combinations(dom_uniq, 2):
            r = pairwise_ng86(a_seq, b_seq)
            if not math.isnan(r["dN"]) and not math.isnan(r["dS"]):
                p_dN.append(r["dN"])
                p_dS.append(r["dS"])
        m_dn = float(np.mean(p_dN)) if p_dN else 0.0
        m_ds = float(np.mean(p_dS)) if p_dS else 0.0
        m_om = m_dn / m_ds if m_ds > 1e-6 else float("nan")
        domain_summary.append(dict(
            domain=f"{dname} (aa {s_aa}-{min(e_aa, ref_aa_len)})",
            aa_range=f"{s_aa}-{min(e_aa, ref_aa_len)}",
            petota_mean_dN=round(m_dn, 5),
            petota_mean_dS=round(m_ds, 5),
            petota_omega=round(m_om, 4) if not math.isnan(m_om) else "NA",
            vs_tomato_dN=round(vs_out["dN"], 5) if not math.isnan(vs_out["dN"]) else "NA",
            vs_tomato_dS=round(vs_out["dS"], 5) if not math.isnan(vs_out["dS"]) else "NA",
            vs_tomato_omega=round(vs_out["omega"], 4) if not math.isnan(vs_out["omega"]) else "NA",
            vs_tomato_z=round(vs_out["z_stat"], 3) if not math.isnan(vs_out["z_stat"]) else "NA",
            vs_tomato_p=f"{vs_out['p_val']:.4g}" if not math.isnan(vs_out["p_val"]) else "NA",
        ))

    return site_rows, win_rows, domain_summary


def plot_selection_figure(ml_summary, pair_rows, win_rows, site_rows, domain_summary, out_png: Path, out_svg: Path):
    fig = plt.figure(figsize=(16.0, 11.2), dpi=240)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.22], hspace=0.36, wspace=0.24)

    # Panel A: ML Codon Model omega (GY+F3X4) across evolutionary subsets
    ax1 = fig.add_subplot(gs[0, 0])
    labels = [r["subset"] for r in ml_summary]
    omegas = [r["omega_ML"] for r in ml_summary]
    n_seqs = [r["n_seqs"] for r in ml_summary]
    colors = ["#2b5c8f", "#1b9e77", "#d95f02", "#7570b3", "#e7298a"][: len(labels)]
    ax1.axhspan(0, 1.0, color="#edf7f6", alpha=0.45, zorder=0)
    bars = ax1.bar(range(len(labels)), omegas, color=colors, edgecolor="black", linewidth=0.9, width=0.56, zorder=3)
    ax1.axhline(1.0, color="#c0392b", linestyle="--", linewidth=1.3, label="Neutralidad (ω = 1.0)", zorder=4)
    for b, w, ns in zip(bars, omegas, n_seqs):
        if not math.isnan(w):
            ax1.text(
                b.get_x() + b.get_width() / 2.0, w + 0.025,
                f"ω={w:.3f}\n(n={ns})", ha="center", va="bottom",
                fontsize=8.3, fontweight="bold", color="#1a252f"
            )
    ax1.set_xticks(range(len(labels)))
    ax1.set_xticklabels(labels, rotation=16, ha="right", fontsize=8.6)
    ax1.set_ylim(0, max(1.18, max([w for w in omegas if not math.isnan(w)] + [1.0]) * 1.25))
    ax1.set_ylabel("Ratio ω = dN / dS (ML GY+F3X4)", fontsize=10)
    ax1.set_title("A. Presión Selectiva ML por Subconjunto Evolutivo", fontsize=11.8, fontweight="bold", pad=8)
    ax1.legend(loc="upper right", fontsize=8.5, frameon=True, facecolor="white", framealpha=0.92)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Pairwise dN vs dS scatter colored by comparison category
    ax2 = fig.add_subplot(gs[0, 1])
    cat_colors = {
        "Cultivated vs Cultivated": "#1b9e77",
        "Wild vs Cultivated": "#d95f02",
        "Wild vs Wild": "#7570b3",
        "Potato vs Tomato (Outgroup)": "#e7298a",
    }
    by_cat = defaultdict(list)
    for r in pair_rows:
        if not math.isnan(r["dN"]) and not math.isnan(r["dS"]):
            by_cat[r["category"]].append((r["dS"], r["dN"]))

    max_val = 0.02
    draw_order = ["Cultivated vs Cultivated", "Wild vs Cultivated", "Wild vs Wild", "Potato vs Tomato (Outgroup)"]
    for cat in draw_order:
        pts = by_cat.get(cat, [])
        if not pts:
            continue
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        max_val = max(max_val, max(xs + ys))
        ax2.scatter(xs, ys, label=f"{cat} (n={len(pts):,})", color=cat_colors.get(cat, "#444"),
                    s=36, alpha=0.78, edgecolor="black", linewidth=0.35, zorder=3)

    lim = max_val * 1.12
    ylim_b = lim * 0.85
    ax2.plot([0, lim], [0, lim], color="#c0392b", linestyle="--", linewidth=1.3, label="Neutralidad (dN = dS)", zorder=4)
    ax2.fill_between([0, lim], [0, 0], [0, lim], color="#e8f6f3", alpha=0.38, zorder=0)
    # Clean, guaranteed non-overlapping regime callouts
    ax2.text(
        lim * 0.64, ylim_b * 0.42, "Selección Purificadora\n(dN < dS)",
        fontsize=9.0, color="#145a32", fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#145a32", lw=0.7, alpha=0.88), zorder=5
    )
    ax2.text(
        lim * 0.16, ylim_b * 0.46, "Selección Positiva\n(dN > dS)",
        fontsize=8.8, color="#922b21", fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#922b21", lw=0.7, alpha=0.88), zorder=5
    )
    ax2.set_xlim(-0.006, lim)
    ax2.set_ylim(-0.006, ylim_b)
    ax2.set_xlabel("Sustituciones sinónimas por sitio (dS, NG86-JC)", fontsize=10)
    ax2.set_ylabel("Sustituciones no sinónimas por sitio (dN, NG86-JC)", fontsize=10)
    ax2.set_title("B. Divergencia Pareada dN vs. dS (Nei-Gojobori)", fontsize=11.8, fontweight="bold", pad=8)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.94)
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Panel C: Sliding-window dN, dS, and domain architecture across GAME9 (aa 1-222)
    ax3 = fig.add_subplot(gs[1, :])
    ax3.axvspan(1, 82, color="#f9f5eb", alpha=0.75, label="Región N-terminal Ácida (aa 1–82)")
    ax3.axvspan(83, 147, color="#d4e6f1", alpha=0.80, label="Dominio Conservado AP2/ERF (aa 83–147)")
    ax3.axvspan(148, 222, color="#f5eef8", alpha=0.75, label="Cola Poly-Ser / C-terminal (aa 148–222)")

    xs = [w["window_center_aa"] for w in win_rows]
    dn_pot = [w["potato_mean_dN"] for w in win_rows]
    ds_pot = [w["potato_mean_dS"] for w in win_rows]
    om_out = [w["outgroup_omega"] if not math.isnan(w["outgroup_omega"]) else 0.0 for w in win_rows]

    ax3.plot(xs, ds_pot, color="#1f77b4", linewidth=2.2, label="dS promedio en Papa (ventana 18 codones)", zorder=4)
    ax3.plot(xs, dn_pot, color="#d62728", linewidth=2.2, label="dN promedio en Papa (ventana 18 codones)", zorder=4)

    ns_sites = [s["codon_pos"] for s in site_rows if s["nonsyn_alleles"] > 0]
    syn_sites = [s["codon_pos"] for s in site_rows if s["syn_alleles"] > 0 and s["nonsyn_alleles"] == 0]
    data_peak = max(max(ds_pot + dn_pot), 0.04)
    ymax = data_peak * 1.44
    ax3.scatter(ns_sites, [ymax * 0.80] * len(ns_sites), marker="v", color="#c0392b", s=40, zorder=5,
                label=f"Sitios polimórficos no sinónimos en papa (n={len(ns_sites)})")
    ax3.scatter(syn_sites, [ymax * 0.74] * len(syn_sites), marker="o", color="#2980b9", s=24, zorder=5,
                label=f"Sitios polimórficos solo sinónimos (n={len(syn_sites)})")

    # Floating domain omega badges cleanly in the top header strip (above all dots & peaks)
    dom_om = [d["petota_omega"] for d in domain_summary] if len(domain_summary) >= 3 else ["NA", "NA", "NA"]
    dom_boxes = [
        (41.5, f"N-terminal Ácida (aa 1–82)\nω_Petota = {dom_om[0]}", "#7d6608", "#fcf3cf"),
        (115.0, f"Dominio AP2/ERF ADN (aa 83–147)\nω_Petota = {dom_om[1]} (Ultraconservado)", "#1b4f72", "#d6eaf8"),
        (185.0, f"Cola Poly-Ser / C-term (aa 148–222)\nω_Petota = {dom_om[2]}", "#512e5f", "#ebdef0"),
    ]
    for dx, dtxt, dec, dfc in dom_boxes:
        ax3.text(
            dx, ymax * 0.925, dtxt, fontsize=8.4, fontweight="bold", color=dec,
            ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.26", fc=dfc, ec=dec, lw=0.85, alpha=0.95), zorder=6
        )

    ax3_r = ax3.twinx()
    ax3_r.plot(xs, om_out, color="#2c3e50", linestyle=":", linewidth=1.6, alpha=0.85, label="ω ventana (DM1-3 vs Tomate JRE4)", zorder=3)
    ax3_r.axhline(1.0, color="#7f8c8d", linestyle="--", linewidth=0.9, alpha=0.6)
    ax3_r.set_ylabel("ω = dN/dS (Papa vs. Tomate)", fontsize=9.5, color="#2c3e50")
    ax3_r.set_ylim(0, max(1.25, max(om_out) * 1.38))

    ax3.set_xlim(1, 222)
    ax3.set_ylim(0, ymax)
    ax3.set_xlabel("Posición del codón / aminoácido en StGAME9 (222 aa)", fontsize=10)
    ax3.set_ylabel("Divergencia media en Solanum sect. Petota (dN, dS)", fontsize=10)
    ax3.set_title("C. Perfil de Selección por Ventana Deslizante y Dominios Funcionales de GAME9", fontsize=11.8, fontweight="bold", pad=8)
    ax3.grid(True, linestyle=":", alpha=0.45)

    h1, lab1 = ax3.get_legend_handles_labels()
    h2, lab2 = ax3_r.get_legend_handles_labels()
    ax3.legend(h1 + h2, lab1 + lab2, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize=8.2, frameon=True, facecolor="white")

    fig.suptitle("Análisis de Presión Selectiva (dN/dS / ω) del Gen Ortólogo GAME9 en Solanum sect. Petota", fontsize=14.2, fontweight="bold", y=0.985)
    fig.savefig(out_png, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="dN/dS & ML codon selection analysis for any potato gene.")
    ap.add_argument("--cohort-csv", required=True)
    ap.add_argument("--codon-aln", required=True)
    ap.add_argument("--gene-name", default="GAME9")
    ap.add_argument("--domains-tsv", default="", help="Optional TSV defining functional domains (name, aa_start, aa_end, level)")
    ap.add_argument("--outgroup-id", default="SlJRE4_Outgroup_Tomato")
    ap.add_argument("--ref-id", default="StGAME9_Ref_DM_PER")
    ap.add_argument("--window-codons", type=int, default=0, help="Sliding window width in codons (0=auto)")
    ap.add_argument("--step-codons", type=int, default=0, help="Sliding window step in codons (0=auto)")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--out-prefix", default="GAME9_selection")
    ap.add_argument("--skip-plots", action="store_true", help="Skip matplotlib figure generation (handled downstream in R)")
    args = ap.parse_args()

    # Load broad_class metadata
    broad_class = {
        args.ref_id: "Cultivated_Andean",
        args.outgroup_id: "Outgroup",
    }
    with open(args.cohort_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            broad_class[row["sample_id"]] = row.get("broad_class", "Cultivated_Global")

    seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(args.codon_aln, "fasta")}
    if args.ref_id not in seqs:
        raise SystemExit(f"[ERROR] Reference ID '{args.ref_id}' not found in {args.codon_aln}")
    all_ids = list(seqs.keys())
    potato_ids = [s for s in all_ids if s != args.outgroup_id]
    wild_ids = [s for s in potato_ids if broad_class.get(s) == "Wild"]
    cult_ids = [s for s in potato_ids if broad_class.get(s, "").startswith("Cultivated")]
    andean_ids = [s for s in potato_ids if broad_class.get(s) == "Cultivated_Andean"]
    global_ids = [s for s in potato_ids if broad_class.get(s) == "Cultivated_Global"]

    ref_aa_len = len([c for c in range(len(seqs[args.ref_id]) // 3) if seqs[args.ref_id][c * 3 : c * 3 + 3] != "---"])
    dom_path = Path(args.domains_tsv) if args.domains_tsv else None
    domains_list = load_domains_tsv(dom_path, ref_aa_len)

    # 1. ML Codon Models (IQ-TREE2 GY+F3X4) on evolutionary subsets
    subsets = [
        ("Todos (Papa + Tomate)", all_ids),
        ("Sección Petota (Todas Papas)", potato_ids),
        ("Papas Silvestres + Ref", list(dict.fromkeys(wild_ids + [args.ref_id]))),
        ("Papas Cultivadas (Todas)", cult_ids),
        ("Cultivares Globales (EU/NA/AS)", global_ids),
    ]
    ml_summary = []
    for idx, (label, id_list) in enumerate(subsets):
        if len(id_list) < 3:
            continue
        sub_fa = Path(f"_subset_{idx}.fasta")
        with open(sub_fa, "w") as out:
            for sid in id_list:
                out.write(f">{sid}\n{seqs[sid]}\n")
        res = run_iqtree_codon_model(sub_fa, f"_iqcodon_{idx}", threads=args.threads)
        # Interpretation
        w = res["omega_ML"]
        if math.isnan(w):
            regime = "Indeterminado"
        elif w < 0.35:
            regime = "Fuerte selección purificadora (ω << 1)"
        elif w < 0.85:
            regime = "Selección purificadora moderada (ω < 1)"
        elif w <= 1.15:
            regime = "Evolución cercana a neutralidad (ω ≈ 1)"
        else:
            regime = "Selección diversificadora / positiva (ω > 1)"

        ml_summary.append(dict(
            subset=label,
            n_seqs=len(id_list),
            model="GY+F3X4",
            omega_ML=round(w, 4) if not math.isnan(w) else float("nan"),
            kappa=round(res["kappa"], 4) if not math.isnan(res["kappa"]) else float("nan"),
            logL=round(res["logL"], 3) if not math.isnan(res["logL"]) else float("nan"),
            tree_length=round(res["tree_length"], 4) if not math.isnan(res["tree_length"]) else float("nan"),
            regime=regime,
        ))

    with open(f"{args.out_prefix}_ML_codon_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["subset", "n_seqs", "model", "omega_ML", "kappa", "logL", "tree_length", "regime"], delimiter="\t")
        w.writeheader()
        w.writerows(ml_summary)

    # 2. Pairwise Nei-Gojobori (1986) + JC correction (memoized by unique sequence pair for speed on 90+ genomes)
    pair_rows = []
    ng_cache = {}
    for s1, s2 in combinations(all_ids, 2):
        c1, c2 = broad_class.get(s1, "Other"), broad_class.get(s2, "Other")
        if "Outgroup" in (c1, c2):
            cat = "Potato vs Tomato (Outgroup)"
        elif c1 == "Wild" and c2 == "Wild":
            cat = "Wild vs Wild"
        elif "Wild" in (c1, c2):
            cat = "Wild vs Cultivated"
        else:
            cat = "Cultivated vs Cultivated"

        seq_a, seq_b = seqs[s1], seqs[s2]
        ckey = (seq_a, seq_b) if seq_a <= seq_b else (seq_b, seq_a)
        if ckey not in ng_cache:
            ng_cache[ckey] = pairwise_ng86(seq_a, seq_b)
        r = ng_cache[ckey]
        pair_rows.append(dict(
            seq1=s1, class1=c1, seq2=s2, class2=c2, category=cat,
            codons=r["codons"], Sd=round(r["Sd"], 3), Nd=round(r["Nd"], 3),
            dS=round(r["dS"], 5) if not math.isnan(r["dS"]) else float("nan"),
            dN=round(r["dN"], 5) if not math.isnan(r["dN"]) else float("nan"),
            omega=round(r["omega"], 4) if not math.isnan(r["omega"]) else float("nan"),
            z_stat=round(r["z_stat"], 3) if not math.isnan(r["z_stat"]) else float("nan"),
            p_value=f"{r['p_val']:.4g}" if not math.isnan(r["p_val"]) else "NA",
        ))

    with open(f"{args.out_prefix}_pairwise_dNdS.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["seq1", "class1", "seq2", "class2", "category", "codons", "Sd", "Nd", "dS", "dN", "omega", "z_stat", "p_value"], delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

    # 3. Domain & per-codon profiles
    site_rows, win_rows, domain_summary = compute_domain_and_site_profiles(
        seqs, potato_ids, args.ref_id, args.outgroup_id,
        domains_list, win_size=args.window_codons, step=args.step_codons,
    )

    with open(f"{args.out_prefix}_domain_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["domain", "aa_range", "petota_mean_dN", "petota_mean_dS", "petota_omega", "vs_tomato_dN", "vs_tomato_dS", "vs_tomato_omega", "vs_tomato_z", "vs_tomato_p"], delimiter="\t")
        w.writeheader()
        w.writerows(domain_summary)

    with open(f"{args.out_prefix}_site_profile.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["codon_pos", "msa_codon_pos", "is_ref_insertion", "domain", "ref_codon", "ref_aa", "unique_codons", "unique_aas", "is_polymorphic_potato", "syn_alleles", "nonsyn_alleles", "mean_pair_sd", "mean_pair_nd", "outgroup_sd", "outgroup_nd"], delimiter="\t")
        w.writeheader()
        w.writerows(site_rows)

    if not args.skip_plots:
        plot_selection_figure(
            ml_summary, pair_rows, win_rows, site_rows, domain_summary,
            Path(f"{args.out_prefix}_profile.png"),
            Path(f"{args.out_prefix}_profile.svg"),
        )
    print("[OK] Selection pressure analysis completed.")


if __name__ == "__main__":
    main()
