#!/usr/bin/env python3
"""
Generate Publication-Ready Phylogeographic & Phylogenetic Analysis outputs for GAME9
(scales cleanly from 5 to 350+ genomes):
  1. Assign CDS haplotypes (sorted numerically by frequency: Hap_01 = most frequent)
     and compute pairwise nucleotide / amino-acid divergence relative to DM1-3 reference.
  2. Render publication-ready static figure (PNG/SVG) pairing:
       - Panel A: Rooted ML phylogeny (clean color-coded macro-region tip markers +
         major clade & haplotype annotations when n > 80 so zero labels overlap).
       - Panel B: Global geographic scatter with dynamic active-region callouts,
         numerically ordered Top-10 haplotypes, and subtle anti-overlap jitter.
       - Panel C: Stacked haplotype composition bar chart across non-empty macro-regions
         (Top 10 haplotypes + grouped minor/singleton slices + sample count totals).
  3. Generate an interactive Plotly HTML geographic distribution map.
  4. Write a consolidated TSV summary table.
"""

import argparse
import csv
import math
from collections import defaultdict, Counter
from pathlib import Path
from Bio import Phylo, SeqIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import plotly.graph_objects as go


PALETTE = [
    "#1b9e77", "#d95f02", "#7570b3", "#e7298a",
    "#66a61e", "#e6ab02", "#a6761d", "#1f78b4",
    "#e31a1c", "#6a3d9a", "#33a02c", "#ff7f00",
    "#b15928", "#fb9a99", "#cab2d6", "#fdbf6f",
]

REGION_COLORS = {
    "Wild (Americas)": "#2ca02c",
    "South America (Andes/Chile)": "#9467bd",
    "Europe (West & Central)": "#1f77b4",
    "Europe (Eastern / Russia)": "#17becf",
    "North America": "#ff7f0e",
    "Asia (East & South)": "#d62728",
    "Mesoamerica": "#8c564b",
}


def hap_sort_key(h: str):
    try:
        return int(h.split("_")[1])
    except Exception:
        return 999999


def map_macro_region(m: dict) -> str:
    if m.get("broad_class") == "Wild":
        return "Wild (Americas)"
    reg = m.get("region", "")
    ctry = m.get("country", "")
    if "Mesoamerica" in reg or ctry == "Mexico":
        return "Mesoamerica"
    if "South America" in reg or "Andes" in reg or "Chile" in reg or ctry in {"Peru", "Bolivia", "Colombia", "Ecuador", "Chile", "Argentina", "Uruguay"}:
        return "South America (Andes/Chile)"
    if "Eastern" in reg or ctry in {"Russia", "Hungary"}:
        return "Europe (Eastern / Russia)"
    if "Europe" in reg:
        return "Europe (West & Central)"
    if "North America" in reg or ctry in {"United States", "Canada"}:
        return "North America"
    if "Asia" in reg or ctry in {"China", "India", "Bangladesh", "Japan", "South Korea"}:
        return "Asia (East & South)"
    return "Europe (West & Central)"


def load_metadata(cohort_csv: Path, ref_id: str, ref_accession: str = "DM1-3_Reference"):
    meta = {}
    with open(cohort_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            m = {
                "sample_id": row["sample_id"],
                "species": row["species"],
                "cultivar": row["cultivar_or_line"],
                "group": row["group"],
                "broad_class": row.get("broad_class", "Cultivated_Global"),
                "accession": row["assembly_accession"],
                "region": row["region"],
                "country": row["country"],
                "lat": float(row["latitude"]),
                "lon": float(row["longitude"]),
            }
            m["macro_region"] = map_macro_region(m)
            meta[row["sample_id"]] = m
    if ref_id not in meta:
        ref_m = {
            "sample_id": ref_id,
            "species": "Solanum tuberosum Group Phureja",
            "cultivar": "DM1-3 516 R44 (Ref)",
            "group": "Reference Andean Diploid",
            "broad_class": "Cultivated_Andean",
            "accession": ref_accession,
            "region": "South America (Andes)",
            "country": "Peru",
            "lat": -12.0464,
            "lon": -75.2040,
        }
        ref_m["macro_region"] = map_macro_region(ref_m)
        meta[ref_id] = ref_m
    return meta


def load_ortholog_metrics(metrics_files):
    metrics = {}
    for mf in metrics_files:
        with open(mf, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                metrics[row["sample_id"]] = row
    return metrics


def analyze_haplotypes_and_snps(
    codon_aln_path: Path,
    pep_aln_path: Path,
    outgroup_id: str,
    ref_id: str,
    haplotypes_tsv: Path | None = None,
):
    codon_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(codon_aln_path, "fasta")}
    pep_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(pep_aln_path, "fasta")}

    potato_ids = [sid for sid in codon_seqs if sid != outgroup_id]
    if ref_id not in codon_seqs:
        raise SystemExit(f"[ERROR] Reference ID '{ref_id}' not found in {codon_aln_path}")
    ref_nt = codon_seqs[ref_id]
    ref_aa = pep_seqs[ref_id]

    hap_groups = defaultdict(list)
    sample_hap = {}
    if haplotypes_tsv and haplotypes_tsv.exists():
        # Reuse canonical haplotype IDs generated by haplotype_network.py
        with open(haplotypes_tsv, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                hid = row["haplotype"]
                for sid in row["sample_ids"].split(","):
                    sid = sid.strip()
                    if sid in codon_seqs and sid != outgroup_id:
                        sample_hap[sid] = hid
                        hap_groups[hid].append(sid)
    if len(sample_hap) < len(potato_ids):
        # Deterministic fallback matching haplotype_network.py: (-count, first_sorted_sample_id)
        seq_to_samples = defaultdict(list)
        for sid in sorted(potato_ids):
            seq_to_samples[codon_seqs[sid]].append(sid)
        ordered = sorted(seq_to_samples.items(), key=lambda kv: (-len(kv[1]), kv[1][0]))
        hap_groups = defaultdict(list)
        sample_hap = {}
        for idx, (_, members) in enumerate(ordered):
            hid = f"Hap_{idx + 1:02d}"
            for sid in members:
                sample_hap[sid] = hid
                hap_groups[hid].append(sid)

    var_stats = {}
    polymorphic_positions = []
    for pos in range(len(ref_nt)):
        col_bases = {codon_seqs[sid][pos] for sid in potato_ids if codon_seqs[sid][pos] in ("A", "C", "G", "T")}
        col_gaps = any(codon_seqs[sid][pos] == "-" for sid in potato_ids)
        if len(col_bases) > 1 or col_gaps:
            polymorphic_positions.append(pos + 1)

    for sid in potato_ids:
        s_nt = codon_seqs[sid]
        s_aa = pep_seqs[sid]
        ungapped_nt_len = len(s_nt.replace("-", ""))
        ungapped_aa_len = len(s_aa.replace("-", ""))
        snps = sum(1 for a, b in zip(ref_nt, s_nt) if a != b and a not in ("-", "N") and b not in ("-", "N"))
        gap_cols = sum(1 for a, b in zip(ref_nt, s_nt) if (a == "-") != (b == "-"))
        aa_subs = sum(1 for a, b in zip(ref_aa, s_aa) if a != b and a not in ("-", "X") and b not in ("-", "X"))
        aa_indels = sum(1 for a, b in zip(ref_aa, s_aa) if (a == "-") != (b == "-"))
        denom = max(1, sum(1 for a, b in zip(ref_nt, s_nt) if a not in ("-", "N") and b not in ("-", "N")))
        pident_vs_ref = 100.0 * sum(1 for a, b in zip(ref_nt, s_nt) if a == b and a not in ("-", "N")) / denom
        var_stats[sid] = {
            "haplotype": sample_hap[sid],
            "snps_vs_DM": snps,
            "indel_nt_vs_DM": gap_cols,
            "nonsyn_aa_vs_DM": aa_subs,
            "indel_aa_vs_DM": aa_indels,
            "nt_identity_vs_DM": round(pident_vs_ref, 2),
            "aligned_cds_bp": ungapped_nt_len + 3,
            "aligned_pep_aa": ungapped_aa_len,
        }

    return var_stats, hap_groups, polymorphic_positions


def plot_phylo_and_world_panel(tree_file: Path, meta: dict, var_stats: dict, hap_groups: dict, outgroup_id: str, out_png: Path, out_svg: Path, ref_id: str = "StGAME9_Ref_DM_PER", gene_name: str = "GAME9"):
    tree = Phylo.read(str(tree_file), "newick")
    if any(t.name == outgroup_id for t in tree.get_terminals()):
        tree.root_with_outgroup(outgroup_id)
    tree.ladderize()

    unique_haps = sorted(hap_groups.keys(), key=hap_sort_key)
    top10_haps = unique_haps[:10]
    hap_color = {h: PALETTE[i % len(PALETTE)] for i, h in enumerate(top10_haps)}
    for h in unique_haps[10:]:
        hap_color[h] = "#95a5a6" if len(hap_groups[h]) >= 2 else "#cfd8dc"

    terminals = list(tree.get_terminals())
    n_tips = len(terminals)
    compact_tree = n_tips > 80
    fig_h = 14.5 if compact_tree else max(10.0, min(22.0, n_tips * 0.28))

    fig = plt.figure(figsize=(19.5, fig_h), dpi=220)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.18], height_ratios=[1.15, 1.0], wspace=0.20, hspace=0.28)

    # =========================================================================
    # Panel A: Rooted ML Phylogeny (clean marker-coded + non-overlapping clades)
    # =========================================================================
    ax_tree = fig.add_subplot(gs[:, 0])

    if not compact_tree:
        label_map = {}
        for clade in terminals:
            sid = clade.name
            if sid == outgroup_id:
                label_map[sid] = f"{outgroup_id} (Outgroup)"
            elif sid in meta:
                m = meta[sid]
                hap = var_stats[sid]["haplotype"]
                snps = var_stats[sid]["snps_vs_DM"]
                tag = "WILD" if m["broad_class"] == "Wild" else m["country"]
                label_map[sid] = f"{m['cultivar'][:22]} [{tag}] | {hap} ({snps} SNPs)"
            else:
                label_map[sid] = sid
        plt.rcParams["font.size"] = 8.2
        Phylo.draw(
            tree, axes=ax_tree, do_show=False,
            label_func=lambda c: label_map.get(c.name, "") if c.is_terminal() else "",
            branch_labels=lambda c: f"{c.confidence:.0f}" if (c.confidence and c.confidence >= 70) else "",
        )
        plt.rcParams["font.size"] = 10.0
        xmin, xmax = ax_tree.get_xlim()
        ax_tree.set_xlim(xmin, xmax + (xmax - xmin) * 1.10)
    else:
        # Draw clean tree skeleton without crammed text labels
        Phylo.draw(
            tree, axes=ax_tree, do_show=False,
            label_func=lambda c: "",
            branch_labels=lambda c: "",
        )
        # Recompute exact terminal x (distance from root) and y (1..n_tips) matching Biopython Phylo.draw
        depths = tree.depths()
        if not max(depths.values()):
            depths = tree.depths(unit_branch_lengths=True)

        xmax = max(depths.values())
        # Plot colored tip markers by macro-region + subtle haplotype strip on right
        hap_y_positions = defaultdict(list)
        outgroup_y = None
        ref_y = None
        for y_idx, clade in enumerate(terminals, start=1):
            sid = clade.name
            tx = depths[clade]
            if sid == outgroup_id:
                outgroup_y = y_idx
                ax_tree.scatter(tx, y_idx, s=42, marker="D", color="black", zorder=6)
                ax_tree.text(tx + xmax * 0.025, y_idx, f"{outgroup_id} (Outgroup)",
                             fontsize=8.2, fontweight="bold", va="center", ha="left", color="black")
                continue
            m = meta.get(sid)
            mreg = m["macro_region"] if m else "Europe (West & Central)"
            col = REGION_COLORS.get(mreg, "#7f7f7f")
            mk = "^" if (m and m["broad_class"] == "Wild") else ("s" if (m and m["broad_class"] == "Cultivated_Andean") else "o")
            ax_tree.scatter(tx, y_idx, s=22, marker=mk, color=col, edgecolor="none", alpha=0.92, zorder=5)
            # Haplotype color bar aligned at right edge
            if sid in var_stats:
                h = var_stats[sid]["haplotype"]
                hap_y_positions[h].append(y_idx)
                ax_tree.plot([xmax * 1.04, xmax * 1.08], [y_idx, y_idx], color=hap_color[h], lw=2.2, solid_capstyle="butt")
            if sid == ref_id:
                ref_y = y_idx

        # Add clean non-overlapping right-margin callouts for Top haplotypes & Ref
        callouts = []
        for h in top10_haps[:7]:
            ys = hap_y_positions.get(h, [])
            if len(ys) >= 4:
                med_y = sorted(ys)[len(ys) // 2]
                extra = " (DM1-3 Ref)" if (ref_y and ref_y in ys) else ""
                callouts.append((med_y, f"{h} (n={len(ys)}){extra}", hap_color[h]))
        if ref_y and not any("DM1-3" in c[1] for c in callouts):
            callouts.append((ref_y, "DM1-3 Ref (Phureja)", "#9467bd"))

        # Sort by y and enforce minimum vertical separation so callouts never touch
        callouts.sort(key=lambda t: t[0])
        min_gap = max(8.0, n_tips * 0.042)
        adj_y = []
        for y0, txt, col in callouts:
            y_use = y0
            if adj_y and y_use < adj_y[-1] + min_gap:
                y_use = adj_y[-1] + min_gap
            adj_y.append(y_use)
            ax_tree.plot([xmax * 1.085, xmax * 1.12], [y0, y_use], color=col, lw=0.9, alpha=0.8)
            ax_tree.text(
                xmax * 1.125, y_use, txt, fontsize=8.0, fontweight="bold", va="center", ha="left",
                color="#1a252f", bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, lw=1.0, alpha=0.95)
            )

        # Panel A Legend (Macro-regions)
        present_regs = {meta[s]["macro_region"] for s in var_stats if s in meta}
        tree_handles = [
            Line2D([0], [0], marker="^" if r == "Wild (Americas)" else ("s" if "Andes" in r else "o"),
                   color="w", markerfacecolor=REGION_COLORS[r], markersize=7.5, label=r)
            for r in REGION_COLORS if r in present_regs
        ]
        ax_tree.legend(handles=tree_handles, loc="lower left", fontsize=7.8, frameon=True,
                       facecolor="white", framealpha=0.92, title="Macro-Región (puntas)", title_fontsize=8.3)
        ax_tree.set_xlim(-xmax * 0.03, xmax * 1.44)

    ax_tree.set_title(f"A. Filogenia ML de la CDS de {gene_name} (n={n_tips - (1 if outgroup_id and any(t.name == outgroup_id for t in terminals) else 0)} secuencias Petota)", fontsize=12.0, fontweight="bold", pad=10)
    ax_tree.set_xlabel("Sustituciones por sitio nucleotídico (IQ-TREE2, MFP + 1000 UFBoot)", fontsize=9.8)
    ax_tree.set_ylabel("")
    ax_tree.set_yticks([])
    ax_tree.spines["left"].set_visible(False)
    ax_tree.spines["top"].set_visible(False)
    ax_tree.spines["right"].set_visible(False)

    # =========================================================================
    # Panel B (top right): Global Geographic Distribution Scatter
    # =========================================================================
    ax_geo = fig.add_subplot(gs[0, 1])
    ax_geo.set_facecolor("#eef5fa")
    ax_geo.axhline(0, color="#99aab5", linestyle="--", linewidth=0.8, alpha=0.7)
    ax_geo.axvline(0, color="#99aab5", linestyle=":", linewidth=0.8, alpha=0.7)

    marker_by_class = {"Wild": "^", "Cultivated_Andean": "s", "Cultivated_Global": "o"}
    coord_seen = Counter()
    plotted_haps = set()
    active_countries = set()

    # Plot minor haplotypes first, then top10 on top so major hubs stay crisp
    ordered_sids = sorted(
        [s for s in var_stats if s in meta],
        key=lambda s: (hap_sort_key(var_stats[s]["haplotype"]) <= 10, -hap_sort_key(var_stats[s]["haplotype"]))
    )
    for sid in ordered_sids:
        m = meta[sid]
        active_countries.add(m["country"])
        hap = var_stats[sid]["haplotype"]
        mk = marker_by_class.get(m["broad_class"], "o")
        ckey = (round(m["lon"], 1), round(m["lat"], 1))
        k = coord_seen[ckey]
        coord_seen[ckey] += 1
        # Deterministic spiral jitter for overlapping coordinates
        ang = k * 2.39996
        rad = min(2.4, 0.35 * math.sqrt(k))
        jlon = m["lon"] + rad * math.cos(ang)
        jlat = m["lat"] + rad * math.sin(ang) * 0.75

        is_top = hap in top10_haps
        ax_geo.scatter(
            jlon, jlat,
            s=82 if is_top else 48,
            marker=mk,
            color=hap_color[hap],
            edgecolor="black" if is_top else "#4a5568",
            linewidth=0.75 if is_top else 0.45,
            alpha=0.90 if is_top else 0.72,
            zorder=5 if is_top else 3,
        )
        plotted_haps.add(hap)

    # Dynamic region labels (NO empty Africa box!)
    asia_ctrys = [c for c in ["China", "India", "Bangladesh", "Japan", "South Korea"] if c in active_countries]
    asia_tag = ", ".join(asia_ctrys).replace("Japan", "Japón")
    region_labels = [
        (-74, -27, "Sudamérica\n(Andes, Chile y Silvestres)"),
        (-102, 26, "Mesoamérica\n(México)"),
        (-92, 54, "Norteamérica\n(EE. UU. y Canadá)"),
        (14, 62, "Europa\n(Occ., Central y Este)"),
        (100, 40, f"Asia\n({asia_tag})" if asia_tag else "Asia"),
    ]
    for rx, ry, rtxt in region_labels:
        ax_geo.text(rx, ry, rtxt, fontsize=8.0, ha="center", va="center", color="#2c3e50",
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#bdc3c7", alpha=0.88), zorder=7)

    geo_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=hap_color[h], markeredgecolor="black",
               markersize=7.2, label=f"{h} (n={len(hap_groups[h])})")
        for h in top10_haps
    ]
    if len(unique_haps) > 10:
        geo_handles.append(
            Line2D([0], [0], marker="o", color="w", markerfacecolor="#b0bec5", markeredgecolor="#4a5568",
                   markersize=6.2, label=f"Otros ({len(unique_haps) - 10} haps)")
        )
    ax_geo.legend(handles=geo_handles, title="Top 10 Haplotipos CDS", loc="lower right",
                  ncol=2, fontsize=7.3, title_fontsize=8.2, frameon=True, facecolor="white", framealpha=0.94)
    ax_geo.set_xlim(-128, 148)
    ax_geo.set_ylim(-48, 70)
    ax_geo.set_xlabel("Longitud (°)   [▲ Silvestre | ■ Andina | ● Cultivar Global]", fontsize=9.2)
    ax_geo.set_ylabel("Latitud (°)", fontsize=9.5)
    ax_geo.set_title(f"B. Distribución Geográfica de Haplotipos Genómicos de {gene_name}", fontsize=11.5, fontweight="bold")
    ax_geo.grid(True, linestyle=":", alpha=0.5)

    # =========================================================================
    # Panel C (bottom right): Stacked Haplotype Composition by Macro-Region
    # =========================================================================
    ax_bar = fig.add_subplot(gs[1, 1])
    macro_order_all = [
        "Wild (Americas)",
        "South America (Andes/Chile)",
        "Mesoamerica",
        "Europe (West & Central)",
        "Europe (Eastern / Russia)",
        "North America",
        "Asia (East & South)",
    ]

    counts = {reg: Counter() for reg in macro_order_all}
    totals = Counter()
    for sid in var_stats:
        if sid not in meta:
            continue
        reg = meta[sid]["macro_region"]
        if reg not in counts:
            counts[reg] = Counter()
            macro_order_all.append(reg)
        h = var_stats[sid]["haplotype"]
        if h in top10_haps:
            cat = h
        elif len(hap_groups[h]) >= 2:
            cat = "Otros compartidos (n≥2)"
        else:
            cat = "Haplotipos únicos (n=1)"
        counts[reg][cat] += 1
        totals[reg] += 1

    # Keep ONLY non-empty macro-regions
    macro_order = [r for r in macro_order_all if totals[r] > 0]
    bar_cats = list(top10_haps) + ["Otros compartidos (n≥2)", "Haplotipos únicos (n=1)"]
    bar_colors = {h: hap_color[h] for h in top10_haps}
    bar_colors["Otros compartidos (n≥2)"] = "#90a4ae"
    bar_colors["Haplotipos únicos (n=1)"] = "#e0e6ea"

    bottoms = [0] * len(macro_order)
    x_pos = list(range(len(macro_order)))
    for cat in bar_cats:
        vals = [counts[reg][cat] for reg in macro_order]
        if sum(vals) == 0:
            continue
        ax_bar.bar(x_pos, vals, bottom=bottoms, color=bar_colors[cat], edgecolor="black", linewidth=0.55, label=cat, width=0.58)
        bottoms = [b + v for b, v in zip(bottoms, vals)]

    # Print total n above each bar
    max_h = max(bottoms) if bottoms else 1
    for xi, tot in zip(x_pos, bottoms):
        ax_bar.text(xi, tot + max_h * 0.018, f"n={tot}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#2c3e50")

    ax_bar.set_xticks(x_pos)
    ax_bar.set_xticklabels(macro_order, rotation=16, ha="right", fontsize=8.6)
    ax_bar.set_ylim(0, max_h * 1.15)
    ax_bar.set_ylabel("Número de secuencias genómicas", fontsize=9.5)
    ax_bar.set_title(f"C. Composición de Haplotipos {gene_name} por Macro-Región", fontsize=11.5, fontweight="bold")
    ax_bar.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=4, fontsize=7.4, frameon=True, facecolor="white", framealpha=0.95)
    ax_bar.grid(axis="y", linestyle=":", alpha=0.5)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)

    fig.suptitle(
        f"Filogenia y Distribución Geográfica Global de Haplotipos Codificantes de {gene_name} (n={len(var_stats)} Secuencias Genómicas de Solanum sect. Petota)",
        fontsize=13.8, fontweight="bold", y=0.985
    )
    fig.savefig(out_png, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)


def build_interactive_map(meta: dict, var_stats: dict, metrics: dict, out_html: Path, ref_id: str = "StGAME9_Ref_DM_PER", gene_name: str = "GAME9"):
    unique_haps = sorted({v["haplotype"] for v in var_stats.values()}, key=hap_sort_key)
    hap_color = {h: PALETTE[i % len(PALETTE)] for i, h in enumerate(unique_haps)}
    symbol_map = {"Wild": "triangle-up", "Cultivated_Andean": "square", "Cultivated_Global": "circle"}

    fig = go.Figure()

    origin = meta.get(ref_id) or next(iter(meta.values()), None)
    drawn_lines = set()
    for sid in var_stats:
        if origin is None or sid not in meta or sid == ref_id:
            continue
        m = meta[sid]
        if m["broad_class"] == "Wild":
            continue
        key = (round(m["lon"], 1), round(m["lat"], 1))
        if key in drawn_lines:
            continue
        drawn_lines.add(key)
        fig.add_trace(go.Scattergeo(
            lon=[origin["lon"], m["lon"]],
            lat=[origin["lat"], m["lat"]],
            mode="lines",
            line=dict(width=1.0, color="rgba(100, 100, 100, 0.25)", dash="dot"),
            hoverinfo="skip",
            showlegend=False,
        ))

    coord_seen = Counter()
    for hap in unique_haps:
        sids = [sid for sid, vs in var_stats.items() if vs["haplotype"] == hap and sid in meta]
        lats, lons, symbols, texts = [], [], [], []
        for s in sids:
            m = meta[s]
            vs = var_stats[s]
            mt = metrics.get(s, {})
            ckey = (round(m["lon"], 1), round(m["lat"], 1))
            k = coord_seen[ckey]
            coord_seen[ckey] += 1
            ang = k * 2.39996
            rad = min(1.8, 0.28 * math.sqrt(k))
            lons.append(m["lon"] + rad * math.cos(ang))
            lats.append(m["lat"] + rad * math.sin(ang) * 0.75)
            symbols.append(symbol_map.get(m["broad_class"], "circle"))
            contig_info = f"{mt.get('contig', 'RefSeq')}:{mt.get('genomic_start', '-')}-{mt.get('genomic_end', '-')}"
            texts.append(
                f"<b>{m['cultivar']}</b> ({m['species']})<br>"
                f"Clase: {m['broad_class']} — {m['group']}<br>"
                f"Macro-Región: {m['macro_region']}<br>"
                f"País / Región: {m['country']} ({m['region']})<br>"
                f"Accesión: {m['accession']} ({contig_info})<br>"
                f"Haplotipo CDS: <b>{hap}</b><br>"
                f"Identidad NT vs DM1-3: {vs['nt_identity_vs_DM']}%<br>"
                f"SNPs vs DM1-3: {vs['snps_vs_DM']} | Cambios AA: {vs['nonsyn_aa_vs_DM']}"
            )

        fig.add_trace(go.Scattergeo(
            lon=lons,
            lat=lats,
            hovertext=texts,
            hoverinfo="text",
            mode="markers",
            name=f"{hap} (n={len(sids)})",
            marker=dict(
                size=11,
                symbol=symbols,
                color=hap_color[hap],
                line=dict(width=1.1, color="black"),
            ),
        ))

    fig.update_layout(
        title=dict(
            text=f"<b>Distribución Geográfica Global de Haplotipos Codificantes de {gene_name} (n={len(var_stats)} Secuencias Genómicas Petota)</b>",
            x=0.5,
        ),
        geo=dict(
            projection_type="natural earth",
            showland=True,
            landcolor="rgb(243, 243, 238)",
            showocean=True,
            oceancolor="rgb(222, 238, 248)",
            showcountries=True,
            countrycolor="rgb(190, 190, 190)",
            showcoastlines=True,
            coastlinecolor="rgb(140, 140, 140)",
        ),
        legend=dict(title=f"Haplotipos CDS {gene_name}", x=0.01, y=0.98),
        margin=dict(l=10, r=10, t=55, b=10),
        height=700,
    )
    fig.write_html(str(out_html), include_plotlyjs="cdn")


def main():
    ap = argparse.ArgumentParser(description="Phylogeographic analysis & visualization for a potato gene.")
    ap.add_argument("--cohort-csv", required=True)
    ap.add_argument("--metrics", nargs="*", default=[])
    ap.add_argument("--codon-aln", required=True)
    ap.add_argument("--pep-aln", required=True)
    ap.add_argument("--treefile", required=True)
    ap.add_argument("--haplotypes-tsv", default="", help="Optional canonical haplotypes TSV from haplotype_network.py")
    ap.add_argument("--gene-name", default="GAME9")
    ap.add_argument("--outgroup-id", default="SlJRE4_Outgroup_Tomato")
    ap.add_argument("--ref-id", default="StGAME9_Ref_DM_PER")
    ap.add_argument("--ref-accession", default="DM1-3_Reference")
    ap.add_argument("--out-prefix", default="GAME9_phylogeo")
    ap.add_argument("--skip-plots", action="store_true", help="Skip matplotlib/plotly figure generation (handled downstream in R)")
    args = ap.parse_args()

    meta = load_metadata(Path(args.cohort_csv), args.ref_id, args.ref_accession)
    metrics = load_ortholog_metrics(args.metrics) if args.metrics else {}
    hap_path = Path(args.haplotypes_tsv) if args.haplotypes_tsv else None
    var_stats, hap_groups, poly_sites = analyze_haplotypes_and_snps(
        Path(args.codon_aln), Path(args.pep_aln), args.outgroup_id, args.ref_id, hap_path
    )

    summary_tsv = Path(f"{args.out_prefix}_summary.tsv")
    with open(summary_tsv, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow([
            "sample_id", "species", "cultivar", "broad_class", "group", "region", "country",
            "latitude", "longitude", "assembly_accession", "contig", "genomic_coords",
            "strand", "paralog_bitscore_ratio", "cds_len_bp", "pep_len_aa",
            "haplotype", "nt_identity_vs_DM", "snps_vs_DM", "indel_nt_vs_DM",
            "nonsyn_aa_vs_DM", "indel_aa_vs_DM"
        ])
        for sid, m in meta.items():
            if sid not in var_stats:
                continue
            vs = var_stats[sid]
            mt = metrics.get(sid, {})
            if mt.get("genomic_start") and mt.get("genomic_end"):
                coords = f"{mt['genomic_start']}-{mt['genomic_end']}"
            else:
                coords = "Ref"
            writer.writerow([
                sid, m["species"], m["cultivar"], m["broad_class"], m["group"], m["region"], m["country"],
                m["lat"], m["lon"], m["accession"], mt.get("contig", "DM1-3_Ref"),
                coords, mt.get("strand", "+"), mt.get("paralog_bitscore_ratio", "Ref"),
                mt.get("cds_len_bp", vs["aligned_cds_bp"]), mt.get("pep_len_aa", vs["aligned_pep_aa"]),
                vs["haplotype"], vs["nt_identity_vs_DM"], vs["snps_vs_DM"],
                vs["indel_nt_vs_DM"], vs["nonsyn_aa_vs_DM"], vs["indel_aa_vs_DM"]
            ])

    if not args.skip_plots:
        plot_phylo_and_world_panel(
            Path(args.treefile),
            meta,
            var_stats,
            hap_groups,
            args.outgroup_id,
            Path(f"{args.out_prefix}_tree_and_map.png"),
            Path(f"{args.out_prefix}_tree_and_map.svg"),
            ref_id=args.ref_id,
            gene_name=args.gene_name,
        )

        build_interactive_map(
            meta,
            var_stats,
            metrics,
            Path(f"{args.out_prefix}_interactive_map.html"),
            ref_id=args.ref_id,
            gene_name=args.gene_name,
        )

    print(f"[OK] Identified {len(hap_groups)} haplotypes and {len(poly_sites)} polymorphic nt sites across {len(var_stats)} potato genomes.")


if __name__ == "__main__":
    main()
