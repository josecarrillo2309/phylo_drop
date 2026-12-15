#!/usr/bin/env python3
"""
Haplotype Network Construction & Visualization (Minimum Spanning Network / TCS-style)
for GAME9 coding sequences across global Solanum section Petota cohorts.

Publication-ready features (scales cleanly from 20 to 350+ genomes / 120+ haplotypes):
  - Collapses 100% identical CDS sequences into unique haplotype nodes (Hap_01..Hap_K).
  - Computes exact pairwise nucleotide Hamming distances (SNPs + gap-treated indels).
  - Builds a true Bandelt/Excoffier Minimum Spanning Network (Kruskal MST + tied reticulations).
  - Renders each haplotype node as a proportional-area pie chart colored by geographic
    macro-region, with smart uncluttered labeling (labels major haplotypes n >= 2 plus
    key divergent wild representatives with greedy collision-free label placement)
    and clean mutational step badges on edges.
  - Exports full haplotype membership and edge tables (TSV) plus high-res PNG & SVG.
"""

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio import SeqIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Patch


REGION_COLORS = {
    "Wild (Americas)": "#2ca02c",
    "South America (Andes/Chile)": "#9467bd",
    "Europe (West & Central)": "#1f77b4",
    "Europe (Eastern / Russia)": "#17becf",
    "North America": "#ff7f0e",
    "Asia (East & South)": "#d62728",
    "Mesoamerica": "#8c564b",
}


def map_macro_region(row):
    if row.get("broad_class") == "Wild":
        return "Wild (Americas)"
    reg = row.get("region", "")
    ctry = row.get("country", "")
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


def load_metadata(cohort_csv: Path, ref_id: str):
    meta = {}
    with open(cohort_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            meta[row["sample_id"]] = {
                "sample_id": row["sample_id"],
                "species": row["species"],
                "cultivar": row["cultivar_or_line"],
                "broad_class": row.get("broad_class", "Cultivated_Global"),
                "region": row.get("region", ""),
                "country": row.get("country", ""),
                "macro_region": map_macro_region(row),
            }
    if ref_id not in meta:
        meta[ref_id] = {
            "sample_id": ref_id,
            "species": "Solanum tuberosum Group Phureja",
            "cultivar": "DM1-3 516 R44 (Ref)",
            "broad_class": "Cultivated_Andean",
            "region": "South America (Andes)",
            "country": "Peru",
            "macro_region": "South America (Andes/Chile)",
        }
    return meta


def seq_distance(s1: str, s2: str) -> int:
    """Count exact nucleotide substitutions + contiguous indel events, ignoring ambiguous N sites."""
    subs = 0
    in_gap = False
    indels = 0
    for a, b in zip(s1, s2):
        if a == "N" or b == "N":
            in_gap = False
            continue
        if a == "-" and b == "-":
            continue
        if a == "-" or b == "-":
            if not in_gap:
                indels += 1
                in_gap = True
        else:
            in_gap = False
            if a != b:
                subs += 1
    return subs + indels


def collapse_haplotypes_n_aware(seqs: dict[str, str]) -> list[tuple[str, list[str]]]:
    """Collapse identical sequences into haplotypes while absorbing N-masked sequences into their
    highest-frequency compatible haplotype (0 differences at all non-N positions)."""
    clean_groups = defaultdict(list)
    ambig_items = []
    for sid, s in sorted(seqs.items()):
        if "N" not in s:
            clean_groups[s].append(sid)
        else:
            ambig_items.append((s.count("N"), sid, s))

    groups = [
        [rep_s, list(members)]
        for rep_s, members in sorted(clean_groups.items(), key=lambda kv: (-len(kv[1]), kv[1][0]))
    ]

    ambig_items.sort()
    for _, sid, s in ambig_items:
        matched = False
        for grp in groups:
            rep_s = grp[0]
            if seq_distance(rep_s, s) == 0:
                grp[1].append(sid)
                if "N" in rep_s:
                    grp[0] = "".join(b if a == "N" and b != "N" else a for a, b in zip(rep_s, s))
                matched = True
                break
        if not matched:
            groups.append([s, [sid]])

    for grp in groups:
        grp[1].sort()
    groups.sort(key=lambda g: (-len(g[1]), g[1][0]))
    return [(g[0], g[1]) for g in groups]


def build_msn(hap_ids, dist_mat):
    """
    Kruskal's MST + all tied minimum edges (Bandelt / Excoffier Minimum Spanning Network).
    Returns mst_edges and alt_edges as lists of (u, v, dist).
    """
    n = len(hap_ids)
    all_edges = []
    for i in range(n):
        for j in range(i + 1, n):
            all_edges.append((dist_mat[i, j], i, j))
    all_edges.sort()

    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    mst_edges = []
    alt_edges = []
    idx = 0
    while idx < len(all_edges):
        w = all_edges[idx][0]
        batch = []
        while idx < len(all_edges) and all_edges[idx][0] == w:
            batch.append(all_edges[idx])
            idx += 1
        bridges = [(w, u, v) for (w, u, v) in batch if find(u) != find(v)]
        for (bw, u, v) in bridges:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
                mst_edges.append((u, v, int(bw)))
            else:
                alt_edges.append((u, v, int(bw)))
    return mst_edges, alt_edges


def kamada_kawai_spring_layout(n, mst_edges, alt_edges, dist_mat, radii, seed=42):
    """
    Deterministic force-directed layout initialized from MDS on log-scaled distances,
    then refined with spring forces along MSN edges + strict non-overlapping repulsion.
    """
    rng = np.random.default_rng(seed)
    if n == 1:
        return np.array([[0.0, 0.0]])
    if n == 2:
        return np.array([[-1.5, 0.0], [1.5, 0.0]])

    D = np.log1p(dist_mat.astype(float))
    D2 = D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ D2 @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    pos = np.zeros((n, 2))
    for k in range(2):
        val = max(eigvals[idx[k]], 1e-4)
        pos[:, k] = eigvecs[:, idx[k]] * math.sqrt(val)

    span = np.max(np.abs(pos)) + 1e-6
    scale = 6.5 if n > 60 else 4.5
    pos = (pos / span) * scale
    pos += rng.normal(0, 0.06, size=pos.shape)

    adj = defaultdict(list)
    for u, v, w in mst_edges + alt_edges:
        target = 1.15 + 0.50 * math.log1p(w) + radii[u] + radii[v]
        adj[u].append((v, target))
        adj[v].append((u, target))

    iters = 650 if n > 60 else 550
    for it in range(iters):
        step_size = 0.06 * (1.0 - it / (iters + 60.0))
        disp = np.zeros_like(pos)
        for u in range(n):
            for v, target in adj[u]:
                diff = pos[v] - pos[u]
                dist = np.linalg.norm(diff) + 1e-6
                force = (dist - target) * 0.42
                disp[u] += (diff / dist) * force

        for i in range(n):
            for j in range(i + 1, n):
                diff = pos[i] - pos[j]
                dist = np.linalg.norm(diff) + 1e-6
                min_sep = (radii[i] + radii[j]) * 1.48 + 0.58
                if dist < min_sep:
                    push = (min_sep - dist) * 0.90
                    vec = (diff / dist) * push
                    disp[i] += vec
                    disp[j] -= vec
                else:
                    push = 0.22 / (dist ** 2 + 0.35)
                    vec = (diff / dist) * push
                    disp[i] += vec
                    disp[j] -= vec

        pos += disp * step_size
        pos -= np.mean(pos, axis=0)

    return pos


def draw_pie_node(ax, x, y, radius, counts_by_region):
    total = sum(counts_by_region.values())
    if total == 0:
        return
    start_angle = 90.0
    for reg, cnt in sorted(counts_by_region.items(), key=lambda kv: -kv[1]):
        frac = cnt / total
        end_angle = start_angle - frac * 360.0
        wedge = Wedge(
            (x, y), radius, end_angle, start_angle,
            facecolor=REGION_COLORS.get(reg, "#7f7f7f"),
            edgecolor="black", linewidth=0.75, zorder=5
        )
        ax.add_patch(wedge)
        start_angle = end_angle
    ax.add_patch(Circle((x, y), radius, fill=False, edgecolor="black", linewidth=1.0, zorder=6))


def place_labels_collision_free(ax, pos, radii, label_items):
    """
    Greedy multi-angle collision-free label placer around node positions.
    label_items: list of (node_idx, text, is_major)
    """
    placed_boxes = []  # (x_min, x_max, y_min, y_max)
    # Pre-register all nodes as obstacles
    node_obs = [(pos[k, 0], pos[k, 1], radii[k] + 0.12) for k in range(len(pos))]

    # Candidate radial directions (degrees)
    angles = [270, 90, 0, 180, 315, 225, 45, 135, 292, 248, 68, 112, 338, 202, 22, 158]

    for idx, txt, is_major in label_items:
        x, y = pos[idx]
        r = radii[idx]
        lines = txt.split("\n")
        w_est = max(len(l) for l in lines) * (0.185 if is_major else 0.155) + 0.36
        h_est = len(lines) * (0.42 if is_major else 0.35) + 0.20

        best_pos = None
        best_cost = 1e9
        for dist_mult in (1.0, 1.45, 1.95):
            for ang in angles:
                rad = math.radians(ang)
                off = r + (0.28 if is_major else 0.22) * dist_mult + (h_est / 2.0) * abs(math.sin(rad)) + (w_est / 2.0) * abs(math.cos(rad)) * 0.45
                lx = x + off * math.cos(rad)
                ly = y + off * math.sin(rad)
                bx0, bx1 = lx - w_est / 2.0, lx + w_est / 2.0
                by0, by1 = ly - h_est / 2.0, ly + h_est / 2.0

                cost = (dist_mult - 1.0) * 1.5
                # Penalize overlap with already-placed labels
                for px0, px1, py0, py1 in placed_boxes:
                    ox = max(0.0, min(bx1, px1) - max(bx0, px0))
                    oy = max(0.0, min(by1, py1) - max(by0, py0))
                    if ox > 0 and oy > 0:
                        cost += 50.0 + ox * oy * 40.0
                # Penalize overlap with any node circle
                for nx, ny, nr in node_obs:
                    cx = max(bx0, min(nx, bx1))
                    cy = max(by0, min(ny, by1))
                    d2 = (nx - cx) ** 2 + (ny - cy) ** 2
                    if d2 < nr ** 2:
                        cost += 25.0 * (1.0 - math.sqrt(d2) / max(nr, 1e-3))

                if cost < best_cost:
                    best_cost = cost
                    best_pos = (lx, ly, bx0, bx1, by0, by1, dist_mult)
                if cost == 0.0:
                    break
            if best_cost == 0.0:
                break

        lx, ly, bx0, bx1, by0, by1, dmult = best_pos
        placed_boxes.append((bx0, bx1, by0, by1))

        if dmult > 1.25:
            ax.plot([x, lx], [y, ly], color="#7f8c8d", lw=0.65, ls=":", zorder=6.5)

        ax.text(
            lx, ly, txt,
            fontsize=8.3 if is_major else 7.2,
            fontweight="bold" if is_major else "normal",
            ha="center", va="center", color="#1a252f",
            bbox=dict(
                boxstyle="round,pad=0.18",
                fc="white",
                ec="#2c3e50" if is_major else "#bdc3c7",
                lw=0.75 if is_major else 0.5,
                alpha=0.92,
            ),
            zorder=8,
        )


def main():
    ap = argparse.ArgumentParser(description="Build Minimum Spanning Haplotype Network for a potato gene.")
    ap.add_argument("--cohort-csv", required=True)
    ap.add_argument("--codon-aln", required=True)
    ap.add_argument("--gene-name", default="GAME9")
    ap.add_argument("--ref-id", default="StGAME9_Ref_DM_PER")
    ap.add_argument("--outgroup-id", default="SlJRE4_Outgroup_Tomato")
    ap.add_argument("--out-prefix", default="GAME9_haplotype_network")
    ap.add_argument("--skip-plots", action="store_true", help="Skip matplotlib figure generation (handled downstream in R)")
    args = ap.parse_args()

    meta = load_metadata(Path(args.cohort_csv), args.ref_id)
    seqs = {
        rec.id: str(rec.seq).upper()
        for rec in SeqIO.parse(args.codon_aln, "fasta")
        if rec.id != args.outgroup_id
    }

    ordered = collapse_haplotypes_n_aware(seqs)
    hap_ids = []
    hap_seqs = {}
    hap_members = {}
    for idx, (s, members) in enumerate(ordered):
        hid = f"Hap_{idx + 1:02d}"
        hap_ids.append(hid)
        hap_seqs[hid] = s
        hap_members[hid] = members

    n = len(hap_ids)
    dist_mat = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            d = seq_distance(hap_seqs[hap_ids[i]], hap_seqs[hap_ids[j]])
            dist_mat[i, j] = dist_mat[j, i] = d

    mst_edges, alt_edges = build_msn(hap_ids, dist_mat)

    with open(f"{args.out_prefix}_haplotypes.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["haplotype", "n_genomes", "macro_regions", "species_present", "sample_ids"])
        for hid in hap_ids:
            mems = hap_members[hid]
            reg_c = Counter(meta[s]["macro_region"] for s in mems if s in meta)
            sp_c = Counter(meta[s]["species"] for s in mems if s in meta)
            w.writerow([
                hid,
                len(mems),
                "; ".join(f"{k}:{v}" for k, v in reg_c.most_common()),
                "; ".join(f"{k}({v})" for k, v in sp_c.most_common()),
                ",".join(mems),
            ])

    with open(f"{args.out_prefix}_edges.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["hap_1", "hap_2", "mutational_steps", "edge_type"])
        for u, v, d in mst_edges:
            w.writerow([hap_ids[u], hap_ids[v], d, "MST_primary"])
        for u, v, d in alt_edges:
            w.writerow([hap_ids[u], hap_ids[v], d, "MSN_reticulate"])

    if args.skip_plots:
        print(f"[OK] Built MSN haplotype tables (plots skipped): {len(seqs)} genomes -> {n} haplotypes, {len(mst_edges)} MST edges, {len(alt_edges)} reticulate edges.")
        return

    counts = [len(hap_members[h]) for h in hap_ids]
    radii = [0.16 + 0.175 * math.sqrt(c) for c in counts]
    pos = kamada_kawai_spring_layout(n, mst_edges, alt_edges, dist_mat, radii)

    fig, ax = plt.subplots(figsize=(16.5, 12.2), dpi=240)
    ax.set_facecolor("#fafbfc")

    # Draw reticulate edges
    for u, v, d in alt_edges:
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        ax.plot([x1, x2], [y1, y2], color="#95a5a6", linestyle="--", linewidth=1.0, alpha=0.65, zorder=2)

    # Draw primary MST edges + uncluttered mutational step badges
    for u, v, d in mst_edges:
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        ax.plot([x1, x2], [y1, y2], color="#2c3e50", linewidth=1.55, alpha=0.88, zorder=3)
        elen = math.hypot(x2 - x1, y2 - y1)
        # Always label multi-step mutations (>=2) or spacious 1-step edges when network is large
        show_badge = (n <= 45) or (d >= 2) or (elen > radii[u] + radii[v] + 0.85)
        if show_badge:
            mx, my = (x1 + x2) / 2.0, (y1 + y2) / 2.0
            ax.text(
                mx, my, str(d),
                fontsize=7.3 if n > 60 else 8.2,
                fontweight="bold" if d >= 3 else "normal",
                color="#2c3e50",
                ha="center", va="center",
                bbox=dict(boxstyle="circle,pad=0.14", fc="white", ec="#95a5a6", lw=0.6, alpha=0.92),
                zorder=4,
            )

    # Draw all pie chart nodes
    for i, hid in enumerate(hap_ids):
        x, y = pos[i]
        mems = hap_members[hid]
        reg_counts = Counter(meta[s]["macro_region"] for s in mems if s in meta)
        draw_pie_node(ax, x, y, radii[i], reg_counts)

    # Smart uncluttered labeling:
    # - When n > 45: label ALL haplotypes with n >= 2 (prioritizing largest first), plus top 6 most divergent wild singletons
    # - When n <= 45: label all haplotypes
    label_items = []
    if n <= 45:
        for i, hid in enumerate(hap_ids):
            mems = hap_members[hid]
            if len(mems) == 1 and mems[0] in meta and meta[mems[0]]["broad_class"] == "Wild":
                sp_short = meta[mems[0]]["species"].replace("Solanum ", "S. ")
                lbl = f"{hid} (n=1)\n{sp_short}"
            else:
                lbl = f"{hid} (n={len(mems)})"
            label_items.append((i, lbl, len(mems) >= 3))
    else:
        # 1. All multi-sample haplotypes (n >= 2), largest first
        for i, hid in enumerate(hap_ids):
            mems = hap_members[hid]
            if len(mems) >= 2:
                extra = ""
                if args.ref_id in mems:
                    extra = "\n[DM1-3 Ref]"
                lbl = f"{hid} (n={len(mems)}){extra}"
                label_items.append((i, lbl, len(mems) >= 4))

        # 2. Top 6 most divergent wild singletons (furthest from Hap_01) for biological context
        wild_singles = []
        for i, hid in enumerate(hap_ids):
            mems = hap_members[hid]
            if len(mems) == 1 and mems[0] in meta and meta[mems[0]]["broad_class"] == "Wild":
                wild_singles.append((dist_mat[0, i], i, hid, meta[mems[0]]["species"]))
        wild_singles.sort(reverse=True)
        seen_sp = set()
        added_wild = 0
        for d0, i, hid, sp in wild_singles:
            sp_short = sp.replace("Solanum ", "S. ")
            if sp_short in seen_sp:
                continue
            seen_sp.add(sp_short)
            label_items.append((i, f"{hid}\n{sp_short}", False))
            added_wild += 1
            if added_wild >= 6:
                break

    place_labels_collision_free(ax, pos, radii, label_items)

    # Legend for macro-regions + edge & size guides
    present_regions = {meta[s]["macro_region"] for s in seqs if s in meta}
    legend_handles = [
        Patch(facecolor=REGION_COLORS[r], edgecolor="black", label=r)
        for r in REGION_COLORS if r in present_regions
    ]
    legend_handles.append(
        plt.Line2D([0], [0], color="#2c3e50", lw=1.6, label="Arista MST (nº = pasos mutacionales)")
    )
    if alt_edges:
        legend_handles.append(
            plt.Line2D([0], [0], color="#95a5a6", lw=1.2, linestyle="--", label="Reticulación MSN (empate parsimonia)")
        )
    ax.legend(
        handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.01),
        ncol=3, fontsize=8.8, frameon=True,
        facecolor="white", edgecolor="#bdc3c7", framealpha=0.98,
        title="Macro-Región Geográfica y Enlaces", title_fontsize=9.6
    )

    pad = 1.6
    ax.set_xlim(pos[:, 0].min() - pad, pos[:, 0].max() + pad)
    ax.set_ylim(pos[:, 1].min() - pad, pos[:, 1].max() + pad)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    n_sing = sum(1 for c in counts if c == 1)
    ax.set_title(
        f"Red de Haplotipos Codificantes de {args.gene_name} (MSN) — {len(seqs)} Secuencias Genómicas de Solanum sect. Petota, {n} Haplotipos Únicos\n"
        f"(Área proporcional a n; etiquetas en haplotipos compartidos n ≥ 2 y silvestres divergentes; {n_sing} haplotipos únicos n=1 sin etiqueta; nº en aristas = pasos mutacionales)",
        fontsize=11.8, fontweight="bold", pad=12
    )

    fig.savefig(f"{args.out_prefix}.png", bbox_inches="tight")
    fig.savefig(f"{args.out_prefix}.svg", bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Built MSN haplotype network: {len(seqs)} genomes -> {n} haplotypes, {len(mst_edges)} MST edges, {len(alt_edges)} reticulate edges.")


if __name__ == "__main__":
    main()
