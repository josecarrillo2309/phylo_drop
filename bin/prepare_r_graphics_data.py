#!/usr/bin/env python3
"""
Prepare R-ready publication plotting datasets directly from GAME9-PhyloGeo
Nextflow pipeline outputs (codon MSA, protein MSA, phylogeography summary,
and cohort metadata).

Generates:
  - GAME9_master_samples_metadata.csv
  - game9_sliding_window_popgen.tsv
  - game9_ploidy_geo.csv
  - game9_lollipop_variants.csv
  - game9_domain_variants.csv
"""

import argparse
import csv
import math
import re
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats

# Reuse NG86 codon selection primitives from selection_analysis.py
sys.path.insert(0, str(Path(__file__).resolve().parent))
from selection_analysis import CODON_AA, S_SITES, ng86_codon_diffs, pairwise_ng86  # noqa: E402


def load_subdomains_tsv(domains_tsv: Path | None, ref_aa_len: int):
    """Load subdomain (or domain) rows from optional TSV; falls back to Full CDS."""
    if domains_tsv and domains_tsv.exists():
        subdoms = []
        doms = []
        with open(domains_tsv, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                lvl = (row.get("level") or "domain").strip().lower()
                s = max(1, int(row["aa_start"]))
                e = min(ref_aa_len, int(row["aa_end"]))
                if s > e:
                    continue
                entry = (row["name"].strip(), s, e)
                if lvl == "subdomain":
                    subdoms.append(entry)
                elif lvl == "domain":
                    doms.append(entry)
        if subdoms:
            return subdoms
        if doms:
            return doms
    return [(f"Full CDS (1-{ref_aa_len})", 1, ref_aa_len)]


DIPLOID_CLONE_TOKENS = (
    "dihaploid", "dh ", "dm1-3", "rh89", "solyntus", "m6",
    "07506-01", "08675-21", "11379-03", "12120-03", "12625-02",
    "a6-26", "c-13", "dw84-1457", "e4-63", "h412-1", "msh/14-112",
    "p8", "w5281.2",
)


def infer_ploidy(species: str, group: str, broad_class: str, cultivar: str) -> str:
    """Infer Solanum sect. Petota ploidy level (2x-6x) from curated species/group metadata."""
    sp = (species or "").lower()
    grp = (group or "").lower()
    cult = (cultivar or "").lower()

    if "chaucha" in sp or "juzepczuk" in sp:
        return "3x (Triploide)"
    if "curtilobum" in sp:
        return "5x (Pentaploide)"
    if "demissum" in sp:
        return "6x (Hexaploide)"
    # Interspecific hybrids and known wild/cultivated tetraploid taxa
    if any(k in sp for k in ("acaule", "stoloniferum", "andigenum", "hybrid", "tarnii", "oplocense", " x ")):
        return "4x (Tetraploide)"
    if broad_class.lower() == "wild":
        return "2x (Diploide)"

    if "tetraploid" in grp or "phased haplotype" in grp or "commercial tetraploid" in grp:
        return "4x (Tetraploide)"
    if "dihaploid" in grp or "diploid" in grp or "landrace" in sp:
        return "2x (Diploide)"
    if "andean/chilean landrace" in grp:
        return "4x (Tetraploide)"
    if any(tok in cult for tok in DIPLOID_CLONE_TOKENS):
        return "2x (Diploide)"
    if sp == "solanum tuberosum" and ("phased" in grp or "global cultivated" in grp or "south asian" in grp):
        return "4x (Tetraploide)"
    return "2x (Diploide)"


def pop_window_stats(seqs: list[str], max_missing_frac: float = 0.25) -> tuple[int, float, float, float, int]:
    """Compute S, Watterson's theta (per kb), nucleotide diversity pi (per kb), Tajima's D, and usable sites."""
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
    """Compute Hudson's Fst between two sequence cohorts across a window."""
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


def build_sliding_window(
    codon_seqs: dict[str, str],
    dm_cols: list[int],
    dom_ids: list[str],
    wild_ids: list[str],
    out_tsv: Path,
    win_codons: int = 0,
    step_codons: int = 0,
):
    """Build sliding window popgen table across ungapped DM1-3 reference coordinates."""
    ref_aa_len = len(dm_cols)
    if win_codons <= 0:
        win_codons = max(12, min(30, round(ref_aa_len * 0.08)))
    if win_codons > ref_aa_len:
        win_codons = max(3, ref_aa_len)
    if step_codons <= 0:
        step_codons = max(2, round(win_codons / 6))
    all_pot = dom_ids + wild_ids
    rows = []

    for w_start in range(0, ref_aa_len - win_codons + 1, step_codons):
        cols = dm_cols[w_start : w_start + win_codons]
        start_bp = w_start * 3 + 1
        end_bp = (w_start + win_codons) * 3
        pos_bp = (start_bp + end_bp) / 2.0
        pos_aa = (w_start + 1 + w_start + win_codons) / 2.0

        dom_win = ["".join(codon_seqs[s][c * 3 : c * 3 + 3] for c in cols) for s in dom_ids]
        wild_win = ["".join(codon_seqs[s][c * 3 : c * 3 + 3] for c in cols) for s in wild_ids]

        s_dom, theta_dom, pi_dom, taj_dom, _ = pop_window_stats(dom_win)
        s_wild, theta_wild, pi_wild, taj_wild, _ = pop_window_stats(wild_win)
        fst = hudson_fst(dom_win, wild_win)

        # Unique window haplotypes across all Petota for fast NG86 dN/dS
        uniq_win = list(dict.fromkeys("".join(codon_seqs[s][c * 3 : c * 3 + 3] for c in cols) for s in all_pot))
        sds, nds, dns, dss = [], [], [], []
        for a_seq, b_seq in combinations(uniq_win, 2):
            r = pairwise_ng86(a_seq, b_seq)
            if not math.isnan(r["dN"]) and not math.isnan(r["dS"]):
                sds.append(r["Sd"])
                nds.append(r["Nd"])
                dns.append(r["dN"])
                dss.append(r["dS"])
        mean_sd = float(np.mean(dss)) if dss else 0.0
        mean_nd = float(np.mean(dns)) if dns else 0.0
        omega_loc = (mean_nd / mean_sd) if mean_sd > 1e-6 else 0.0

        rows.append(dict(
            pos_bp=round(pos_bp, 1),
            start_bp=start_bp,
            end_bp=end_bp,
            pos_aa=round(pos_aa, 1),
            theta_dom=round(theta_dom, 4),
            theta_wild=round(theta_wild, 4),
            pi_dom=round(pi_dom, 4),
            pi_wild=round(pi_wild, 4),
            fst=round(fst, 4),
            tajima_dom=round(taj_dom, 4),
            tajima_wild=round(taj_wild, 4),
            mean_sd=round(mean_sd, 5),
            mean_nd=round(mean_nd, 5),
            omega_local=round(omega_loc, 4),
            S_dom=s_dom,
            S_wild=s_wild,
        ))

    fieldnames = [
        "pos_bp", "start_bp", "end_bp", "pos_aa", "theta_dom", "theta_wild",
        "pi_dom", "pi_wild", "fst", "tajima_dom", "tajima_wild",
        "mean_sd", "mean_nd", "omega_local", "S_dom", "S_wild",
    ]
    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def build_lollipop_and_domains(
    codon_seqs: dict[str, str],
    pep_seqs: dict[str, str],
    ref_id: str,
    dom_ids: list[str],
    wild_ids: list[str],
    subdomains: list[tuple[str, int, int]],
    out_lolli_csv: Path,
    out_domain_csv: Path,
):
    """Compute amino-acid lollipop variant frequencies (Wild vs Cultivated) and domain contingency table."""
    ref_cds = codon_seqs[ref_id]
    n_codons = len(ref_cds) // 3
    all_pot = dom_ids + wild_ids

    # Map alignment codon column -> 1-based DM1-3 residue position (insertions attach to preceding DM pos)
    dm_pos = 0
    col_map = []
    for c in range(n_codons):
        ref_c = ref_cds[c * 3 : c * 3 + 3]
        is_ins = ref_c == "---"
        if not is_ins:
            dm_pos += 1
        col_map.append((c, max(1, dm_pos), is_ins))

    lolli_rows = []
    for grp_label, sids in [("Wild", wild_ids), ("Cultivated", dom_ids)]:
        # Track contiguous insertion blocks per sample so multi-codon insertions count once at anchor pos
        ins_events_by_pos = defaultdict(set)
        for c, anchor_pos, is_ins in col_map:
            if is_ins:
                for sid in sids:
                    cod = codon_seqs[sid][c * 3 : c * 3 + 3]
                    if cod != "---" and "N" not in cod:
                        ins_events_by_pos[anchor_pos].add(sid)
                continue

            ref_aa = pep_seqs[ref_id][c]
            missense_counts = Counter()
            del_count = 0
            for sid in sids:
                aa = pep_seqs[sid][c]
                if aa == "X" or aa == ref_aa:
                    continue
                if aa == "-":
                    del_count += 1
                else:
                    missense_counts[aa] += 1

            if missense_counts:
                top_aa, _ = missense_counts.most_common(1)[0]
                lolli_rows.append(dict(
                    grupo=grp_label,
                    pos=anchor_pos,
                    n=sum(missense_counts.values()),
                    tipo="Missense",
                    top_change=f"{ref_aa}{anchor_pos}{top_aa}",
                ))
            if del_count > 0:
                lolli_rows.append(dict(
                    grupo=grp_label,
                    pos=anchor_pos,
                    n=del_count,
                    tipo="In-frame",
                    top_change=f"{ref_aa}{anchor_pos}del",
                ))

        for anchor_pos, sample_set in ins_events_by_pos.items():
            lolli_rows.append(dict(
                grupo=grp_label,
                pos=anchor_pos,
                n=len(sample_set),
                tipo="In-frame",
                top_change=f"{anchor_pos}ins",
            ))

    lolli_rows.sort(key=lambda r: (0 if r["grupo"] == "Wild" else 1, r["pos"], r["tipo"]))
    with open(out_lolli_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["grupo", "pos", "n", "tipo", "top_change"])
        w.writeheader()
        w.writerows(lolli_rows)

    # Domain-level unique polymorphic allele contingency counts
    domain_rows = []
    for dname, s_aa, e_aa in subdomains:
        ns_alleles = 0
        syn_alleles = 0
        ns_occ = 0
        syn_occ = 0
        seen_ins_anchors = set()

        for c, dpos, is_ins in col_map:
            if not (s_aa <= dpos <= e_aa):
                continue
            ref_c = ref_cds[c * 3 : c * 3 + 3]
            if is_ins:
                ins_sids = [s for s in all_pot if codon_seqs[s][c * 3 : c * 3 + 3] != "---"]
                if ins_sids and dpos not in seen_ins_anchors:
                    seen_ins_anchors.add(dpos)
                    ns_alleles += 1
                    ns_occ += len(ins_sids)
                continue

            ref_aa = CODON_AA.get(ref_c, "-")
            cods = [codon_seqs[s][c * 3 : c * 3 + 3] for s in all_pot]
            valid = [x for x in cods if x in S_SITES]
            aas = {CODON_AA[x] for x in valid}
            has_gap = any(x == "---" for x in cods)

            ns_alleles += len([a for a in aas if a != ref_aa]) + (1 if has_gap else 0)
            syn_alleles += max(0, len(set(valid)) - len(aas))

            for x in cods:
                if x == "---":
                    ns_occ += 1
                elif x in S_SITES:
                    aa = CODON_AA[x]
                    if aa != ref_aa:
                        ns_occ += 1
                    elif x != ref_c:
                        syn_occ += 1

        domain_rows.append(dict(
            dominio=dname,
            aa_start=s_aa,
            aa_end=e_aa,
            ns_alleles=ns_alleles,
            syn_alleles=syn_alleles,
            ns_occ=ns_occ,
            syn_occ=syn_occ,
        ))

    with open(out_domain_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["dominio", "aa_start", "aa_end", "ns_alleles", "syn_alleles", "ns_occ", "syn_occ"])
        w.writeheader()
        w.writerows(domain_rows)


def build_ploidy_and_metadata(
    phylogeo_tsv: Path,
    cohort_csv: Path,
    out_ploidy_csv: Path,
    out_master_csv: Path,
):
    """Export master metadata CSV and ploidy-annotated geographic CSV with anti-overlap jitter."""
    cohort_extra = {}
    with open(cohort_csv, newline="") as fh:
        for r in csv.DictReader(fh):
            cohort_extra[r["sample_id"]] = r

    phy_rows = list(csv.DictReader(open(phylogeo_tsv, newline=""), delimiter="\t"))

    master_fields = [
        "sample_id", "species", "cultivar_or_line", "broad_class", "group", "region", "country",
        "latitude", "longitude", "data_type", "data_source", "assembly_accession", "assembly_level",
        "contig", "genomic_coords", "strand", "cds_len_bp", "pep_len_aa", "haplotype",
        "nt_identity_vs_DM", "snps_vs_DM", "indel_nt_vs_DM", "nonsyn_aa_vs_DM", "indel_aa_vs_DM",
    ]
    with open(out_master_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=master_fields)
        w.writeheader()
        for r in phy_rows:
            sid = r["sample_id"]
            ce = cohort_extra.get(sid, {})
            w.writerow({
                "sample_id": sid,
                "species": r["species"],
                "cultivar_or_line": r["cultivar"],
                "broad_class": r["broad_class"],
                "group": r["group"],
                "region": r["region"],
                "country": r["country"],
                "latitude": r["latitude"],
                "longitude": r["longitude"],
                "data_type": ce.get("data_type", "Genomic_Assembly"),
                "data_source": ce.get("data_source", "NCBI_RefSeq_Reference" if "Ref" in sid else "Genomic_Cohort"),
                "assembly_accession": r["assembly_accession"],
                "assembly_level": ce.get("assembly_level", "Chromosome"),
                "contig": r["contig"],
                "genomic_coords": r["genomic_coords"],
                "strand": r["strand"],
                "cds_len_bp": r["cds_len_bp"],
                "pep_len_aa": r["pep_len_aa"],
                "haplotype": r["haplotype"],
                "nt_identity_vs_DM": r["nt_identity_vs_DM"],
                "snps_vs_DM": r["snps_vs_DM"],
                "indel_nt_vs_DM": r["indel_nt_vs_DM"],
                "nonsyn_aa_vs_DM": r["nonsyn_aa_vs_DM"],
                "indel_aa_vs_DM": r["indel_aa_vs_DM"],
            })

    coord_seen = Counter()
    ploidy_fields = [
        "sample_id", "species", "cultivar_or_line", "broad_class", "country", "region",
        "longitud_raw", "latitud_raw", "longitud", "latitud", "ploidia", "haplotype",
    ]
    with open(out_ploidy_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ploidy_fields)
        w.writeheader()
        for r in phy_rows:
            try:
                lon_raw = float(r["longitude"])
                lat_raw = float(r["latitude"])
            except (ValueError, TypeError):
                continue
            if math.isnan(lon_raw) or math.isnan(lat_raw):
                continue
            ckey = (round(lon_raw, 2), round(lat_raw, 2))
            k = coord_seen[ckey]
            coord_seen[ckey] += 1
            if k == 0:
                lon_j, lat_j = lon_raw, lat_raw
            else:
                ang = k * 2.39996
                rad = min(1.8, 0.35 * math.sqrt(k))
                lon_j = round(lon_raw + rad * math.cos(ang), 4)
                lat_j = round(lat_raw + rad * math.sin(ang) * 0.75, 4)

            ploidia = infer_ploidy(r["species"], r["group"], r["broad_class"], r["cultivar"])
            w.writerow({
                "sample_id": r["sample_id"],
                "species": r["species"],
                "cultivar_or_line": r["cultivar"],
                "broad_class": r["broad_class"],
                "country": r["country"],
                "region": r["region"],
                "longitud_raw": lon_raw,
                "latitud_raw": lat_raw,
                "longitud": lon_j,
                "latitud": lat_j,
                "ploidia": ploidia,
                "haplotype": r["haplotype"],
            })


def mcdonald_kreitman_test(codon_seqs: dict[str, str], dm_cols: list[int], ingroup_ids: list[str], outgroup_id: str):
    """Compute gene-wide McDonald-Kreitman counts (Pn, Ps, Dn, Ds), DoS, and Fisher exact p-value."""
    if not outgroup_id or outgroup_id not in codon_seqs or len(ingroup_ids) < 2:
        return dict(Pn="NA", Ps="NA", Dn="NA", Ds="NA", DoS="NA", fisher_p="NA")

    out_seq = codon_seqs[outgroup_id]
    Pn = Ps = Dn = Ds = 0.0
    for c in dm_cols:
        out_c = out_seq[c * 3 : c * 3 + 3]
        if out_c not in S_SITES:
            continue
        in_cods = [codon_seqs[s][c * 3 : c * 3 + 3] for s in ingroup_ids if codon_seqs[s][c * 3 : c * 3 + 3] in S_SITES]
        if len(in_cods) < 2:
            continue
        uniq_in = set(in_cods)
        if len(uniq_in) == 1:
            fixed_c = next(iter(uniq_in))
            if fixed_c != out_c:
                sd, nd = ng86_codon_diffs(fixed_c, out_c)
                Ds += sd
                Dn += nd
        else:
            # Polymorphic within ingroup: count derived changes relative to majority/ancestral codon
            anchor = out_c if out_c in uniq_in else Counter(in_cods).most_common(1)[0][0]
            for alt_c in uniq_in:
                if alt_c == anchor:
                    continue
                sd, nd = ng86_codon_diffs(anchor, alt_c)
                Ps += sd
                Pn += nd

    pn_i, ps_i, dn_i, ds_i = int(round(Pn)), int(round(Ps)), int(round(Dn)), int(round(Ds))
    if (dn_i + ds_i) > 0 and (pn_i + ps_i) > 0:
        dos = (dn_i / (dn_i + ds_i)) - (pn_i / (pn_i + ps_i))
        _, pval = stats.fisher_exact([[dn_i, ds_i], [pn_i, ps_i]])
        return dict(Pn=pn_i, Ps=ps_i, Dn=dn_i, Ds=ds_i, DoS=round(dos, 4), fisher_p=f"{pval:.4g}")
    return dict(Pn=pn_i, Ps=ps_i, Dn=dn_i, Ds=ds_i, DoS="NA", fisher_p="NA")


def normalize_cultivar_key(species: str, cultivar: str) -> tuple[str, str]:
    """Collapse phased haplotype suffixes or accession numbers in cultivar name for deduplicated sensitivity check."""
    c = (cultivar or "").strip().lower()
    c = re.sub(r"\s*\((hap\d+|h\d+|\d{4}|ref)\)\s*$", "", c)
    c = re.sub(r"[\s_\-]+", " ", c).strip()
    return ((species or "").strip().lower(), c)


def build_popgen_summary(
    codon_seqs: dict[str, str],
    dm_cols: list[int],
    phylogeo_tsv: Path,
    outgroup_id: str,
    out_tsv: Path,
):
    """Compute gene-wide population genetics metrics across Petota subsets + cultivar-deduplicated check."""
    phy_rows = list(csv.DictReader(open(phylogeo_tsv, newline=""), delimiter="\t"))
    by_sid = {r["sample_id"]: r for r in phy_rows}

    def ref_slice(sid: str) -> str:
        s = codon_seqs[sid]
        return "".join(s[c * 3 : c * 3 + 3] for c in dm_cols)

    all_ids = [r["sample_id"] for r in phy_rows if r["sample_id"] in codon_seqs and r["sample_id"] != outgroup_id]
    wild_ids = [s for s in all_ids if by_sid[s]["broad_class"] == "Wild"]
    cult_all_ids = [s for s in all_ids if by_sid[s]["broad_class"] != "Wild"]
    andean_ids = [s for s in all_ids if by_sid[s]["broad_class"] == "Cultivated_Andean"]
    global_ids = [s for s in all_ids if by_sid[s]["broad_class"] == "Cultivated_Global"]

    # Deduplicated sensitivity set: 1 representative per (species, base cultivar)
    seen_cult = set()
    dedup_ids = []
    for s in all_ids:
        r = by_sid[s]
        key = normalize_cultivar_key(r["species"], r["cultivar"])
        if key not in seen_cult:
            seen_cult.add(key)
            dedup_ids.append(s)

    wild_sliced = [ref_slice(s) for s in wild_ids]
    subsets = [
        ("All_Petota", all_ids),
        ("All_Petota_Dedup_Cultivar", dedup_ids),
        ("Wild", wild_ids),
        ("Cultivated_All", cult_all_ids),
        ("Cultivated_Andean", andean_ids),
        ("Cultivated_Global", global_ids),
    ]

    summary_rows = []
    for label, id_list in subsets:
        if len(id_list) < 2:
            continue
        sliced = [ref_slice(s) for s in id_list]
        S, theta_kb, pi_kb, taj_d, usable = pop_window_stats(sliced)
        hap_counts = Counter(codon_seqs[s] for s in id_list)
        n = len(id_list)
        h = len(hap_counts)
        hd = (n / (n - 1.0)) * (1.0 - sum((c / n) ** 2 for c in hap_counts.values())) if n > 1 else 0.0
        fst_w = hudson_fst(sliced, wild_sliced) if (label not in ("Wild", "All_Petota", "All_Petota_Dedup_Cultivar") and wild_sliced) else float("nan")
        mk = mcdonald_kreitman_test(codon_seqs, dm_cols, id_list, outgroup_id)
        summary_rows.append(dict(
            subset=label,
            n_seqs=n,
            usable_nt_sites=usable,
            segregating_sites_S=S,
            haplotypes_h=h,
            haplotype_diversity_Hd=round(hd, 4),
            pi_per_kb=round(pi_kb, 4),
            theta_W_per_kb=round(theta_kb, 4),
            tajima_D=round(taj_d, 4),
            fst_vs_wild=round(fst_w, 4) if not math.isnan(fst_w) else "NA",
            MK_Pn=mk["Pn"],
            MK_Ps=mk["Ps"],
            MK_Dn=mk["Dn"],
            MK_Ds=mk["Ds"],
            MK_DoS=mk["DoS"],
            MK_fisher_p=mk["fisher_p"],
        ))

    fields = [
        "subset", "n_seqs", "usable_nt_sites", "segregating_sites_S", "haplotypes_h",
        "haplotype_diversity_Hd", "pi_per_kb", "theta_W_per_kb", "tajima_D", "fst_vs_wild",
        "MK_Pn", "MK_Ps", "MK_Dn", "MK_Ds", "MK_DoS", "MK_fisher_p",
    ]
    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)


def main():
    ap = argparse.ArgumentParser(description="Prepare R plotting datasets & gene-wide popgen summary from Nextflow outputs.")
    ap.add_argument("--cohort-csv", required=True)
    ap.add_argument("--codon-aln", required=True)
    ap.add_argument("--pep-aln", required=True)
    ap.add_argument("--phylogeo-tsv", required=True)
    ap.add_argument("--gene-name", default="GAME9")
    ap.add_argument("--domains-tsv", default="", help="Optional TSV defining functional domains/subdomains")
    ap.add_argument("--window-codons", type=int, default=0, help="Sliding window width in codons (0=auto)")
    ap.add_argument("--step-codons", type=int, default=0, help="Sliding window step in codons (0=auto)")
    ap.add_argument("--ref-id", default="StGAME9_Ref_DM_PER")
    ap.add_argument("--outgroup-id", default="SlJRE4_Outgroup_Tomato")
    args = ap.parse_args()

    gene = args.gene_name
    gene_lc = gene.lower()

    codon_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(args.codon_aln, "fasta")}
    pep_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(args.pep_aln, "fasta")}
    if args.ref_id not in codon_seqs:
        raise SystemExit(f"[ERROR] Reference ID '{args.ref_id}' not found in {args.codon_aln}")

    broad_class = {args.ref_id: "Cultivated_Andean"}
    with open(args.cohort_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            broad_class[row["sample_id"]] = row.get("broad_class", "Cultivated_Global")

    potato_ids = [s for s in codon_seqs if s != args.outgroup_id]
    wild_ids = [s for s in potato_ids if broad_class.get(s) == "Wild"]
    dom_ids = [s for s in potato_ids if broad_class.get(s) != "Wild"]

    ref_cds = codon_seqs[args.ref_id]
    dm_cols = [c for c in range(len(ref_cds) // 3) if ref_cds[c * 3 : c * 3 + 3] != "---"]
    dom_path = Path(args.domains_tsv) if args.domains_tsv else None
    subdomains = load_subdomains_tsv(dom_path, len(dm_cols))

    build_sliding_window(
        codon_seqs, dm_cols, dom_ids, wild_ids,
        Path(f"{gene_lc}_sliding_window_popgen.tsv"),
        win_codons=args.window_codons, step_codons=args.step_codons,
    )
    build_lollipop_and_domains(
        codon_seqs, pep_seqs, args.ref_id, dom_ids, wild_ids, subdomains,
        Path(f"{gene_lc}_lollipop_variants.csv"), Path(f"{gene_lc}_domain_variants.csv"),
    )
    build_ploidy_and_metadata(
        Path(args.phylogeo_tsv), Path(args.cohort_csv),
        Path(f"{gene_lc}_ploidy_geo.csv"), Path(f"{gene}_master_samples_metadata.csv"),
    )
    build_popgen_summary(
        codon_seqs, dm_cols, Path(args.phylogeo_tsv), args.outgroup_id,
        Path(f"{gene}_popgen_summary.tsv"),
    )
    print(f"[OK] Prepared R graphics & popgen datasets for {gene}: {len(potato_ids)} Petota sequences ({len(dom_ids)} Dom, {len(wild_ids)} Wild).")


if __name__ == "__main__":
    main()
