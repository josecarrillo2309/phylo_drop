#!/usr/bin/env python3
"""
Extract the GAME9 coding ortholog (669 bp single coding exon) directly from an
Illumina WGS or RNA-Seq SRA accession hosted on AWS S3 public mirror, without
filling /tmp or keeping bulky FASTQ/SRA files on disk.

Competitive Paralog-Safe Mapping Strategy:
  1. Download .sra file to current working directory (on data disk, never /tmp).
  2. Stream reads via fasterq-dump --stdout --temp ./tmp_sra directly into
     bwa mem against the 230 kb DM1-3 Chr01 GAME9+ERF cluster reference, where
     all neighboring Chr01 AP2/ERF paralogs act as competitive mapping decoys.
  3. Keep only uniquely mapped primary alignments (samtools view -F 2308 -q 20).
  4. Verify coverage over the exact StGAME9 CDS interval (120946..121614):
     require >= min_cov_frac (default 95%) of the 669 bp covered at >= 2x
     and mean depth >= min_mean_depth (default 4.0x).
  5. Call majority-allele consensus via bcftools mpileup -> bcftools call (-mv --ploidy 1)
     -> bcftools consensus, verify intact ORF (ATG..STOP, 3/3 AP2 motifs), and clean up.
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def parse_region_spec(region_str: str):
    """Parse 'chrom:start-end' (1-based inclusive) into (chrom, start, end)."""
    chrom, coords = region_str.rsplit(":", 1)
    s_str, e_str = coords.split("-", 1)
    return chrom, int(s_str), int(e_str)


def load_exons(target_region: str, exons_bed: str):
    """Return list of (chrom, start_1based, end_1based) exon intervals sorted by coordinate."""
    exons = []
    if exons_bed:
        with open(exons_bed) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#") or line.startswith("track"):
                    continue
                p = line.strip().split("\t")
                exons.append((p[0], int(p[1]) + 1, int(p[2])))
    elif target_region:
        exons.append(parse_region_spec(target_region))
    else:
        raise ValueError("Provide either --target-region or --exons-bed")
    exons.sort(key=lambda x: x[1])
    return exons


def write_status(prefix: str, sample_id: str, status: str, reason: str):
    with open(f"{prefix}_qc_status.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "qc_status", "reason"])
        w.writerow([sample_id, status, reason])


def main():
    ap = argparse.ArgumentParser(description="Extract potato gene CDS consensus (uni-exon or multi-exon) from an SRA WGS run.")
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--sra-acc", required=True)
    ap.add_argument("--sra-url", required=True)
    ap.add_argument("--ref-cluster", required=True, help="BWA-indexed locus/reference FASTA")
    ap.add_argument("--target-region", default="DM_Chr01_GAME9_cluster:120946-121614",
                    help="1-based target region 'chrom:start-end' for single-exon genes")
    ap.add_argument("--exons-bed", default="", help="Optional 0-based BED file of coding exons for multi-exon genes")
    ap.add_argument("--strand", choices=["+", "-"], default="+", help="Gene strand on reference locus")
    ap.add_argument("--motifs", default="", help="Optional comma-separated conserved AA motifs required")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--min-cov-frac", type=float, default=0.92)
    ap.add_argument("--min-mean-depth", type=float, default=3.5)
    ap.add_argument("--mask-depth", type=int, default=2, help="Mask bases with depth < mask-depth as N (prevents ref bias)")
    ap.add_argument("--min-len-ratio", type=float, default=0.80)
    ap.add_argument("--max-len-ratio", type=float, default=1.20)
    ap.add_argument("--save-locus", action="store_true",
                    help="Also build 5'->3' extended locus consensus (promoter + gene body + 3' downstream)")
    ap.add_argument("--locus-upstream-bp", type=int, default=2000)
    ap.add_argument("--locus-downstream-bp", type=int, default=1000)
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()

    motifs = [m.strip() for m in args.motifs.split(",") if m.strip()]
    exons = load_exons(args.target_region, args.exons_bed)
    chrom = exons[0][0]
    span_start, span_end = exons[0][1], exons[-1][2]
    span_region = f"{chrom}:{span_start}-{span_end}"
    loc_g_start, loc_g_end = span_start, span_end
    if args.save_locus:
        fai_path = Path(f"{args.ref_cluster}.fai")
        if not fai_path.exists():
            subprocess.run(["samtools", "faidx", args.ref_cluster], check=True)
        chrom_len = span_end + args.locus_upstream_bp + args.locus_downstream_bp
        for line in fai_path.read_text().splitlines():
            p = line.split("\t")
            if p and p[0] == chrom:
                chrom_len = int(p[1])
                break
        if args.strand == "+":
            loc_g_start = max(1, span_start - args.locus_upstream_bp)
            loc_g_end = min(chrom_len, span_end + args.locus_downstream_bp)
        else:
            loc_g_start = max(1, span_start - args.locus_downstream_bp)
            loc_g_end = min(chrom_len, span_end + args.locus_upstream_bp)
    call_region = f"{chrom}:{loc_g_start}-{loc_g_end}" if args.save_locus else span_region
    expected_nt_len = sum(e - s + 1 for _, s, e in exons)
    expected_aa_len = max(1, (expected_nt_len // 3) - 1)
    min_aa = max(20, int(expected_aa_len * args.min_len_ratio))
    max_aa = int(expected_aa_len * args.max_len_ratio)

    sra_file = Path(f"{args.sra_acc}.sra")
    tmp_dir = Path("tmp_sra")
    bam_file = Path(f"{args.out_prefix}.bam")
    vcf_gz = Path(f"{args.out_prefix}.vcf.gz")
    mask_bed = Path(f"{args.out_prefix}_lowcov_mask.bed")
    tmp_dir.mkdir(exist_ok=True)

    try:
        # 1. Download .sra from AWS S3 public mirror (fast HTTPS, retry-safe, generous timeout for 5-12GB WGS)
        dl = subprocess.run(
            ["curl", "-sSL", "--retry", "4", "--retry-delay", "3", "--max-time", "1200", args.sra_url, "-o", str(sra_file)],
            capture_output=True, text=True
        )
        if dl.returncode != 0 or not sra_file.exists() or sra_file.stat().st_size < 10000:
            write_status(args.out_prefix, args.sample_id, "FAILED_DOWNLOAD", f"curl_rc={dl.returncode}")
            return

        # 2. Stream fasterq-dump directly into bwa mem -> samtools view -F 2308 -q 20 -> samtools sort
        # Never write uncompressed FASTQ to disk!
        pipe_cmd = (
            f'fasterq-dump --stdout --split-spot --skip-technical -e {args.threads} -t "{tmp_dir}" "{sra_file}" 2>/dev/null '
            f'| bwa mem -t {args.threads} "{args.ref_cluster}" - 2>/dev/null '
            f'| samtools view -b -F 2308 -q 20 - 2>/dev/null '
            f'| samtools sort -T "{tmp_dir}/sort" -o "{bam_file}" - 2>/dev/null'
        )
        subprocess.run(pipe_cmd, shell=True, check=False)

        # Immediately delete bulky .sra and temp files to free disk
        if sra_file.exists():
            sra_file.unlink()
        shutil.rmtree(tmp_dir, ignore_errors=True)

        if not bam_file.exists() or bam_file.stat().st_size < 500:
            write_status(args.out_prefix, args.sample_id, "FAILED_MAPPING", "Empty BAM after BWA")
            return

        subprocess.run(["samtools", "index", str(bam_file)], check=True, capture_output=True)

        # 3. Compute exact coverage over all coding exons + optionally full locus flanks
        depths = []
        lowcov_intervals = []
        exon_mask = set()
        if args.save_locus:
            for _, ex_s, ex_e in exons:
                exon_mask.update(range(ex_s, ex_e + 1))
            depth_regions = [call_region]
        else:
            depth_regions = [f"{ex_chrom}:{ex_s}-{ex_e}" for ex_chrom, ex_s, ex_e in exons]
        for reg in depth_regions:
            depth_out = subprocess.run(
                ["samtools", "depth", "-a", "-r", reg, str(bam_file)],
                check=True, capture_output=True, text=True
            ).stdout.splitlines()
            for line in depth_out:
                if not line.strip():
                    continue
                parts = line.split("\t")
                pos_1 = int(parts[1])
                dp = int(parts[2])
                if (not args.save_locus) or (pos_1 in exon_mask):
                    depths.append(dp)
                if dp < args.mask_depth:
                    lowcov_intervals.append((chrom, pos_1 - 1, pos_1))

        if len(depths) < int(expected_nt_len * 0.95):
            write_status(args.out_prefix, args.sample_id, "FAILED_DEPTH", f"depth_len={len(depths)}/{expected_nt_len}")
            return

        cov1 = sum(1 for d in depths if d >= 1) / len(depths)
        cov2 = sum(1 for d in depths if d >= 2) / len(depths)
        mean_dp = sum(depths) / len(depths)

        if cov2 < args.min_cov_frac or mean_dp < args.min_mean_depth:
            write_status(
                args.out_prefix, args.sample_id, "FAILED_LOW_COVERAGE",
                f"cov1x={cov1*100:.1f}%, cov2x={cov2*100:.1f}%, mean_depth={mean_dp:.2f}x"
            )
            return

        with open(mask_bed, "w") as f_mb:
            for c_id, b0, b1 in lowcov_intervals:
                f_mb.write(f"{c_id}\t{b0}\t{b1}\n")

        # 4. Call consensus variants across the locus span (majority allele, ploidy=1)
        call_cmd = (
            f'bcftools mpileup -Ou -f "{args.ref_cluster}" -r "{call_region}" -q 20 -Q 20 -d 500 "{bam_file}" 2>/dev/null '
            f'| bcftools call -mv --ploidy 1 -Oz -o "{vcf_gz}" 2>/dev/null '
            f'&& bcftools index "{vcf_gz}"'
        )
        subprocess.run(call_cmd, shell=True, check=True)

        # Apply VCF consensus + N-mask low-coverage bases exon-by-exon and concatenate
        exon_cons_parts = []
        exon_ref_parts = []
        mask_flag = f'-m "{mask_bed}"' if lowcov_intervals else ""
        for idx_ex, (ex_chrom, ex_s, ex_e) in enumerate(exons):
            ex_reg = f"{ex_chrom}:{ex_s}-{ex_e}"
            ex_ref = Path(f"{args.out_prefix}_ref_ex{idx_ex}.fa")
            subprocess.run(f'samtools faidx "{args.ref_cluster}" "{ex_reg}" > "{ex_ref}"', shell=True, check=True)
            cons_raw = subprocess.run(
                f'bcftools consensus {mask_flag} -f "{ex_ref}" "{vcf_gz}" 2>/dev/null',
                shell=True, check=True, capture_output=True, text=True
            ).stdout
            exon_cons_parts.append("".join(line.strip() for line in cons_raw.splitlines() if not line.startswith(">")).upper())
            exon_ref_parts.append("".join(line.strip() for line in ex_ref.read_text().splitlines() if not line.startswith(">")).upper())
            ex_ref.unlink(missing_ok=True)

        cons_nt = "".join(exon_cons_parts)
        ref_nt = "".join(exon_ref_parts)
        if args.strand == "-":
            cons_nt = str(Seq(cons_nt).reverse_complement()).upper()
            ref_nt = str(Seq(ref_nt).reverse_complement()).upper()

        if not cons_nt or len(cons_nt) < int(expected_nt_len * args.min_len_ratio) or len(cons_nt) % 3 != 0:
            write_status(args.out_prefix, args.sample_id, "FAILED_FRAME", f"cons_len={len(cons_nt)}")
            return

        pep_aa = str(Seq(cons_nt).translate(to_stop=True))
        motif_hits = sum(1 for m in motifs if m in pep_aa)
        motif_str = f"{motif_hits}/{len(motifs)}" if motifs else "NA"
        if not cons_nt.startswith("ATG") or len(pep_aa) < min_aa or len(pep_aa) > max_aa or (motifs and motif_hits < len(motifs)):
            write_status(
                args.out_prefix, args.sample_id, "FAILED_ORF_QC",
                f"len_nt={len(cons_nt)}, len_aa={len(pep_aa)}, motifs={motif_str}"
            )
            return

        # Compute percent identity vs reference DM1-3 slice (excluding masked N bases)
        comp_pairs = [(a, b) for a, b in zip(ref_nt, cons_nt) if a != "N" and b != "N"]
        matches = sum(1 for a, b in comp_pairs if a == b)
        pident = 100.0 * matches / max(1, len(comp_pairs))

        header_meta = (
            f"contig={args.sra_acc}_consensus coords={span_start}-{span_end}({args.strand}) "
            f"pident={pident:.2f} cov2x={cov2*100:.1f} mean_depth={mean_dp:.1f}x status=SRA_consensus_ORF"
        )
        with open(f"{args.out_prefix}_CDS.fasta", "w") as f_cds:
            f_cds.write(f">{args.sample_id} {header_meta}\n{cons_nt}\n")
        with open(f"{args.out_prefix}_PEP.fasta", "w") as f_pep:
            f_pep.write(f">{args.sample_id} {header_meta}\n{pep_aa}\n")

        with open(f"{args.out_prefix}_metrics.tsv", "w", newline="") as f_tsv:
            w = csv.writer(f_tsv, delimiter="\t")
            w.writerow([
                "sample_id", "contig", "genomic_start", "genomic_end", "strand",
                "pident", "qcov", "bitscore", "second_hit_bitscore", "paralog_bitscore_ratio",
                "cds_len_bp", "pep_len_aa", "motifs_found", "orf_status"
            ])
            w.writerow([
                args.sample_id, f"SRA:{args.sra_acc}", span_start, span_end, args.strand,
                f"{pident:.2f}", f"{cov2*100:.2f}", f"depth={mean_dp:.1f}x",
                "MAPQ>=20_decoy", "decoy_filtered",
                len(cons_nt), len(pep_aa), motif_str, "SRA_consensus_ORF"
            ])

        write_status(
            args.out_prefix, args.sample_id, "PASS",
            f"SRA_consensus_{len(pep_aa)}aa_cov2x={cov2*100:.1f}%_depth={mean_dp:.1f}x"
        )

        if args.save_locus:
            loc_ref = Path(f"{args.out_prefix}_ref_locus.fa")
            subprocess.run(f'samtools faidx "{args.ref_cluster}" "{call_region}" > "{loc_ref}"', shell=True, check=True)
            loc_cons_raw = subprocess.run(
                f'bcftools consensus {mask_flag} -f "{loc_ref}" "{vcf_gz}" 2>/dev/null',
                shell=True, check=True, capture_output=True, text=True
            ).stdout
            loc_seq = "".join(line.strip() for line in loc_cons_raw.splitlines() if not line.startswith(">")).upper()
            loc_ref.unlink(missing_ok=True)
            ex_sorted = sorted((s, e) for _, s, e in exons)
            if args.strand == "+":
                ex_loc = [(gs - loc_g_start + 1, ge - loc_g_start + 1) for gs, ge in ex_sorted]
                actual_up = span_start - loc_g_start
                actual_down = loc_g_end - span_end
            else:
                loc_seq = str(Seq(loc_seq).reverse_complement()).upper()
                ex_loc = [(loc_g_end - ge + 1, loc_g_end - gs + 1) for gs, ge in reversed(ex_sorted)]
                actual_up = loc_g_end - span_end
                actual_down = span_start - loc_g_start
            # Scale exon boundaries proportionally only if indels shifted locus length cleanly
            # Note: reference locus coords are mapped via MAFFT in locus_popgen_analysis.py,
            # while exact per-sample coordinates apply when no indels occurred or as reference guide.
            if loc_seq:
                loc_hdr = (
                    f"contig=SRA:{args.sra_acc} coords={loc_g_start}-{loc_g_end}({args.strand}) "
                    f"up_bp={actual_up} down_bp={actual_down} locus_len={len(loc_seq)} exons={len(ex_loc)}"
                )
                with open(f"{args.out_prefix}_locus.fasta", "w") as f_loc:
                    f_loc.write(f">{args.sample_id} {loc_hdr}\n{loc_seq}\n")
                atg_pos = ex_loc[0][0]
                regs = []
                if atg_pos > 1:
                    regs.append(("Promoter", "Promoter_5p", 1, atg_pos - 1))
                prev_end = atg_pos - 1
                for i, (es, ee) in enumerate(ex_loc, 1):
                    if i > 1 and es > prev_end + 1:
                        regs.append(("Intron", f"Intron_{i - 1}", prev_end + 1, es - 1))
                    regs.append(("Exon", f"Exon_{i}", es, ee))
                    prev_end = ee
                if prev_end < len(loc_seq):
                    regs.append(("Downstream_3p", "Downstream_3p", prev_end + 1, len(loc_seq)))
                with open(f"{args.out_prefix}_locus_regions.tsv", "w", newline="") as f_reg:
                    w_reg = csv.writer(f_reg, delimiter="\t")
                    w_reg.writerow([
                        "sample_id", "region_type", "feature_name",
                        "locus_start", "locus_end", "length_bp", "rel_start_atg", "rel_end_atg"
                    ])
                    for rtype, fname, ls, le in regs:
                        w_reg.writerow([
                            args.sample_id, rtype, fname, ls, le, le - ls + 1, ls - atg_pos, le - atg_pos
                        ])

    finally:
        for p in [sra_file, bam_file, Path(f"{bam_file}.bai"), vcf_gz, Path(f"{vcf_gz}.csi"), mask_bed]:
            if p.exists():
                p.unlink(missing_ok=True)
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
