#!/usr/bin/env python3
"""
Back-translate a MAFFT protein multiple sequence alignment (MSA) into an exact
codon-aware nucleotide alignment using the corresponding unaligned CDS sequences.
Removes terminal stop codons so IQ-TREE2 codon/nucleotide substitution models run cleanly.
"""

import argparse
import sys
from Bio import SeqIO


def clean_cds(seq_str: str) -> str:
    s = seq_str.upper().replace("-", "").replace(" ", "")
    if len(s) >= 3 and s[-3:] in {"TAA", "TAG", "TGA"}:
        s = s[:-3]
    return s


def main():
    ap = argparse.ArgumentParser(description="Codon back-translation from protein MSA.")
    ap.add_argument("--pep-aln", required=True, help="Aligned protein FASTA from MAFFT")
    ap.add_argument("--cds-fasta", required=True, help="Unaligned combined CDS FASTA")
    ap.add_argument("--out-codon-aln", required=True, help="Output codon-aligned FASTA")
    args = ap.parse_args()

    cds_dict = {}
    for rec in SeqIO.parse(args.cds_fasta, "fasta"):
        cds_dict[rec.id] = clean_cds(str(rec.seq))

    with open(args.out_codon_aln, "w") as out_fh:
        for pep_rec in SeqIO.parse(args.pep_aln, "fasta"):
            sid = pep_rec.id
            if sid not in cds_dict:
                sys.exit(f"[ERROR] Sequence {sid} missing from CDS FASTA")
            cds_seq = cds_dict[sid]
            pep_aln_str = str(pep_rec.seq)
            ungapped_aa_len = len(pep_aln_str.replace("-", "").replace("*", ""))
            if len(cds_seq) != ungapped_aa_len * 3:
                sys.exit(
                    f"[ERROR] Length mismatch for {sid}: CDS={len(cds_seq)} bp vs PEP={ungapped_aa_len} aa"
                )

            codons = []
            idx = 0
            for aa in pep_aln_str:
                if aa == "-":
                    codons.append("---")
                elif aa == "*":
                    continue
                else:
                    codons.append(cds_seq[idx : idx + 3])
                    idx += 3
            codon_aln_seq = "".join(codons)
            out_fh.write(f">{sid}\n{codon_aln_seq}\n")


if __name__ == "__main__":
    main()
