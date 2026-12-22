#!/usr/bin/python3.12
"""Read support for the K06910 frameshift in the five lineage 3 genomes.
1. Align each lineage 3 gene window (K06910_miniprot_by_strain.tsv) to the 47_10 gene window (global, nucleotide),
   report indels in gene orientation and map them to the strain reference (region.fa) coordinates.
2. At each indel (+/-3 bp) count reads (samtools mpileup, Q0, no BAQ) that agree with the assembly vs show
   a mismatch, deletion or insertion. BAMs: ko_flag_check/reads/<strain>.<tech>.region.bam (run_k06910_readcheck.sh).
Output: ko_flag_check/K06910_frameshift_reads.tsv, K06910_indels_vs_47_10.tsv"""
import re, subprocess
import pandas as pd
from pathlib import Path
from Bio import SeqIO, Align
from Bio.Seq import Seq

M = Path("/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore")
D = M / "Analysis/deepkoala/ko_flag_check"
T = pd.read_csv(D / "K06910_miniprot_by_strain.tsv", sep="\t").set_index("strain")


def window(strain):
    r = T.loc[strain]
    if strain == "47_10":
        g = next(x for x in SeqIO.parse(M / "dna/47_10.genome.fa", "fasta") if x.id == r.contig)
        s = g.seq[r.start - 1:r.end]
        return (s.reverse_complement() if r.strand == "-" else s), None
    rec = next(SeqIO.parse(D / f"reads/{strain}.region.fa", "fasta"))
    a = int(rec.id.split(":")[1].split("-")[0])
    s = rec.seq[r.start - a:r.end - a + 1]
    return (s.reverse_complement() if r.strand == "-" else s), (rec.id, a)


ctrl, _ = window("47_10")
al = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-2, open_gap_score=-8, extend_gap_score=-1)
ind, rows = [], []
for s in ["W72310", "eAF1023", "eAF1090", "eAF1436", "eAF1560"]:
    seq, (rid, a) = window(s)
    r = T.loc[s]
    aln = al.align(str(ctrl), str(seq))[0]
    (cb, sb) = aln.aligned
    # gaps between aligned blocks
    for (c0, c1), (s0, s1), (nc0, nc1), (ns0, ns1) in zip(cb[:-1], sb[:-1], cb[1:], sb[1:]):
        dc, ds = nc0 - c1, ns0 - s1  # nt missing in strain (dc) or extra in strain (ds)
        if dc or ds:
            # strain coordinate (gene orientation offset s1) -> reference coordinate
            off = s1 if ds == 0 else s1
            refpos = (r.start + off) if r.strand == "+" else (r.end - off)
            ind.append(dict(strain=s, strand=r.strand, ctrl_gap_nt=dc, strain_extra_nt=ds, gene_offset=s1, ref_pos=refpos,
                            strain_ctx=str(seq[max(0, s1 - 6):s1 + ds + 6]), ctrl_ctx=str(ctrl[max(0, c1 - 6):c1 + dc + 6])))
pd.DataFrame(ind).to_csv(D / "K06910_indels_vs_47_10.tsv", sep="\t", index=False)
print(pd.DataFrame(ind).to_string(index=False))

for s, tech in [("W72310", "illumina"), ("W72310", "nanopore"), ("eAF1023", "nanopore"), ("eAF1090", "nanopore"), ("eAF1436", "nanopore"), ("eAF1560", "nanopore")]:
    rec = next(SeqIO.parse(D / f"reads/{s}.region.fa", "fasta")); a = int(rec.id.split(":")[1].split("-")[0])
    for g in [x for x in ind if x["strain"] == s and (x["ctrl_gap_nt"] % 3 or x["strain_extra_nt"] % 3)]:
        p = g["ref_pos"] - a + 1  # 1-based in region.fa
        for q in range(p - 3, p + 4):
            out = subprocess.run(["samtools", "mpileup", "-Q0", "-B", "-d", "100000", "-f", str(D / f"reads/{s}.region.fa"), "-r", f"{rec.id}:{q}-{q}",
                                  str(D / f"reads/{s}.{tech}.region.bam")], capture_output=True, text=True).stdout.split("\t")
            if len(out) < 5:
                continue
            depth, bases = int(out[3]), out[4]
            ref = out[2].upper()
            match = len(re.findall(r"[.,]", bases)); mism = len(re.findall(r"[ACGTacgt]", re.sub(r"[+-]\d+[ACGTNacgtn]+", "", bases)))
            dele = bases.count("*") + bases.count("#"); ins = len(re.findall(r"\+\d+", bases)); dels = len(re.findall(r"-\d+", bases))
            rows.append(dict(strain=s, tech=tech, indel_ref_pos=g["ref_pos"], pos=q + a - 1, rel=q - p, ref=ref, depth=depth,
                             agree=match, mismatch=mism, deletion=dele, ins_after=ins, del_after=dels,
                             frac_agree=round(match / depth, 3) if depth else None))
R = pd.DataFrame(rows); R.to_csv(D / "K06910_frameshift_reads.tsv", sep="\t", index=False)
print(R.to_string(index=False))
