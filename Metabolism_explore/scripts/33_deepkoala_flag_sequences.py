#!/usr/bin/python3.12
"""Sequence comparison of the proteins behind the four DeepKOALA lineage 3 KO flags.
Input: Analysis/deepkoala/ko_flag_check/<KO>_members.tsv (from 32_deepkoala_flag_check.py), pep/<strain>.proteins.fa
For each KO: group member sequences (identical sequences collapse), report length, which strains share each
variant, and global alignment (BLOSUM62, gap open -10, extend -0.5) identity of each lineage 3 variant to each
lineage 1/2 variant, plus the substitutions/indels. Output: Analysis/deepkoala/ko_flag_check/flag_sequence_comparison.tsv
and <KO>_variants.fa."""
import pandas as pd
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from pathlib import Path

M = Path("/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore")
D = M / "Analysis/deepkoala/ko_flag_check"
al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score, al.mode = -10, -0.5, "global"
seqs = {}
for f in (M / "pep").glob("*.proteins.fa"):
    for r in SeqIO.parse(f, "fasta"):
        seqs[r.id] = str(r.seq).rstrip("*")
rows = []
for ko in ["K06422", "K06910", "K07209", "K27387"]:
    m = pd.read_csv(D / f"{ko}_members.tsv", sep="\t")
    var = {}
    for _, r in m.iterrows():
        var.setdefault(seqs[r.protein], []).append((r.strain, r.lineage))
    with open(D / f"{ko}_variants.fa", "w") as fo:
        for i, (s, who) in enumerate(var.items(), 1):
            fo.write(f">{ko}_v{i} lineages={sorted({l for _, l in who})} strains={','.join(x for x, _ in who)}\n{s}\n")
    names = {s: f"v{i}" for i, s in enumerate(var, 1)}
    l3 = [s for s, who in var.items() if all(l == 3 for _, l in who)]
    oth = [s for s, who in var.items() if all(l != 3 for _, l in who)]
    mixed = [s for s, who in var.items() if len({l == 3 for _, l in who}) > 1]
    for a in l3:
        for b in oth:
            aln = al.align(a, b)[0]
            ident = sum(1 for (s1, e1), (s2, e2) in zip(*aln.aligned) for x, y in zip(a[s1:e1], b[s2:e2]) if x == y)
            sub, ins, dele = [], 0, 0
            rows.append(dict(KO=ko, n_variants=len(var), L3_variant=names[a], L3_len=len(a), other_variant=names[b], other_len=len(b),
                             other_strains=",".join(x for x, _ in var[b]), identical_residues=ident,
                             pct_identity_of_longer=round(100 * ident / max(len(a), len(b)), 2),
                             n_substitutions=sum(1 for (s1, e1), (s2, e2) in zip(*aln.aligned) for x, y in zip(a[s1:e1], b[s2:e2]) if x != y),
                             length_diff=len(a) - len(b), variant_mixed_lineages=len(mixed)))
out = pd.DataFrame(rows)
out.to_csv(D / "flag_sequence_comparison.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.to_string(index=False))
