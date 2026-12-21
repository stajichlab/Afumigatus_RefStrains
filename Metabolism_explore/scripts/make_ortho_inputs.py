#!/usr/bin/env python3
"""Build Orthology/ inputs: one transcript per gene (longest CDS) for the 16 strains + Af293 reference.

Strain transcript IDs come from BFD_run_antismash/input/gff3 (pruned by prune_gff_one_transcript.py;
mRNA ID == protein ID in pep/). Writes:
  Orthology/input/<name>.fa      protein FASTA, header = ID only (OrthoFinder input)
  Orthology/cds/<name>.cds.fa    CDS FASTA for the same IDs
  Orthology/gff3/<name>.gff3     GFF3 for BED conversion (pruned strain GFF3 or FungiDB Af293)
Run: /usr/bin/python3.12 -I make_ortho_inputs.py
"""
import os, re, shutil
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
AF = "/bigdata/stajichlab/shared/projects/Population_Genomics/Afumigatus_Global/genome"
O = M + "/Orthology"
for d in ("input", "cds", "gff3"): os.makedirs(f"{O}/{d}", exist_ok=True)
def fa(p):
    d, k = {}, None
    for l in open(p):
        if l[0] == ">": k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {a: "".join(b) for a, b in d.items()}
def wr(p, ids, seqs):
    miss = [i for i in ids if i not in seqs]
    with open(p, "w") as o:
        for i in ids:
            if i in seqs:
                s = seqs[i].rstrip("*").replace("*", "X"); o.write(f">{i}\n" + "\n".join(s[j:j+60] for j in range(0, len(s), 60)) + "\n")
    return len(miss)
strains = sorted(f.split(".")[0] for f in os.listdir(M + "/pep"))
for s in strains:
    g = f"{M}/BFD_run_antismash/input/gff3/Aspergillus_fumigatus_{s}.gff3"
    ids = [re.search(r"ID=([^;]+)", l.split("\t")[8]).group(1) for l in open(g) if l[0] != "#" and l.split("\t")[2] == "mRNA"]
    m1 = wr(f"{O}/input/{s}.fa", ids, fa(f"{M}/pep/{s}.proteins.fa"))
    m2 = wr(f"{O}/cds/{s}.cds.fa", ids, fa(f"{M}/cds/{s}.cds-transcripts.fa"))
    shutil.copyfile(g, f"{O}/gff3/{s}.gff3")
    print(s, "transcripts", len(ids), "missing pep", m1, "missing cds", m2)
# Af293 reference (FungiDB-50): ID = first token, e.g. Afu1g00100-T-p1
p = fa(f"{AF}/FungiDB-50_AfumigatusAf293_AnnotatedProteins.fasta")
wr(f"{O}/input/Af293.fa", list(p), p)
shutil.copyfile(f"{AF}/FungiDB-50_AfumigatusAf293.gff", f"{O}/gff3/Af293.gff3")
print("Af293 proteins", len(p))
