#!/usr/bin/env python3
"""Genome-level check of absences: is a gene missing from a strain, or only missing from its annotation?

prep  : python3.12 07_absence_check.py prep <Orthogroups.tsv>
        Picks one query protein per group that is not present in all 16 strains (longest member) and writes
        Analysis/absence/queries.faa (header >GROUP|PROTEIN) and queries_meta.tsv.
map   : run via run_absence_miniprot.sh (miniprot, queries -> each strain genome; GFF in Analysis/absence/map/)
parse : python3.12 07_absence_check.py parse <Orthogroups.tsv>
        For each (group, strain with no member) classify the best miniprot alignment:
          absent                 no alignment with identity >= 0.35 and query coverage >= 0.5
          weak_hit               alignment below the 'present' thresholds (identity < 0.6 or coverage < 0.7)
          present_unannotated    identity >= 0.6, coverage >= 0.7, no annotated gene overlaps the hit
          hit_in_other_gene      same thresholds, hit overlaps an annotated gene (likely a split group / paralog call)
        Output: Analysis/absence/absence_calls.tsv and absence_summary.tsv
Thresholds are screening values, not validated. Run without -I (pandas).
"""
import os, sys, re, collections
import pandas as pd

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
A = M + "/Analysis/absence/"; os.makedirs(A + "map", exist_ok=True)
mode, ogf = sys.argv[1], sys.argv[2]
og = pd.read_csv(ogf, sep="\t", index_col=0, dtype=str).fillna("")
strains = [c for c in og.columns if c != "Af293"]

def fasta(p):
    d, k = {}, None
    for l in open(p):
        if l[0] == ">": k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {a: "".join(b) for a, b in d.items()}

if mode == "prep":
    prot = {}
    for s in strains: prot.update(fasta(f"{M}/Orthology/input/{s}.fa"))
    rows = []
    with open(A + "queries.faa", "w") as o:
        for g, r in og.iterrows():
            mem = {s: [x for x in r[s].split(", ") if x] for s in strains}
            if all(mem[s] for s in strains): continue
            best = max((x for s in strains for x in mem[s]), key=lambda x: len(prot[x]), default=None)
            if best is None: continue                      # group only in Af293
            o.write(f">{g}|{best}\n{prot[best]}\n")
            rows.append((g, best, len(prot[best]), sum(1 for s in strains if mem[s])))
    pd.DataFrame(rows, columns=["group", "query", "qlen", "n_strains"]).to_csv(A + "queries_meta.tsv", sep="\t", index=False)
    print(len(rows), "query proteins")
elif mode == "parse":
    meta = pd.read_csv(A + "queries_meta.tsv", sep="\t").set_index("group")
    # annotated gene intervals per strain (from the one-transcript GFF3 used for orthology)
    genes = {}
    for s in strains:
        iv = collections.defaultdict(list)
        for l in open(f"{M}/Orthology/gff3/{s}.gff3"):
            if l[0] == "#": continue
            c = l.split("\t")
            if len(c) > 8 and c[2] == "gene": iv[c[0]].append((int(c[3]), int(c[4])))
        for k in iv: iv[k].sort()
        genes[s] = iv
    def overlaps(s, ctg, a, b):
        return any(x <= b and y >= a for x, y in genes[s].get(ctg, ()))
    calls = []
    for s in strains:
        lacking = {g for g in meta.index if not [x for x in og.loc[g, s].split(", ") if x]}
        best = {}
        for l in open(f"{A}map/{s}.gff"):
            c = l.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "mRNA": continue
            a = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
            g = a["Target"].split("|")[0]
            if g not in lacking: continue
            q = a["Target"].split(" "); qs, qe = int(q[1]), int(q[2]); cov = (qe - qs + 1) / meta.loc[g, "qlen"]
            idn = float(a["Identity"]); key = idn * cov
            if g not in best or key > best[g][0]: best[g] = (key, idn, cov, c[0], int(c[3]), int(c[4]))
        for g in lacking:
            if g not in best: calls.append((g, s, "absent", "", "", "", "", "")); continue
            _, idn, cov, ctg, a, b = best[g]
            if idn < 0.35 or cov < 0.5: cl = "absent"
            elif idn < 0.6 or cov < 0.7: cl = "weak_hit"
            else: cl = "hit_in_other_gene" if overlaps(s, ctg, a, b) else "present_unannotated"
            calls.append((g, s, cl, ctg, a, b, round(idn, 3), round(cov, 3)))
    d = pd.DataFrame(calls, columns=["group", "strain", "call", "contig", "start", "end", "identity", "query_cov"])
    d["query"] = d["group"].map(meta["query"]); d["n_strains_with_member"] = d["group"].map(meta["n_strains"])
    d.to_csv(A + "absence_calls.tsv", sep="\t", index=False)
    t = d.groupby(["strain", "call"]).size().unstack(fill_value=0); t.to_csv(A + "absence_summary.tsv", sep="\t")
    print(t.to_string()); print("\nall:", d["call"].value_counts().to_dict())
