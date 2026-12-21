#!/usr/bin/env python3
"""Separate annotation gaps from gene differences: transfer KOs within orthogroups, then rescore KEGG modules.

A strain gets KO k by transfer when it has >= 1 gene in a group in which >= MIN_SUPPORT strains have a member that
eggNOG assigned k (default 8 of 16). The raw KO matrix (eggNOG assignments only) is Analysis/matrices/ko_genes.tsv.
Outputs (Analysis/matrices/):
  ko_presence_transferred.tsv      KO x strain, 1 = assigned by eggNOG or by transfer
  ko_transfer_calls.tsv            every transferred KO: group, strain, KO, support (strains with the KO in the group)
  module_completeness_transferred.tsv, module_variation_transferred.tsv
Usage: /usr/bin/python3.12 06_ko_transfer_in_groups.py <Orthogroups.tsv or Refined_SOGs.tsv> [MIN_SUPPORT]
Caveat: transfer assumes a gene in the same group has the same function. For paralog-rich groups that can be wrong,
so only groups that are single-copy in >= 75 % of strains are used.
"""
import sys, os, collections
import pandas as pd

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
SUF = os.environ.get("KO_SUFFIX", "")
MAT = M + "/Analysis/matrices/"
path = sys.argv[1]; MIN_SUPPORT = int(sys.argv[2]) if len(sys.argv) > 2 else 8
og = pd.read_csv(path, sep="\t", index_col=0, dtype=str).fillna("")
strains = [c for c in og.columns if c != "Af293"]
eg = pd.read_parquet(M + "/BFD_run/tables/eggnog.parquet", columns=["protein_id", "kegg_ko"])
kos = {}
for p, v in zip(eg["protein_id"], eg["kegg_ko"]):
    if v and v != "-": kos[p] = {t.replace("ko:", "") for t in v.split(",") if t and t != "-"}
if SUF == "_union":   # add significant KofamScan hits (Analysis/kofamscan/kofam_gene_ko.tsv.gz) to the per-gene KO sets
    kf = pd.read_csv(M + "/Analysis/kofamscan/kofam_gene_ko.tsv.gz", sep="\t")
    for g, k in zip(kf["gene"], kf["KO"]): kos.setdefault(g, set()).add(k)
raw = pd.read_csv(MAT + f"ko_genes{SUF}.tsv", sep="\t", index_col=0)
pres = (raw > 0).astype(int)
calls = []; sup_by_group = {}
for g, row in og[strains].iterrows():
    members = {s: [x for x in row[s].split(", ") if x] for s in strains}
    have = [s for s in strains if members[s]]
    if len(have) < MIN_SUPPORT: continue
    if sum(1 for s in have if len(members[s]) == 1) < 0.75 * len(have): continue     # paralog-rich group
    sup = collections.defaultdict(set)
    for s in have:
        for p in members[s]:
            for k in kos.get(p, ()): sup[k].add(s)
    sup_by_group[g] = {k: len(ss) for k, ss in sup.items() if len(ss) >= MIN_SUPPORT}
    for k, ss in sup.items():
        if len(ss) < MIN_SUPPORT: continue
        for s in have:
            if s not in ss: calls.append((g, s, k, len(ss)))
# genes present in the genome but without a gene model (miniprot check, 07_absence_check.py)
AB = M + "/Analysis/absence/absence_calls.tsv"
if os.path.exists(AB):
    ab = pd.read_csv(AB, sep="\t"); ab = ab[ab["call"] == "present_unannotated"]
    for g, s_ in zip(ab["group"], ab["strain"]):
        for k, n in sup_by_group.get(g, {}).items(): calls.append((g, s_, k, n))
    print("added", sum(1 for g in ab["group"] if sup_by_group.get(g)), "unannotated-gene calls from the genome check")
tc = pd.DataFrame(calls, columns=["group", "strain", "ko", "support"])
tc.to_csv(MAT + f"ko_transfer_calls{SUF}.tsv", sep="\t", index=False)
for g, s, k, _ in calls:
    if k not in pres.index: pres.loc[k] = 0
    pres.loc[k, s] = 1
pres.sort_index().to_csv(MAT + f"ko_presence_transferred{SUF}.tsv", sep="\t")
print(f"transfer calls: {len(tc)}; strains: {tc['strain'].nunique()}; KOs touched: {tc['ko'].nunique()}")
print(tc.groupby("strain").size().sort_values(ascending=False).to_string())
# module rescoring: reuse the module logic from 03 by importing it as a module
import importlib.util, os
spec = importlib.util.spec_from_file_location("m03", M + "/scripts/03_kegg_module_completeness.py")
src = open(M + "/scripts/03_kegg_module_completeness.py").read().split("rows, miss = {}, []")[0]
ns = {"__name__": "m03"}; exec(compile(src, "m03", "exec"), ns)
rows = {}
for m in ns["mods"]:
    if m not in ns["defs"]: continue
    rows[m] = {s: ns["completeness"](ns["defs"][m], set(pres.index[pres[s] > 0]))[0] for s in strains}
df = pd.DataFrame(rows).T; df.insert(0, "name", [ns["names"].get(m, "") for m in df.index])
df.to_csv(MAT + f"module_completeness_transferred{SUF}.tsv", sep="\t", float_format="%.3f")
v = pd.DataFrame({"name": df["name"], "min": df[strains].min(axis=1), "max": df[strains].max(axis=1)}); v["range"] = v["max"] - v["min"]
v.to_csv(MAT + f"module_variation_transferred{SUF}.tsv", sep="\t", float_format="%.3f")
old = pd.read_csv(MAT + f"module_variation{SUF}.tsv", sep="\t", index_col=0)
print(f"modules differing among strains: raw {int((old['range'] > 0).sum())} -> after transfer {int((v['range'] > 0).sum())}")
print(v[v["range"] > 0].sort_values("range", ascending=False).to_string())
