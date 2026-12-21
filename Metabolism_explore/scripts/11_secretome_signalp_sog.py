#!/usr/bin/env python3
"""Add SignalP 6 to the secretome calls (read from BFD_run/results/function/signalp, not the pending merge) and find SOGs whose
secretion status differs among strains. TargetP is not included (its COMMIT/merge is still pending).
Outputs Analysis/secretome/: signalp_per_strain.tsv, secretome_sog_discordance.tsv (SOGs with 'secreted' in 1..15 of strains present, consensus = DeepLoc SP & Phobius SP & soluble; SignalP SP given separately).
"""
import glob, gzip, re, collections
import pandas as pd
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/secretome/"
sig = {}
for f in glob.glob(M + "BFD_run/results/function/signalp/*/*.signalp.results.txt.gz"):
    for l in gzip.open(f, "rt"):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t"); sig[c[0].split(" ")[0]] = c[1]
calls = pd.read_csv(O + "secretome_protein_calls.tsv.gz", sep="\t")
calls["sp_signalp"] = calls["protein_id"].map(lambda p: sig.get(p, "NA") not in ("OTHER", "NA"))
calls["has_signalp"] = calls["protein_id"].isin(sig)
t = calls.groupby("strain").agg(genes=("protein_id", "size"), signalp_scored=("has_signalp", "sum"), sp_signalp=("sp_signalp", "sum"), consensus=("secretome_consensus", "sum"))
t["sp_signalp_pct"] = (100 * t.sp_signalp / t.genes).round(2)
t["consensus_and_signalp"] = calls[calls.secretome_consensus & calls.sp_signalp].groupby("strain").size()
t.to_csv(O + "signalp_per_strain.tsv", sep="\t"); print(t.to_string())
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
S = [c for c in sog.columns if c != "Af293"]
sec = dict(zip(calls.protein_id, calls.secretome_consensus)); sps = dict(zip(calls.protein_id, calls.sp_signalp))
sw = pd.read_parquet(M + "BFD_run/tables/swissprot_best.parquet", columns=["protein_id", "protein_name"]).set_index("protein_id")["protein_name"].to_dict()
rows = []
for sid, r in sog[S].iterrows():
    m = {s: [x for x in re.split(r"[,;] *", r[s]) if x] for s in S}; pres = [s for s in S if m[s]]
    if len(pres) < 2: continue
    st = {s: any(sec.get(p, False) for p in m[s]) for s in pres}; n = sum(st.values())
    if 0 < n < len(pres):
        minority = [s for s in pres if st[s]] if n <= len(pres) / 2 else [s for s in pres if not st[s]]
        names = collections.Counter(sw.get(p) for s in pres for p in m[s] if sw.get(p)).most_common(1)
        rows.append((sid, len(pres), n, "secreted_in_minority" if n <= len(pres) / 2 else "secreted_in_majority", ",".join(minority), names[0][0] if names else "",
                     sum(sps.get(p, False) for s in pres for p in m[s])))
d = pd.DataFrame(rows, columns=["SOG", "n_strains_present", "n_secreted", "pattern", "minority_strains", "swissprot", "n_genes_signalp_SP"])
d.sort_values("n_secreted").to_csv(O + "secretome_sog_discordance.tsv", sep="\t", index=False)
print(len(d), "SOGs with discordant secretion status;", d.pattern.value_counts().to_dict())
print("strains most often in the minority:", collections.Counter(s for x in d.minority_strains for s in x.split(",")).most_common(16))
