#!/usr/bin/python3.12
"""Gain/loss polarity of non-core SOGs with 11 Aspergillus outgroups (6 close = section Fumigati, 5 deep = other sections).
Input : Analysis/gain_loss_multi/noncore_vs_outgroups.tsv.gz (run_multi_outgroup.sh; diamond, e<=1e-10, one hit per species kept)
        Analysis/gain_loss_multi/outgroups.tsv, Analysis/master/sog_polarity.tsv (one-outgroup result, script 20),
        Analysis/absence/absence_calls.tsv (miniprot genome check), Analysis/lineage3/SOG_differing_annotated.tsv
Homolog call per species: pident >= 40 and query coverage >= 50% (same as script 20); sensitivity: pident >= 30.
Categories (non-core SOG = present in 1-15 of 16 strains):
  ancestral_close_and_deep : homolog in >=1 close and >=1 deep outgroup  -> gene predates the section; absence in a strain is a loss
  ancestral_close_only     : homolog in >=1 close, none deep             -> present in section Fumigati ancestor; absence is a loss (or gain at the section root)
  deep_only                : homolog in >=1 deep, none close             -> patchy: loss in section ancestor with retention in some A. fumigatus, or horizontal transfer
  no_outgroup_homolog      : none                                        -> consistent with gain on the A. fumigatus branch (or annotation miss in all 11)
Outputs in Analysis/gain_loss_multi/: sog_polarity_multi.tsv, polarity_summary_by_frequency.tsv, confirmed_losses_per_strain_multi.tsv,
polarity_old_vs_new.tsv, lineage3_polarity.tsv, fig_gain_loss_multi.png. Run: /usr/bin/python3.12 35_gain_loss_multi_outgroup.py (no -I)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/"
G = M + "gain_loss_multi/"
og = pd.read_csv(G + "outgroups.tsv", sep="\t")
CLOSE, DEEP = list(og[og.tier == "close"].code), list(og[og.tier == "deep"].code)
h = pd.read_csv(G + "noncore_vs_outgroups.tsv.gz", sep="\t", names=["q", "s", "pident", "length", "qlen", "slen", "evalue", "bitscore"])
h["SOG"] = h.q.str.split("|").str[0]
h["sp"] = h.s.str.split("|").str[0]
h["cov"] = h.length / h.qlen
base = pd.read_csv(M + "master/sog_polarity.tsv", sep="\t")
S = ["47_10", "47_4", "A1163", "ATCC_13073", "ATCC_42202", "ATCC_46645", "B5233", "D141", "H237", "S02_30", "TP9", "W72310", "eAF1023", "eAF1090", "eAF1436", "eAF1560"]


def call(h, pid):
    x = h[(h.pident >= pid) & (h["cov"] >= 0.5)]
    best = x.sort_values("bitscore", ascending=False).drop_duplicates(["SOG", "sp"])
    return best.groupby("SOG")["sp"].apply(lambda v: ",".join(sorted(v)))


def classify(sps):
    sps = set(sps.split(",")) if isinstance(sps, str) and sps else set()
    c, d = len(sps & set(CLOSE)), len(sps & set(DEEP))
    cat = ("ancestral_close_and_deep" if c and d else "ancestral_close_only" if c else "deep_only" if d else "no_outgroup_homolog")
    return c, d, cat


for tag, pid in (("", 40), ("_pid30", 30)):
    hits = call(h, pid)
    base["outgroup_hits" + tag] = base.SOG.map(hits).fillna("")
    r = base["outgroup_hits" + tag].map(classify)
    base["n_close" + tag] = [x[0] for x in r]
    base["n_deep" + tag] = [x[1] for x in r]
    base["category" + tag] = [x[2] for x in r]
base.to_csv(G + "sog_polarity_multi.tsv", sep="\t", index=False)

CATS = ["ancestral_close_and_deep", "ancestral_close_only", "deep_only", "no_outgroup_homolog"]
COL = ["#1b7837", "#7fbf7b", "#e08214", "#7f7f7f"]
base["bin"] = pd.cut(base.n_strains, [0, 1, 4, 8, 12, 14, 15], labels=["1", "2-4", "5-8", "9-12", "13-14", "15"])
tab = base.groupby(["bin", "category"], observed=False).size().unstack(fill_value=0).reindex(columns=CATS, fill_value=0)
tab = tab[tab.sum(axis=1) > 0]
tab.to_csv(G + "polarity_summary_by_frequency.tsv", sep="\t")
tot = base.category.value_counts().reindex(CATS, fill_value=0)
print("non-core SOGs:", len(base)); print(tot.to_string()); print(tab.to_string())
print("sensitivity pident>=30:", base.category_pid30.value_counts().reindex(CATS, fill_value=0).to_dict())
old = pd.crosstab(base.polarity, base.category); old.to_csv(G + "polarity_old_vs_new.tsv", sep="\t"); print(old.to_string())
# per-species hit counts
sp_hits = pd.Series([s for x in base.outgroup_hits for s in x.split(",") if s]).value_counts().reindex(CLOSE + DEEP, fill_value=0)
print("non-core SOGs with a homolog per outgroup:", sp_hits.to_dict())

# confirmed losses per strain by category (miniprot genome check, as in script 20)
ab = pd.read_csv(M + "absence/absence_calls.tsv", sep="\t")
absent = set(zip(ab[ab.call == "absent"].group, ab[ab.call == "absent"].strain))
rows = []
for _, r in base.iterrows():
    for s in (r.strains_lacking.split(",") if isinstance(r.strains_lacking, str) else []):
        rows.append((r.SOG, s, r.category, (r.OG, s) in absent))
L = pd.DataFrame(rows, columns=["SOG", "strain", "category", "confirmed_absent"])
conf = L[L.confirmed_absent].groupby(["strain", "category"]).size().unstack(fill_value=0).reindex(index=S, columns=CATS, fill_value=0)
conf["total_confirmed"] = conf.sum(axis=1)
anc = conf[["ancestral_close_and_deep", "ancestral_close_only"]].sum(axis=1)
conf["confirmed_losses_ancestral"] = anc
conf.to_csv(G + "confirmed_losses_per_strain_multi.tsv", sep="\t"); print(conf.to_string())

# lineage 3 SOGs
d = pd.read_csv(M + "lineage3/SOG_differing_annotated.tsv", sep="\t")
d = d.merge(base[["SOG", "category", "outgroup_hits", "n_close", "n_deep"]], on="SOG", how="left")
lt = d.groupby(["contrast", "direction", "category"], dropna=False).size().unstack(fill_value=0)
lt.to_csv(G + "lineage3_polarity.tsv", sep="\t"); print(lt.to_string())

fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
tab.plot(kind="bar", stacked=True, color=COL, ax=ax[0], width=0.8)
ax[0].legend(fontsize=7, loc="upper right")
ax[0].set_xlabel("strains with the SOG (of 16)"); ax[0].set_ylabel("non-core SOGs"); ax[0].tick_params(axis="x", rotation=0)
ax[0].set_title("Outgroup support by SOG frequency (11 outgroups)")
conf[CATS].plot(kind="bar", stacked=True, color=COL, ax=ax[1], width=0.8, legend=False)
ax[1].set_ylabel("genome-confirmed absences"); ax[1].set_title("Confirmed absences per strain by outgroup category")
ax[1].tick_params(axis="x", rotation=60)
fig.tight_layout(); fig.savefig(G + "fig_gain_loss_multi.png", dpi=200)
