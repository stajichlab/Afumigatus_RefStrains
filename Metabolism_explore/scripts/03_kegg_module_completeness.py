#!/usr/bin/env python3
"""KEGG module completeness per strain from eggNOG KOs.

Inputs : Analysis/matrices/ko_genes.tsv (genes per KO per strain), Analysis/ref/kegg/{ko_module,module_names}.tsv
Fetches module definitions from the KEGG REST service once (cached in Analysis/ref/kegg/module_definitions.txt).
A module step is satisfied by KO presence (>= 1 gene). Grammar used (KEGG DEFINITION):
  space = next step (AND), comma = alternative (OR), plus = complex subunits (AND),
  minus prefix = non-essential (ignored), parentheses group the same grammar.
Completeness = satisfied steps / steps.
Outputs: Analysis/matrices/module_completeness.tsv, module_missing_kos.tsv, module_variation.tsv
Caveat: a KO that eggNOG did not assign counts as missing. A varying module is a candidate, not a finding.
Run: /usr/bin/python3.12 03_kegg_module_completeness.py  (needs pandas; do not use -I)
"""
import os, re, time, urllib.request
SUF = os.environ.get("KO_SUFFIX", "")  # e.g. "_union" reads ko_genes_union.tsv and writes module_*_union.tsv
import pandas as pd

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
REF, MAT = M + "/Analysis/ref/kegg/", M + "/Analysis/matrices/"
ko = pd.read_csv(MAT + f"ko_genes{SUF}.tsv", sep="\t", index_col=0)
strains = list(ko.columns)
km = pd.read_csv(REF + "ko_module.tsv", sep="\t", header=None, names=["ko", "module"])
km["ko"] = km["ko"].str.replace("ko:", ""); km["module"] = km["module"].str.replace("md:", "")
names = dict(l.rstrip("\n").split("\t", 1) for l in open(REF + "module_names.tsv"))
mods = sorted(set(km.loc[km["ko"].isin(ko.index), "module"]))
DEFS = REF + "module_definitions.txt"
if not os.path.exists(DEFS):
    with open(DEFS, "w") as o:
        for i in range(0, len(mods), 10):
            u = "https://rest.kegg.jp/get/" + "+".join(mods[i:i + 10])
            o.write(urllib.request.urlopen(u, timeout=60).read().decode()); time.sleep(1)
defs, cur = {}, None
for l in open(DEFS):
    if l.startswith("ENTRY"): cur = l.split()[1]
    elif l.startswith("DEFINITION") and cur: defs[cur] = l[12:].strip()
    elif l.startswith("///"): cur = None

def split_top(s, seps):
    """split s on characters in seps that are outside parentheses"""
    out, depth, buf = [], 0, ""
    for ch in s:
        if ch == "(": depth += 1
        elif ch == ")": depth -= 1
        if ch in seps and depth == 0: out.append(buf); buf = ""
        else: buf += ch
    out.append(buf); return [x for x in out if x != ""]

def sat(expr, have):           # one "step" expression
    alts = split_top(expr, ",")
    return any(all(atom(a, have) for a in split_top(alt, "+")) for alt in alts)

def atom(a, have):
    a = a.strip()
    if a.startswith("-"): return True                # non-essential
    if a.startswith("("):
        inner = a[1:-1]
        return all(sat(st, have) for st in split_top(inner, " "))
    return a in have

def completeness(defn, have):
    steps = [s for s in split_top(defn, " ") if not s.startswith("-")]
    if not steps: return float("nan"), []
    ok = [sat(s, have) for s in steps]
    return sum(ok) / len(steps), [s for s, k in zip(steps, ok) if not k]

rows, miss = {}, []
for m in mods:
    if m not in defs: continue
    comp = {}
    for s in strains:
        have = set(ko.index[ko[s] > 0])
        c, bad = completeness(defs[m], have); comp[s] = c
        if bad: miss.append((m, s, ";".join(bad)))
    rows[m] = comp
df = pd.DataFrame(rows).T
df.insert(0, "name", [names.get(m, "") for m in df.index])
df.to_csv(MAT + f"module_completeness{SUF}.tsv", sep="\t", float_format="%.3f")
pd.DataFrame(miss, columns=["module", "strain", "unsatisfied_steps"]).to_csv(MAT + f"module_missing_steps{SUF}.tsv", sep="\t", index=False)
v = df[strains]; var = pd.DataFrame({"name": df["name"], "min": v.min(axis=1), "max": v.max(axis=1)})
var["range"] = var["max"] - var["min"]; var.to_csv(MAT + f"module_variation{SUF}.tsv", sep="\t", float_format="%.3f")
print(f"{len(df)} modules scored; {(var['range'] > 0).sum()} differ among strains; {(var['range'] >= 0.2).sum()} differ by >= 0.2")
print(var.sort_values("range", ascending=False).head(15).to_string())
