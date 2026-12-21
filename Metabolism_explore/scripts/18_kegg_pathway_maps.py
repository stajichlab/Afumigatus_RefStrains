#!/usr/bin/env python3
"""KEGG-style pathway maps from KGML layouts (fetched once from the KEGG REST API into Analysis/ref/kegg/kgml).
Each KO box: fill = number of strains with the KO (after KO transfer): dark blue = 16, orange = 1-15, grey = 0 (KO in the map but in no strain);
red outline = gene copy number differs among strains (eggNOG counts); text = strains with the KO. Compounds are drawn as small grey circles. Reaction arrows (substrate to product, from the KGML reaction records) are coloured like the enzyme box (reversible reactions have two heads).
Outputs Analysis/maps/<pathway>.png and Analysis/maps/map_ko_status.tsv."""
import os, re, subprocess, xml.etree.ElementTree as ET
SUF = os.environ.get("KO_SUFFIX", "")  # "_union": use KofamScan+eggNOG KOs and write *_union outputs
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; K = M + "Analysis/ref/kegg/kgml/"; O = M + f"Analysis/maps{SUF}/"; os.makedirs(O, exist_ok=True)
raw = pd.read_csv(M + f"Analysis/matrices/ko_genes{SUF}.tsv", sep="\t", index_col=0); tr = pd.read_csv(M + f"Analysis/matrices/ko_presence_transferred{SUF}.tsv", sep="\t", index_col=0)
pv = pd.read_csv(M + f"Analysis/master/pathway_variation{SUF}.tsv", sep="\t")
paths = list(pv.sort_values("n_varying", ascending=False).head(8).pathway) + ["ko00300", "ko00330", "ko00900"]
paths = list(dict.fromkeys(paths)); rows = []
for p in paths:
    f = K + p + ".xml"
    if not os.path.exists(f):
        subprocess.run(["curl", "-s", "-o", f, f"https://rest.kegg.jp/get/{p}/kgml"], timeout=60)
    try: root = ET.parse(f).getroot()
    except Exception as e: print("skip", p, e); continue
    xs, ys = [], []; pos, st = {}, {}; fig, ax = plt.subplots(figsize=(13, 10)); nvar = 0
    for e in root.findall("entry"):
        g = e.find("graphics")
        if g is None: continue
        x, y, w, h = float(g.get("x")), float(g.get("y")), float(g.get("width")), float(g.get("height")); xs += [x - w / 2, x + w / 2]; ys += [y - h / 2, y + h / 2]
        pos[e.get("id")] = (x, y)
        if e.get("type") == "ortholog":
            kos = [k.replace("ko:", "") for k in e.get("name").split()]
            n = max([int((tr.reindex([k]).fillna(0).iloc[0] > 0).sum()) for k in kos]); cn = [raw.reindex([k]).fillna(0).iloc[0] for k in kos]
            varies = any(c.nunique() > 1 for c in cn) and n > 0
            col = "#08306b" if n == 16 else ("#f39c12" if n > 0 else "#d9d9d9")
            ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=col, edgecolor="#c0392b" if varies else "#555555", linewidth=2.4 if varies else 0.6))
            ax.text(x, y, g.get("name", "").split(",")[0][:10], ha="center", va="center", fontsize=4.2, color="white" if n == 16 else "black")
            if varies or 0 < n < 16: ax.text(x, y + h / 2 + 4, f"{n}/16", ha="center", va="top", fontsize=4.5, color="#c0392b")
            st[e.get("id")] = (n, bool(varies)); rows.append((p, e.get("name"), n, bool(varies)))
        elif e.get("type") == "compound": ax.add_patch(Circle((x, y), 3.5, facecolor="#bbbbbb", edgecolor="none"))
        elif e.get("type") == "map": ax.text(x, y, g.get("name", "")[:24], ha="center", va="center", fontsize=4.5, style="italic", color="#2c3e50")
    # reaction arrows (KGML <reaction>): substrate -> product, coloured by the status of the enzyme box with the same id; both directions for reversible reactions
    for r in root.findall("reaction"):
        n_, v_ = st.get(r.get("id"), (None, False)); c_ = "#08306b" if n_ == 16 else ("#f39c12" if n_ else "#9e9e9e")
        for sb in r.findall("substrate"):
            for pr in r.findall("product"):
                if sb.get("id") in pos and pr.get("id") in pos:
                    ax.annotate("", xy=pos[pr.get("id")], xytext=pos[sb.get("id")], zorder=1, arrowprops=dict(arrowstyle="<|-|>" if r.get("type") == "reversible" else "-|>", color=c_, lw=0.7, shrinkA=3, shrinkB=3, mutation_scale=5))
    ax.set_xlim(min(xs) - 10, max(xs) + 10); ax.set_ylim(max(ys) + 10, min(ys) - 10); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(f"{p} {root.get('title')}: strains with the KO (blue = 16, orange = 1-15, grey = none; red outline = copy number differs; arrows = KGML reactions)", fontsize=8)
    fig.savefig(O + p + ".png", dpi=170, bbox_inches="tight"); plt.close(fig)
pd.DataFrame(rows, columns=["pathway", "kgml_entry_KOs", "n_strains_with_KO", "copy_number_varies"]).to_csv(O + "map_ko_status.tsv", sep="\t", index=False)
print(len(paths), "maps;", len(rows), "KO boxes;", sum(r[3] for r in rows), "with copy-number variation;", sum(1 for r in rows if 0 < r[2] < 16), "present in 1-15 strains")
