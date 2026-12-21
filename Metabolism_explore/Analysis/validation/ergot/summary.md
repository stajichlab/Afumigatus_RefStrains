# Ergot-alkaloid (fumigaclavine) cluster in eAF1560 — genome-level check (2026-12-21)

Flag from KEGG modules (Analysis/matrices/module_completeness.tsv): eAF1560 lacks KOs K18884 (easF), K17746 (easD),
K19183 (easG), K19184 (fgaAT); M00963 = 0.33 and M00964 = 0.50 against 1.0 in the other 15 strains.

Method: miniprot (0.2-r116) maps the first 20 47_10 proteins (V6Z79_000001..000020; cluster = 000002..000012) to each genome.
Controls: 47_10 20/20 mapped; A1163 20/20 mapped (DS499595.1, 4.71-4.76 Mb, 93-100 % identity).
eAF1560: 9 of 20 mapped. Proteins 000013..000020 map on scaffold_2 at 4,665,639-4,684,419 with 91-99 % identity.
000012 maps at 52 % identity (a paralog, not the cluster gene). Proteins 000001..000011 have no hit.

scaffold_2 is 4,685,192 bp, has no N, starts and ends with telomere repeats. The conserved genes end 773 bp before the end.
Reading: in eAF1560 the chromosome end is telomere-capped directly after gene 000013, so the ~28 kb cluster region of other
strains is absent. This is consistent with a deletion. It is not shown to be real: no read-level check yet (long-read
coverage over the junction would settle it). Other strains put this region at a chromosome end too (47_10: CM079222.1 5-52 kb).

Files: query_47_10_first20.faa, map_<strain>.gff, run_miniprot.sh
