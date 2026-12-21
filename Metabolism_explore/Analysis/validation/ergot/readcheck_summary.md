# Read-level check of the eAF1560 ergot-type cluster deletion
Job 33422119 (run_readcheck.sh). Reads: eAF1560 Nanopore (data/Nanopore/eAF1560_nanopore.fastq.gz). minimap2 2.30 map-ont, primary alignments, samtools depth.

## eAF1560 reads on the 47_10 genome (cluster present in 47_10, CM079222.1 starts with the cluster)
- Genome median depth 84 (mean 80.7).
- CM079222.1 0-2 kb: 0. 2-31 kb: about 2 (bins 1.6-2.7). From 32 kb: 33.5, then 62-96 (flank 60-110 kb: mean 83.8).
- So depth drops from about 84 to about 2 across the ~29 kb that holds the cluster genes (miniprot: V6Z79_000002-000012 at about 6-45 kb in an earlier cluster definition; the coverage step is at about 31-32 kb). The low depth is not zero. I did not trace the source of the residual reads (paralogous or low-identity alignments are possible).
- 736 reads with primary alignments overlap CM079222.1:5000-52000 (this includes the 30-52 kb part with normal depth).

## eAF1560 reads on the eAF1560 genome
- Median depth 85. scaffold_2 (4,685,192 bp): mean depth 82.6 (4.60-4.64 Mb), 86.9 (4.64-4.665 Mb), 70.9 (4.665-4.685 Mb), 53.5 over the last 200 bp (minimum 18). No coverage gap up to the scaffold end. This agrees with a continuous chromosome end with no assembly gap.

## Reading
The reads support absence of the ~29 kb cluster region in eAF1560 (depth about 2% of the genome median versus normal flanks) and a continuous scaffold end. This is one strain's reads mapped to one reference. I did not look at the junction reads one by one or confirm the telomere repeat on individual reads.

## Reads at the scaffold_2 end (job 33425878, eAF1560 reads on the eAF1560 genome)
- 204 primary alignments overlap the last 5 kb of scaffold_2 (4,685,192 bp). 42 of them reach within 50 bp of the end. In 17 of those 42, the terminal 80 bp of the read has at least 3 telomere repeat units (CCCTAA or TTAGGG).
- So single reads run to the chromosome end and carry telomere repeats, which supports a telomere-capped end next to the sequence where the cluster would sit in 47_10. The other 25 end-reaching reads do not show 3 repeat units in their last 80 bp (reads can stop short of the repeat or the repeat count can be lower). I did not check whether the telomere sequence in the assembly itself is complete, and I did not look at reads one by one beyond these counts.
