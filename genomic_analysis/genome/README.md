# Reference genomes

**Custom *Drosophila* genome.** dm6 in which the histone locus repeats are replaced by a single instance of the ~5 kb consensus repeat unit, followed by unspecified bases (N) so that chr2L downstream of the histone locus keeps the dm6 coordinates (Methods, "CUT&RUN data processing"). Reads from the ~110 histone repeats therefore pile up on one repeat unit.

The FASTA files are larger than GitHub's limit for files in a repository and are attached to this repository (timotheelionnet/Pol2ClustersEggChamber) as release `genome-v1`:

| File | Description | md5 (uncompressed FASTA) |
|---|---|---|
| `dm6_histone_consensus_masked.fa.gz` (+ `.fai`) | genome used for the alignments in step 1 (Bowtie2 index `dm6_histone_consensus_masked`) | `2e301ffe073b6ad32af9aa91622a1943` |
| `dm6_histone_consensus.fa.gz` (+ `.fai`) | the same genome without additional masking | `8d5c534224e351d710083fd4b3b04cdf` |
| `md5sums.txt` | checksums of the compressed files and indexes | |

The two FASTA files have the same sequences, lengths and histone locus, except for 4,655 positions between chr2L:5,055,257 and chr3R:9,154,659 that are N in `dm6_histone_consensus_masked`.

Download, check and index:

```
gh release download genome-v1 --repo timotheelionnet/Pol2ClustersEggChamber
md5sum -c md5sums.txt          # on macOS: md5 -r <file>
gunzip dm6_histone_consensus_masked.fa.gz
bowtie2-build dm6_histone_consensus_masked.fa resources/dm6_histone_consensus_masked
```

*E. coli* spike-in reference: *E. coli* K-12 MG1655, RefSeq NC_000913.3. Gene annotation: Ensembl `Drosophila_melanogaster.BDGP6.32.110.gtf`.
