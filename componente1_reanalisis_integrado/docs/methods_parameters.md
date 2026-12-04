# Parameters for the Methods section

Values as run (bash steps verified against the QIIME 2 provenance). R values are set in `config/config.R`.

## Software

QIIME 2 amplicon-2025.10 (framework 2025.10.1) with q2-fondue, q2-cutadapt, q2-dada2 and q2-feature-classifier;
RESCRIPt (classifier built with QIIME 2 2024.5.0); Tax4Fun2 1.1.5 in R 4.3.3 with BLAST+ 2.16.0 (WSL);
R 4.5.3 (Windows) with vegan, ape, phytools, phangorn, geosphere, ggplot2. `sessionInfo.txt` lists the exact versions of each run.

## Reads and denoising (per study, `config/config.sh`)

| Study | Region | Forward primer | Reverse primer | Cutadapt | Trunc F / R | Other |
|---|---|---|---|---|---|---|
| S1 | V4 | GTGYCAGCMGCCGCGGTAA | GGACTACHVGGGTWTCTAAT | yes | 225 / 188 | |
| S2 | V3–V4 | CCTAYGGGRBGCASCAG | GGACTACNNGGGTATCTAAT | yes | 221 / 218 | |
| S4 | V3–V4 | CCTAYGGGRBGCASCAG | GGACTACNNGGGTATCTAAT | yes | 281 / 240 | |
| S5 | V3–V4 | ACTCCTACGGGAGGCAGCAG | GGACTACHVGGGTWTCTAAT | yes | 271 / 257 | maxEE 5 |
| S6 | V4–V5 | GTGCCAGCMGCCGCGGTAA | CCGYCAATTYMTTTRAGTTT | yes | 276 / 275 | |
| S7 | V5–V6 | CMGGATTAGATACCCKGG | AGGGTTGCGCTCGTTG | no (deposited without primers) | 288 / 252 | maxEE 5, trim left R 20 |
| S8 | V3–V4 | CCTAYGGGGYGCWGCAG | GACTACNVGGGTMTCTAATCC | no (deposited without primers) | 296 / 268 | trim left 3 / 3 |
| S9 | V3–V4 | CCTACGGGNGGWGCAG | GACTACHVGGGTATCTAATCC | yes | 255 / 235 | maxEE 8, truncQ 2 |
| S10_KWONG_A | V4 | GTGYCAGCMGCCGCGGTA | GGACTACHVGGGTWTCTAAT | yes | 102 / 215 | |
| S10_KWONG_WK | V4 | GTGCCAGCMGCCGCGGTAA | GGACTACHVGGGTWTCTAAT | no (deposited without primers) | 240 / 140 | maxEE 5, trim left F 10 |
| S11 | V3–V4 | CCTAYGGGRBGCASCAG | GGACTACNNGGGTATCTAAT | yes | 279 / 270 | |

DADA2 defaults: maxEE 2, truncQ 2, minimum overlap 8. PRJNA309422 (Kwong et al. 2017) was split into
S10_KWONG_A and S10_KWONG_WK by primer set and host.

## Taxonomy

Naive Bayes classifier on full-length SILVA 138.1 SSURef_NR99 (RESCRIPt: culled at 5 degenerate bases / homopolymers
> 8; minimum length 900/1200/1400 bp for Archaea/Bacteria/Eukaryota; dereplicated). BEExact assignment used when its
confidence ≥ 0.80, SILVA otherwise. Non-bacterial, mitochondrial, chloroplast and unassigned ASVs removed;
counts collapsed to genus (level 6).

## Dataset (D1, D3)

524 samples with a genus table and metadata; kept if ≥ 1000 reads were assigned to a bacterial genus;
S7_81 removed (100 % *Brucella*) → 509 samples. Relative abundance = genus counts / reads assigned to a genus.
Coordinates: SRA `lat_lon`, or the locality given in the paper (S4, S9, S11). S5 (centre of a ~167 × 198 km range)
and the 11 Australian samples (no coordinates) are excluded from geographic analyses → 465 samples.

## Statistics

| Analysis | Settings |
|---|---|
| PERMANOVA | `adonis2`, Bray–Curtis, `by = "margin"`, 9999 permutations (also with permutations restricted within study) |
| Ordination | PCoA (`cmdscale`); NMDS k = 2 and 3, `trymax = 100` |
| Alpha diversity | Shannon H′ and evenness on genus counts (no rarefaction); Kruskal–Wallis, Dunn (Bonferroni) |
| Core | presence > 0.1 %; genus present in a host species if in ≥ 50 % of its samples; host species with ≥ 2 samples; Universal ≥ 75 %, Extended ≥ 50 %, Accessory ≥ 25 % of host species |
| Phylosymbiosis | Host-genus mean profiles, Sørensen; nodal host distance; Haversine between host-genus centroids; Pearson Mantel and partial Mantel, 9999 permutations |
| Phylogenetic signal | Blomberg's K (9999 randomizations) and Pagel's λ (likelihood-ratio test) of mean relative abundance ×100 per host genus; Grafen branch lengths |
| Gains/losses | Presence in a host genus if ≥ 50 % of its samples > 0.1 %; MPR (phangorn); ties counted as absent |
| Function | Tax4Fun2 1.1.5, Ref99NR, identity ≥ 0.97, copy-number and pathway normalization; 23 KEGG level-2 categories removed; Bray–Curtis |
| Function vs taxonomy | PERMANOVA R² (Sørensen, Bray–Curtis, functional) by continent, host genus, realm; Spearman between dissimilarities |
| Bootstrap | 999 subsamples of ≤ 15 samples per host genus; partial Mantel with 99 permutations; taxonomic and functional on the same subsamples |
| Barriers | Binary realm matrix; partial Mantel barrier | distance and distance | barrier, 9999 permutations |
| Randomness | `set.seed(123)` before each random procedure |
