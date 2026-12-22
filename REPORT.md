# Phylogenetic Analysis of Selected Bacterial Species Using 16S rRNA Gene Sequences: A Comparative Bioinformatics Approach

**Project Type:** Computer-Based Research Project (B.Sc. Biotechnology / Bioinformatics)  
**Target Microorganisms:** *Escherichia coli*, *Bacillus subtilis*, *Staphylococcus aureus*, *Pseudomonas aeruginosa*, and *Salmonella enterica*  
**Primary Resources & Tools:** NCBI Entrez RefSeq (`nuccore`), NCBI BLAST+ (`BLASTN 2.16.0+` / `em_rrna_pro`), EMBL-EBI Clustal Omega, MEGA Format Export (`.meg`), Python 3.12, Biopython, NumPy, SciPy, Pandas, Matplotlib, Seaborn  

---

## Abstract

Phylogenetic analysis reconstructs evolutionary relationships among organisms from shared molecular characters. In bacterial systematics, the **16S ribosomal RNA (16S rRNA)** gene serves as the primary phylogenetic marker because it combines universally conserved structural regions with nine hypervariable regions (`V1–V9`) that resolve evolutionary divergence across taxonomic ranks. In this study, real near-full-length NCBI RefSeq 16S rRNA sequences (`1,527`–`1,552 bp`) were retrieved for five medically and biotechnologically important bacteria: *Escherichia coli* (`NR_102804.1`), *Bacillus subtilis* (`NR_112116.2`), *Staphylococcus aureus* (`NR_118997.2`), *Pseudomonas aeruginosa* (`NR_117678.1`), and *Salmonella enterica* (`NR_119108.1`).

Sequence identities were independently verified via live `BLASTN 2.16.0+` against `em_rrna_pro` (`100.0%` identity, `100.0%` query coverage, `E = 0.0` across all five queries). Multiple sequence alignment via **EMBL-EBI Clustal Omega** produced a `1,557 bp` alignment containing `1,059` strictly conserved columns (`68.02%`) and `295` parsimony-informative sites, with peak Shannon entropy inside hypervariable region **V3** (`0.9119 bits`, `66.0%` conservation) and **V2** (`0.7691 bits`, `61.6%` conservation). Evolutionary distances were estimated under `p-distance`, Jukes-Cantor (`JC69`), and Kimura 2-Parameter (`K2P`) models, revealing highest similarity between the Enterobacteriaceae sister taxa *E. coli* and *S. enterica* (`97.20%` MSA identity, `K2P = 0.02861`), clear clustering of the Gram-positive Bacillota species *B. subtilis* and *S. aureus* (`91.21%` MSA identity, `K2P = 0.09441`, `Ti/Tv = 2.317`), intermediate divergence for *P. aeruginosa* (`85.27%`–`85.59%` identity to Enterobacteriaceae), and deep inter-phylum divergence (`76.12%`–`78.30%`, `K2P = 0.25732`–`0.28861`). Both **Neighbor-Joining (`1,000` bootstrap replicates)** and exhaustive **Maximum Likelihood under K2P (`500` bootstrap replicates, $\ln L = -4882.0054$, $\hat{\kappa} = 2.2449$)** recovered the exact same biological topology with **`100.0%` bootstrap branch support** on every internal clade.

---

## 1. Research Objectives

1. Retrieve curated, real 16S rRNA gene sequences and taxonomic metadata for five bacterial species from the NCBI Nucleotide (`RefSeq`) database.
2. Verify sequence identity and database provenance using `BLASTn` against prokaryotic ribosomal RNA records and compare local vs. global pairwise alignments.
3. Perform multiple sequence alignment (MSA) using **Clustal Omega** (with `.aln` and MEGA-ready `.meg` exports) to separate conserved priming regions from hypervariable domains (`V1–V9`).
4. Estimate pairwise evolutionary distances using `p-distance`, Jukes-Cantor (`JC69`), and Kimura 2-Parameter (`K2P`) substitution models.
5. Reconstruct phylogenetic trees using **Neighbor-Joining (NJ)**, **UPGMA**, and **Maximum Likelihood (ML)**, and assess branch stability via **bootstrap resampling** (`1,000` NJ/UPGMA replicates; `500` ML replicates).
6. Interpret inferred evolutionary clusters alongside phenotypic attributes (Gram reaction and cell morphology).

---

## 2. Introduction & Target Microorganisms

### 2.1 Why 16S rRNA for Bacterial Phylogenetics?

The bacterial 16S rRNA gene (~1,500 bp) encodes the structural RNA component of the 30S small ribosomal subunit. Because ribosome biogenesis is essential for cellular protein synthesis across all bacteria, 16S rRNA resists horizontal gene transfer and accumulates point mutations slowly over geological timescales. Critically, its secondary structure creates:
- **Conserved domains:** Nearly invariant across bacterial phyla, enabling reliable cross-species alignment and universal PCR primer design.
- **Nine hypervariable regions (`V1–V9`):** Loop and stem segments under relaxed structural constraint whose substitutions distinguish families, genera, and species.

### 2.2 Comparative Phenotypic & Taxonomic Overview of Selected Bacteria

| Bacterium | Gram Reaction | Shape | Strain | Phylum / Class | Family | NCBI RefSeq Accession | Sequence Length (bp) |
| :--- | :---: | :---: | :--- | :--- | :--- | :--- | :---: |
| *Escherichia coli* | Negative | Rod | K-12 substr. MG1655 | Pseudomonadota / Gammaproteobacteria | Enterobacteriaceae | [`NR_102804.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_102804.1) | 1,542 |
| *Bacillus subtilis* | Positive | Rod | IAM 12118 | Bacillota / Bacilli | Bacillaceae | [`NR_112116.2`](https://www.ncbi.nlm.nih.gov/nuccore/NR_112116.2) | 1,550 |
| *Staphylococcus aureus* | Positive | Cocci | ATCC 12600 | Bacillota / Bacilli | Staphylococcaceae | [`NR_118997.2`](https://www.ncbi.nlm.nih.gov/nuccore/NR_118997.2) | 1,552 |
| *Pseudomonas aeruginosa* | Negative | Rod | DSM 50071 | Pseudomonadota / Gammaproteobacteria | Pseudomonadaceae | [`NR_117678.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_117678.1) | 1,527 |
| *Salmonella enterica* | Negative | Rod | subsp. *enterica* serovar Typhimurium ATCC 13311 | Pseudomonadota / Gammaproteobacteria | Enterobacteriaceae | [`NR_119108.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_119108.1) | 1,539 |

---

## 3. Materials & Methods

### 3.1 Data Collection from NCBI Entrez
FASTA and GenBank records were retrieved programmatically from NCBI Entrez (`efetch`, `db=nuccore`) in [src/ncbi_fetch.py](src/ncbi_fetch.py) and archived under [data/raw/fasta/](data/raw/fasta/) and [data/raw/genbank/](data/raw/genbank/), alongside combined multi-FASTA [data/processed/all_16s_rrna.fasta](data/processed/all_16s_rrna.fasta) and [data/processed/species_metadata.csv](data/processed/species_metadata.csv).

### 3.2 Sequence Verification Using BLAST & Pairwise Alignment
1. **Database Verification (`BLASTN 2.16.0+`):** Each sequence was submitted to EMBL-EBI's NCBI BLAST+ service (`ncbiblast`) against the prokaryotic ribosomal RNA database (`em_rrna_pro`, 1,786,331 sequences; 2,121,756,443 bp) to verify taxonomic identity and query coverage.
2. **Pairwise Local vs. Global Alignment:** All $\binom{5}{2} = 10$ unique pairs were compared using Biopython `PairwiseAligner` in both `local` mode (BLASTn-style scoring: match `+2`, mismatch `-3`, gap open `-5`, gap extend `-2`) and `global` Needleman-Wunsch mode (`+2 / -1 / -5 / -1`).

### 3.3 Multiple Sequence Alignment (Clustal Omega & MEGA Export)
Sequences were aligned jointly via the **EMBL-EBI Clustal Omega REST API** (Job ID: `clustalo-R20261222-092059-0564-52100263-p1m`), producing [results/alignment/aligned_16s_rrna.fasta](results/alignment/aligned_16s_rrna.fasta), ClustalW format [results/alignment/aligned_16s_rrna.aln](results/alignment/aligned_16s_rrna.aln), Percent Identity Matrix [results/alignment/clustalo_pim.txt](results/alignment/clustalo_pim.txt), and MEGA-compatible [results/alignment/aligned_16s_rrna.meg](results/alignment/aligned_16s_rrna.meg) (see [docs/MEGA_WORKFLOW_GUIDE.md](docs/MEGA_WORKFLOW_GUIDE.md) for desktop MEGA inspection steps). Sliding-window conservation (`50 bp` window, `10 bp` step) and column Shannon entropy ($H = -\sum p_b \log_2 p_b$) were mapped onto reference bacterial hypervariable coordinates (`V1–V9`).

### 3.4 Evolutionary Distance Models
Over comparable canonical nucleotide positions (`A, C, G, T` present in both sequences; pairwise deletion of gaps and ambiguous `N` bases), three standard distance metrics were computed in [src/phylogeny.py](src/phylogeny.py):
- **Uncorrected p-distance:** $p = 1 - \frac{M}{N_{\text{comp}}}$, where $M$ is identical base count across $N_{\text{comp}}$ comparable sites.
- **Jukes-Cantor (`JC69`):** $d_{\text{JC69}} = -\frac{3}{4} \ln\left(1 - \frac{4}{3} p\right)$ (assumes equal base frequencies and equal substitution rates).
- **Kimura 2-Parameter (`K2P`):** Separates transitions ($P = n_{\text{Ti}} / N_{\text{comp}}$) from transversions ($Q = n_{\text{Tv}} / N_{\text{comp}}$):
  $$d_{\text{K2P}} = -\frac{1}{2} \ln(1 - 2P - Q) - \frac{1}{4} \ln(1 - 2Q)$$

### 3.5 Phylogenetic Tree Construction & Bootstrap Analysis
- **Neighbor-Joining (NJ) & UPGMA:** Reconstructed from the `K2P` distance matrix using `Bio.Phylo.TreeConstruction.DistanceTreeConstructor`, evaluated across **`1,000` non-parametric bootstrap replicates** (sampling alignment columns with replacement, random seed `42`).
- **Maximum Likelihood (ML):** Because an unrooted bifurcating tree on $N = 5$ taxa has exactly $(2N - 5)!! = 15$ distinct topologies, all **15 topologies** were evaluated exhaustively using **Felsenstein's pruning algorithm** under the continuous-time Markov `K2P` substitution model (optimizing all 7 branch lengths and transition/transversion rate parameter $\kappa$ via `scipy.optimize.minimize` with L-BFGS-B). Stability was assessed using **`500` ML bootstrap replicates** across all 15 topologies.

---

## 4. Results

### 4.1 Nucleotide Composition & GC Content

| Species | Accession | Length (bp) | Ambiguous (`N`) | A (%) | T (%) | G (%) | C (%) | GC Content (%) | AT/GC Ratio | Purine/Pyrimidine Ratio |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Bacillus subtilis* | `NR_112116.2` | 1,550 | 0 | 24.77 | 20.13 | 31.61 | 23.48 | **55.10** | 0.815 | 1.293 |
| *Escherichia coli* | `NR_102804.1` | 1,542 | 0 | 25.16 | 20.49 | 31.52 | 22.83 | **54.35** | 0.840 | 1.308 |
| *Salmonella enterica* | `NR_119108.1` | 1,539 | 6 | 25.44 | 20.22 | 31.57 | 22.77 | **54.34** | 0.840 | 1.326 |
| *Pseudomonas aeruginosa* | `NR_117678.1` | 1,527 | 0 | 25.15 | 20.56 | 31.57 | 22.72 | **54.29** | 0.842 | 1.310 |
| *Staphylococcus aureus* | `NR_118997.2` | 1,552 | 0 | 26.87 | 22.10 | 29.19 | 21.84 | **51.03** | 0.960 | 1.276 |

![Nucleotide Composition and GC Content](results/figures/fig1_nucleotide_composition_and_gc.png)

All five bacterial 16S rRNA sequences exhibit strong **purine enrichment (`56.06%`–`57.01%` A+G)** with Guanine (`29.19%`–`31.61%`) as the dominant nucleotide. While the three Gram-negative Gammaproteobacteria cluster tightly in GC content (`54.29%`–`54.35%`), the two Gram-positive Bacillota species diverge substantially (`55.10%` in *B. subtilis* vs. `51.03%` in *S. aureus*), reflecting *S. aureus*'s AT-rich genomic background.

---

### 4.2 BLASTn Sequence Verification & Pairwise Alignment Comparisons

**Table 4.2A. Top BLASTN 2.16.0+ Verification Hits Against `em_rrna_pro`** ([results/tables/ncbi_blastn_top_hits.csv](results/tables/ncbi_blastn_top_hits.csv))

| Query Species | Query Accession | Top Hit Accession | Top Hit Description | Identity (%) | Align Length (bp) | Gaps | Query Coverage (%) | E-value | Bit Score |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| *Escherichia coli* | `NR_102804.1` | `U70214.1:54846..56387:rRNA.1` | *Escherichia coli* 16S rRNA | **100.0** | 1,542 | 0 | **100.0** | `0.0` | 2,782.1 |
| *Bacillus subtilis* | `NR_112116.2` | `ON624342.1:1..1550:rRNA.1` | *Bacillus subtilis* partial 16S ribosomal RNA | **100.0** | 1,550 | 0 | **100.0** | `0.0` | 2,796.5 |
| *Staphylococcus aureus* | `NR_118997.2` | `X68417.1:1..1555:rRNA.1` | *Staphylococcus aureus* 16S ribosomal RNA | **100.0** | 1,552 | 0 | **100.0** | `0.0` | 2,800.1 |
| *Pseudomonas aeruginosa* | `NR_117678.1` | `MN490072.1:1..1527:rRNA.1` | *Pseudomonas aeruginosa* partial 16S ribosomal RNA | **100.0** | 1,527 | 0 | **100.0** | `0.0` | 2,755.0 |
| *Salmonella enterica* | `NR_119108.1` | `X80681.1:1..1540:rRNA.1` | *Salmonella enterica* subsp. *enterica* serovar Typhimurium 16S rRNA | **100.0** | 1,539 | 0 | **100.0** | `0.0` | 2,755.0 |

**Table 4.2B. Pairwise Local (BLASTn-Style) vs. Global Alignment & Substitution Spectrum** ([pairwise_blast_comparison.csv](results/tables/pairwise_blast_comparison.csv), [pairwise_substitution_stats.csv](results/tables/pairwise_substitution_stats.csv))

| Species Pair | Local Identity (%) | Global Full Identity (%) | Local Gaps | Comparable MSA bp | Transitions (`Ti`) | Transversions (`Tv`) | `Ti / Tv` Ratio |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *E. coli* vs *S. enterica* | **96.89** | **96.69** | 4 | 1,533 | 23 | 20 | 1.150 |
| *B. subtilis* vs *S. aureus* | **92.17** | **91.90** | 15 | 1,548 | 95 | 41 | **2.317** |
| *E. coli* vs *P. aeruginosa* | 86.72 | 85.35 | 30 | 1,527 | 105 | 115 | 0.913 |
| *P. aeruginosa* vs *S. enterica* | 86.13 | 84.75 | 30 | 1,521 | 99 | 125 | 0.792 |
| *B. subtilis* vs *P. aeruginosa* | 80.23 | 78.93 | 58 | 1,521 | 154 | 176 | 0.875 |
| *S. aureus* vs *P. aeruginosa* | 79.57 | 78.08 | 62 | 1,522 | 153 | 185 | 0.827 |
| *B. subtilis* vs *S. enterica* | 78.80 | 77.44 | 96 | 1,527 | 160 | 193 | 0.829 |
| *E. coli* vs *B. subtilis* | 78.66 | 77.37 | 92 | 1,536 | 168 | 196 | 0.857 |
| *S. aureus* vs *S. enterica* | 78.53 | 77.68 | 76 | 1,528 | 156 | 198 | 0.788 |
| *E. coli* vs *S. aureus* | 78.42 | 77.64 | 76 | 1,537 | 164 | 203 | 0.808 |

![Pairwise BLASTn Alignment Identity and Substitution Spectrum](results/figures/fig5_blast_local_vs_global_and_titv.png)

Notice the pronounced transition bias within closely related clades—most starkly between *B. subtilis* and *S. aureus* (`95` transitions vs. `41` transversions, `Ti/Tv = 2.317`)—which progressively erodes via saturation and multiple substitutions across deeper inter-phylum comparisons (`Ti/Tv = 0.788–0.875`), motivating use of the **Kimura 2-Parameter (`K2P`)** model.

---

### 4.3 Multiple Sequence Alignment & Conserved vs. Hypervariable Regions (`V1–V9`)

From [results/tables/msa_summary.json](results/tables/msa_summary.json):
- **Alignment engine:** EMBL-EBI Clustal Omega REST API (`clustalo-R20261222-092059-0564-52100263-p1m`)
- **Total aligned length:** `1,557 bp`
- **Strictly conserved columns:** `1,059` (`68.02%`)
- **Variable ungapped columns:** `459` (`29.48%`)
- **Parsimony-informative sites:** `295` | **Singleton variable sites:** `183`
- **Gap-containing columns:** `39` (`2.50%`)
- **Mean column conservation:** `87.60%` | **Mean Shannon entropy:** `0.3151 bits`

![Conserved vs Hypervariable Regions V1-V9](results/figures/fig4_conserved_vs_variable_regions.png)

Sliding-window entropy profiling ([results/tables/msa_conservation_profile.csv](results/tables/msa_conservation_profile.csv)) cleanly recovers all canonical bacterial 16S rRNA hypervariable domains:
- **Highest variability peaks:** **V3** (`0.9119 bits` entropy, `66.0%` conservation centered around `466 bp`), **V2** (`0.7691 bits`, `61.6%` conservation around `206 bp`), and **V1** (`0.7212 bits`, `70.8%` conservation around `76–86 bp`), followed by **V9** (`0.5880–0.6218 bits`), **V5** (`0.5968 bits`), **V6** (`0.5281 bits`), **V4** (`0.4993 bits`), **V8** (`0.4814 bits`), and **V7** (`0.3974 bits`).
- **Peak conserved plateaus:** `99.2%` conservation (`0.0289 bits` entropy) around `806 bp`, `98.0%` around `346 bp` and `946–966 bp`, and `97.6%` around `1,106 bp`.

---

### 4.4 Evolutionary Distance Matrices (`MSA Identity`, `p-distance`, `JC69`, `K2P`)

**Table 4.4A. Clustal Omega Pairwise MSA Identity (%)** ([msa_pairwise_identity.csv](results/tables/msa_pairwise_identity.csv))

| Taxon | *E. coli* | *B. subtilis* | *S. aureus* | *P. aeruginosa* | *S. enterica* |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *E. coli* | 100.00 | 76.30 | 76.12 | 85.59 | **97.20** |
| *B. subtilis* | 76.30 | 100.00 | **91.21** | 78.30 | 76.88 |
| *S. aureus* | 76.12 | **91.21** | 100.00 | 77.79 | 76.83 |
| *P. aeruginosa* | 85.59 | 78.30 | 77.79 | 100.00 | 85.27 |
| *S. enterica* | **97.20** | 76.88 | 76.83 | 85.27 | 100.00 |

**Table 4.4B. Kimura 2-Parameter (`K2P`) Evolutionary Distance Matrix (substitutions/site)** ([evolutionary_k2p_distance.csv](results/tables/evolutionary_k2p_distance.csv))

| Taxon | *E. coli* | *B. subtilis* | *S. aureus* | *P. aeruginosa* | *S. enterica* |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *E. coli* | 0.00000 | 0.28626 | 0.28861 | 0.16047 | **0.02861** |
| *B. subtilis* | 0.28626 | 0.00000 | **0.09441** | 0.25732 | 0.27755 |
| *S. aureus* | 0.28861 | **0.09441** | 0.00000 | 0.26438 | 0.27805 |
| *P. aeruginosa* | 0.16047 | 0.25732 | 0.26438 | 0.00000 | 0.16425 |
| *S. enterica* | **0.02861** | 0.27755 | 0.27805 | 0.16425 | 0.00000 |

![Sequence Identity and K2P Distance Heatmaps](results/figures/fig2_identity_and_k2p_heatmaps.png)

*(Complete `p-distance` and `JC69` matrices are stored in [evolutionary_p_distance.csv](results/tables/evolutionary_p_distance.csv) and [evolutionary_jc69_distance.csv](results/tables/evolutionary_jc69_distance.csv).)*

---

### 4.5 Phylogenetic Trees, Maximum Likelihood Topology Selection & Bootstrap Support

**Table 4.5A. Exhaustive 5-Taxon Maximum Likelihood Model Comparison (Top 5 of 15 Topologies)** ([ml_topology_comparison.csv](results/tables/ml_topology_comparison.csv))

| Rank | Unrooted Tree Topology | Log-Likelihood ($\ln L$) | $\Delta \ln L$ | $\hat{\kappa}$ (`Ti/Tv` rate) | Total Tree Length | AIC | BIC |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **`(E_coli, S_enterica) \| (B_subtilis, S_aureus) \| [P_aeruginosa]`** | **`-4882.0054`** | **`0.0000`** | **`2.2449`** | `0.45019` | **`9780.01`** | **`9822.82`** |
| 2 | `(E_coli, P_aeruginosa) \| (B_subtilis, S_aureus) \| [S_enterica]` | `-4997.5915` | `-115.5861` | `2.1380` | `0.51433` | `10011.18` | `10053.99` |
| 3 | `(B_subtilis, S_aureus) \| (P_aeruginosa, S_enterica) \| [E_coli]` | `-5004.8406` | `-122.8352` | `2.1255` | `0.51927` | `10025.68` | `10068.49` |
| 4 | `(E_coli, S_enterica) \| (B_subtilis, P_aeruginosa) \| [S_aureus]` | `-5230.4657` | `-348.4603` | `2.0022` | `0.57556` | `10476.93` | `10519.74` |
| 5 | `(E_coli, S_enterica) \| (S_aureus, P_aeruginosa) \| [B_subtilis]` | `-5230.4692` | `-348.4638` | `2.0020` | `0.57560` | `10476.94` | `10519.74` |

**Table 4.5B. Bootstrap Clade Support Summary** ([bootstrap_clade_support.csv](results/tables/bootstrap_clade_support.csv))

| Internal Clade / Bipartition | Complementary Taxa | NJ Bootstrap (`1,000` reps) | ML Bootstrap (`500` reps) |
| :--- | :--- | :---: | :---: |
| **`E. coli`, `S. enterica`** (Enterobacteriaceae) | *B. subtilis*, *P. aeruginosa*, *S. aureus* | **100.0%** | **100.0%** |
| **`B. subtilis`, `S. aureus`** (Bacillota / Firmicutes) | *E. coli*, *P. aeruginosa*, *S. enterica* | **100.0%** | **100.0%** |

**Newick Tree Strings (with branch lengths and bootstrap support):**
- **Neighbor-Joining (`16s_nj_bootstrap.nwk`):**
  `((S_enterica:0.01284125,E_coli:0.01576875)100.00:0.07775875,(S_aureus:0.048856667,B_subtilis:0.045553333)100.00:0.14334875,P_aeruginosa:0.07029625):0;`
- **Maximum Likelihood (`16s_ml_bootstrap.nwk`):**
  `((E_coli:0.011555,S_enterica:0.017388)100.00:0.089388,(B_subtilis:0.041921,S_aureus:0.052386)100.00:0.169232,P_aeruginosa:0.068323):0;`
- **UPGMA (`16s_upgma_bootstrap.nwk`):**
  `((S_aureus:0.047205,B_subtilis:0.047205)100.00:0.088661875,(P_aeruginosa:0.08118,(S_enterica:0.014305,E_coli:0.014305)100.00:0.066875)100.00:0.054686875):0;`

![Neighbor-Joining and Maximum Likelihood Phylogenetic Trees with Bootstrap Support](results/figures/fig3_phylogenetic_trees_bootstrap.png)

![UPGMA Hierarchical Phylogenetic Tree](results/figures/fig6_upgma_bootstrap_tree.png)

---

## 5. Biological Interpretation & Discussion

1. **Enterobacteriaceae Sister Clade (*E. coli* & *S. enterica*) — `100%` Bootstrap Support:**  
   *Escherichia coli* and *Salmonella enterica* share `97.20%` MSA sequence identity (`K2P = 0.02861`, only `43` substitutions over `1,533` comparable positions) and cluster together in `100%` of both NJ and ML bootstrap replicates. Both are facultatively anaerobic, Gram-negative rod-shaped Gammaproteobacteria in family **Enterobacteriaceae** (~100–150 million years divergence).
2. **Gammaproteobacterial Divergence (*P. aeruginosa*):**  
   Although *Pseudomonas aeruginosa* is also a Gram-negative rod in class **Gammaproteobacteria**, it belongs to order Pseudomonadales (family Pseudomonadaceae). It shares intermediate similarity with *E. coli* (`85.59%`, `K2P = 0.16047`) and *S. enterica* (`85.27%`, `K2P = 0.16425`), joining as the immediate outgroup to Enterobacteriaceae with `115.59` log-likelihood superiority over the second-ranked ML topology.
3. **Gram-Positive Bacillota Clustering Despite Morphological & GC Differences (*B. subtilis* & *S. aureus*) — `100%` Bootstrap Support:**  
   Even though *B. subtilis* is a rod-shaped endospore-forming soil bacterium (`55.10%` 16S GC) and *S. aureus* is a non-spore-forming coccus (`51.03%` 16S GC), their 16S rRNA genes share `91.21%` identity (`K2P = 0.09441`) and form a strongly supported (`100%`) monophyletic clade representing phylum **Bacillota** (class **Bacilli**). This demonstrates that ribosomal phylogeny reflects deep evolutionary ancestry rather than superficial cell shape alone.
4. **Ancient Inter-Phylum Split (Pseudomonadota vs. Bacillota):**  
   Cross-phylum comparisons exhibit `76.12%`–`78.30%` sequence identity (`K2P = 0.25732`–`0.28861`) and extensive insertion/deletion divergence (`58`–`96` pairwise gaps), separated by a long internal phylogenetic branch (`0.1433`–`0.1692` substitutions/site in NJ/ML).
5. **Single-Gene Phylogenetic Limitations:**  
   - A phylogenetic tree reconstructed from **one gene (16S rRNA)** reflects the evolutionary history of that ribosomal locus rather than complete genome-wide evolution (which can involve horizontal gene transfer, gene gain/loss, and ecological specialization).
   - While 16S rRNA cleanly resolves phyla, classes, families, and genera here, distinguishing closely related species or strains (`>99%` 16S identity) requires multi-locus sequence analysis (MLSA) or whole-genome Average Nucleotide Identity (ANI).
   - Real curated RefSeq sequences can contain minor ambiguity codes (such as `6` `N` residues in *S. enterica* `NR_119108.1`), handled cleanly via pairwise deletion and Felsenstein missing-data likelihood vectors.

---

## 6. Conclusion & 5-Week Academic Workflow Mapping

Using real NCBI RefSeq records (`NR_102804.1`, `NR_112116.2`, `NR_118997.2`, `NR_117678.1`, `NR_119108.1`), live `BLASTN 2.16.0+` validation, EMBL-EBI Clustal Omega alignment, `K2P`/`JC69` distance estimation, and exhaustive Maximum Likelihood plus Neighbor-Joining bootstrap analyses, this study robustly reconstructed the evolutionary relationships among five representative bacterial species with `100.0%` bootstrap support across all recovered clades.

| Week | Research Activity | Project Artifact |
| :---: | :--- | :--- |
| **1** | Literature review & species selection | [src/config.py](src/config.py), [data/processed/species_metadata.csv](data/processed/species_metadata.csv) |
| **2** | NCBI data collection & BLAST verification | [src/ncbi_fetch.py](src/ncbi_fetch.py), [src/blast_analysis.py](src/blast_analysis.py), [results/tables/ncbi_blastn_top_hits.csv](results/tables/ncbi_blastn_top_hits.csv) |
| **3** | Multiple sequence alignment (Clustal Omega & MEGA export) | [src/msa_analysis.py](src/msa_analysis.py), [results/alignment/aligned_16s_rrna.meg](results/alignment/aligned_16s_rrna.meg) |
| **4** | Distance modeling, NJ/ML/UPGMA trees & bootstrap analysis | [src/phylogeny.py](src/phylogeny.py), [results/phylogeny/](results/phylogeny/), [results/figures/](results/figures/) |
| **5** | Biological interpretation, MEGA cross-check & final report | [REPORT.md](REPORT.md), [docs/MEGA_WORKFLOW_GUIDE.md](docs/MEGA_WORKFLOW_GUIDE.md), [notebooks/phylogenetic_analysis_16s_rrna.ipynb](notebooks/phylogenetic_analysis_16s_rrna.ipynb) |

---

## 7. References

1. National Center for Biotechnology Information (NCBI). *Prokaryotic 16S Ribosomal RNA RefSeq Targeted Loci Project (BioProject PRJNA33175)*. Accessions: `NR_102804.1`, `NR_112116.2`, `NR_118997.2`, `NR_117678.1`, `NR_119108.1`.
2. Altschul, S. F., et al. (1990). Basic local alignment search tool. *Journal of Molecular Biology*, 215(3), 403–410.
3. Sievers, F., et al. (2011). Fast, scalable generation of high-quality protein multiple sequence alignments using Clustal Omega. *Molecular Systems Biology*, 7, 539.
4. Kimura, M. (1980). A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences. *Journal of Molecular Evolution*, 16(2), 111–120.
5. Jukes, T. H., & Cantor, C. R. (1969). Evolution of protein molecules. In *Mammalian Protein Metabolism* (pp. 21–132). Academic Press.
6. Felsenstein, J. (1981). Evolutionary trees from DNA sequences: a maximum likelihood approach. *Journal of Molecular Evolution*, 17(6), 368–376.
7. Felsenstein, J. (1985). Confidence limits on phylogenies: an approach using the bootstrap. *Evolution*, 39(4), 783–791.
8. Saitou, N., & Nei, M. (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. *Molecular Biology and Evolution*, 4(4), 406–425.
9. Cock, P. J. A., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
