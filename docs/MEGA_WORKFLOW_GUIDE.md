# Using Project Outputs in MEGA (Molecular Evolutionary Genetics Analysis)

This project exports all aligned 16S rRNA sequences directly in **MEGA format** (`results/alignment/aligned_16s_rrna.meg`) as well as aligned FASTA (`results/alignment/aligned_16s_rrna.fasta`) and Clustal format (`results/alignment/aligned_16s_rrna.aln`) so you can verify or visualize the exact alignment and phylogenetic trees inside the desktop **MEGA11 / MEGA12** application for laboratory demonstrations or college submission screenshots.

## Step-by-Step MEGA Verification Workflow

1. **Open the Alignment in MEGA**
   - Launch **MEGA** (`https://www.megasoftware.net/`).
   - Select **File -> Open A File/Session...** and open `results/alignment/aligned_16s_rrna.meg` (choose **Analyze** when prompted).
   - Alternatively, open the unaligned `data/processed/all_16s_rrna.fasta` in MEGA's **Alignment Explorer** and choose **Alignment -> Align by ClustalW** or **Align by MUSCLE**.

2. **Compute Pairwise Evolutionary Distances**
   - In MEGA's main window, click **Distance -> Compute Pairwise Distances**.
   - Set **Model/Method** to **Kimura 2-parameter model** (or **Jukes-Cantor model** / **p-distance**).
   - Set **Gaps/Missing Data Treatment** to **Pairwise deletion** (matching `src/phylogeny.py`).
   - Compare MEGA's distance matrix against `results/tables/evolutionary_k2p_distance.csv`.

3. **Construct Neighbor-Joining (NJ) & Maximum Likelihood (ML) Trees with Bootstrap**
   - **Neighbor-Joining:** Click **Phylogeny -> Construct/Test Neighbor-Joining Tree...**
     - Test of Phylogeny: **Bootstrap method**
     - No. of Bootstrap Replications: **1000**
     - Model/Method: **Kimura 2-parameter model**
     - Gaps/Missing Data Treatment: **Pairwise deletion**
   - **Maximum Likelihood:** Click **Phylogeny -> Construct/Test Maximum Likelihood Tree...**
     - Test of Phylogeny: **Bootstrap method**
     - No. of Bootstrap Replications: **500**
     - Model/Method: **Kimura 2-parameter model**
   - Compare MEGA's branch lengths and bootstrap node percentages against `results/phylogeny/16s_nj_bootstrap.nwk`, `results/phylogeny/16s_ml_bootstrap.nwk`, and `results/figures/fig3_phylogenetic_trees_bootstrap.png`.
