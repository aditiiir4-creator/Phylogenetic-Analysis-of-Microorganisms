"""Build an interactive Jupyter / Google Colab notebook for the 16S rRNA phylogenetic study."""

from __future__ import annotations

from pathlib import Path

import nbformat as nbf

from src.config import NOTEBOOKS_DIR, ensure_project_dirs


def build_colab_notebook() -> Path:
    """Create notebooks/phylogenetic_analysis_16s_rrna.ipynb and validate schema."""
    ensure_project_dirs()
    nb = nbf.v4.new_notebook()
    nb["metadata"]["kernelspec"] = {
        "display_name": "Python 3",
        "language": "python",
        "name": "python3",
    }
    nb["metadata"]["colab"] = {
        "name": "Phylogenetic_Analysis_16S_rRNA_Microorganisms.ipynb",
        "provenance": [],
    }

    cells = [
        nbf.v4.new_markdown_cell(
            "# Phylogenetic Analysis of Selected Bacterial Species Using 16S rRNA Gene Sequences: A Comparative Bioinformatics Approach\n\n"
            "An end-to-end B.Sc. Biotechnology computational research workflow using **real NCBI RefSeq 16S rRNA sequences**, "
            "**BLAST verification**, **Clustal Omega / MSA**, **Kimura 2-Parameter (K2P) & Jukes-Cantor (JC69) distances**, "
            "**Neighbor-Joining & Maximum Likelihood phylogenetic trees**, and **bootstrap resampling**.\n\n"
            "| Bacterium | Gram Reaction | Shape | Phylum / Family | NCBI Accession |\n"
            "| :--- | :---: | :---: | :--- | :--- |\n"
            "| *Escherichia coli* | Negative | Rod | Pseudomonadota / Enterobacteriaceae | `NR_102804.1` |\n"
            "| *Bacillus subtilis* | Positive | Rod | Bacillota / Bacillaceae | `NR_112116.2` |\n"
            "| *Staphylococcus aureus* | Positive | Cocci | Bacillota / Staphylococcaceae | `NR_118997.2` |\n"
            "| *Pseudomonas aeruginosa* | Negative | Rod | Pseudomonadota / Pseudomonadaceae | `NR_117678.1` |\n"
            "| *Salmonella enterica* | Negative | Rod | Pseudomonadota / Enterobacteriaceae | `NR_119108.1` |"
        ),
        nbf.v4.new_code_cell(
            "# Uncomment in Google Colab if needed:\n"
            "# !pip install -q biopython pandas numpy scipy matplotlib seaborn requests\n\n"
            "import sys\n"
            "from pathlib import Path\n\n"
            "repo_root = Path('..').resolve() if Path('../src').exists() else Path('.').resolve()\n"
            "if str(repo_root) not in sys.path:\n"
            "    sys.path.insert(0, str(repo_root))\n\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "from src.ncbi_fetch import fetch_species_sequences, load_species_records\n"
            "from src.sequence_metrics import analyze_all_compositions\n"
            "from src.blast_analysis import compute_pairwise_blast_comparisons, run_ncbi_remote_blastn\n"
            "from src.msa_analysis import run_multiple_sequence_alignment, compute_msa_conservation\n"
            "from src.phylogeny import compute_msa_pairwise_matrices, build_phylogenetic_trees\n"
            "from src.visualizations import (\n"
            "    plot_nucleotide_composition_and_gc,\n"
            "    plot_similarity_and_k2p_heatmaps,\n"
            "    plot_phylogenetic_trees,\n"
            "    plot_conservation_profile,\n"
            "    plot_blast_and_substitutions,\n"
            ")\n"
            "print('Modules imported cleanly from:', repo_root)"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 1: Data Collection from NCBI & Sequence Composition\n"
            "Retrieves verified RefSeq FASTA/GenBank 16S rRNA records and computes GC content and comparative morphology."
        ),
        nbf.v4.new_code_cell(
            "metadata = fetch_species_sequences(force_download=False)\n"
            "records = load_species_records()\n"
            "comp_df = analyze_all_compositions(records)\n"
            "display(comp_df[['species', 'accession', 'gram_reaction', 'shape', 'length_bp', 'gc_content_pct']])"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 2: Sequence Verification Using BLAST & Pairwise Comparisons\n"
            "Loads verified NCBI BLASTn `16S_ribosomal_RNA` top hits (if cached, or pass `force_run=True` to query NCBI) "
            "and compares local BLASTn-style alignment vs. global alignment across all 10 species pairs."
        ),
        nbf.v4.new_code_cell(
            "pairwise_df, local_mat, global_mat = compute_pairwise_blast_comparisons(records)\n"
            "display(pairwise_df[['short_a', 'short_b', 'local_identity_pct', 'global_full_identity_pct', 'local_gaps']])\n"
            "hits_df = run_ncbi_remote_blastn(records, force_run=False)\n"
            "display(hits_df[hits_df['hit_rank'] == 1][['query_species', 'hit_accession', 'identity_pct', 'query_coverage_pct', 'e_value']])"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 3: Multiple Sequence Alignment (Clustal Omega) & Conserved vs. Hypervariable Regions\n"
            "Computes/loads the aligned 16S rRNA matrix (also exported in `.aln` and MEGA `.meg` formats) and profiles `V1–V9` Shannon entropy."
        ),
        nbf.v4.new_code_cell(
            "alignment, msa_method = run_multiple_sequence_alignment(force_run=False)\n"
            "msa_summary, profile_df = compute_msa_conservation(alignment)\n"
            "print('MSA Method:', msa_method)\n"
            "display(pd.Series(msa_summary))"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 4: Evolutionary Distances (`p-distance`, `JC69`, `K2P`), NJ & Maximum Likelihood Trees, and Bootstrap Analysis\n"
            "Estimates Kimura 2-Parameter (`K2P`) and Jukes-Cantor (`JC69`) evolutionary distances, exhaustively evaluates all 15 unrooted 5-taxon topologies under Maximum Likelihood, and computes 1,000 NJ and 500 ML bootstrap replicates."
        ),
        nbf.v4.new_code_cell(
            "matrices = compute_msa_pairwise_matrices(alignment)\n"
            "print('Kimura 2-Parameter (K2P) Evolutionary Distance Matrix:')\n"
            "display(matrices['k2p'])\n\n"
            "phylo = build_phylogenetic_trees(alignment, k2p_df=matrices['k2p'])\n"
            "print('Bootstrap Clade Support:')\n"
            "display(phylo['bootstrap_support'])\n"
            "print('Top Maximum Likelihood Topologies:')\n"
            "display(phylo['ml_topology_comparison'].head(5))"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 5: Publication Figures\n"
            "Render and display the phylogenetic trees with bootstrap support values, similarity/distance heatmaps, and conservation profiles."
        ),
        nbf.v4.new_code_cell(
            "fig1 = plot_nucleotide_composition_and_gc(comp_df)\n"
            "fig2 = plot_similarity_and_k2p_heatmaps(matrices['identity'], matrices['k2p'])\n"
            "fig3, fig6 = plot_phylogenetic_trees(phylo['nj_tree'], phylo['ml_tree'], phylo['upgma_tree'], phylo['bootstrap_support'])\n"
            "fig4 = plot_conservation_profile(profile_df)\n"
            "fig5 = plot_blast_and_substitutions(pairwise_df, matrices['substitution_stats'])\n"
            "for fig_path in (fig3, fig2, fig1, fig4, fig5, fig6):\n"
            "    display(Image(filename=str(fig_path)))"
        ),
    ]

    nb["cells"] = cells
    nbf.validate(nb)
    out_path = NOTEBOOKS_DIR / "phylogenetic_analysis_16s_rrna.ipynb"
    with out_path.open("w", encoding="utf-8") as handle:
        nbf.write(nb, handle)
    return out_path
