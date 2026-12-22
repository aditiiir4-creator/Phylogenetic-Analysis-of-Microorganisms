"""End-to-end CLI pipeline for phylogenetic analysis of five bacterial species using 16S rRNA."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.blast_analysis import compute_pairwise_blast_comparisons, run_ncbi_remote_blastn
from src.config import (
    BLAST_DIR,
    DEFAULT_ML_BOOTSTRAP,
    DEFAULT_NJ_BOOTSTRAP,
    ensure_project_dirs,
)
from src.msa_analysis import compute_msa_conservation, run_multiple_sequence_alignment
from src.ncbi_fetch import fetch_species_sequences, load_species_records
from src.notebook_builder import build_colab_notebook
from src.phylogeny import build_phylogenetic_trees, compute_msa_pairwise_matrices
from src.sequence_metrics import analyze_all_compositions
from src.visualizations import (
    plot_blast_and_substitutions,
    plot_conservation_profile,
    plot_nucleotide_composition_and_gc,
    plot_phylogenetic_trees,
    plot_similarity_and_k2p_heatmaps,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Phylogenetic Analysis of Selected Bacterial Species Using 16S rRNA Gene Sequences."
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Force re-download of FASTA and GenBank records from NCBI Entrez.",
    )
    parser.add_argument(
        "--run-msa",
        action="store_true",
        help="Force fresh Multiple Sequence Alignment (EMBL-EBI Clustal Omega / local fallback).",
    )
    parser.add_argument(
        "--ncbi-blast",
        action="store_true",
        help="Submit sequences to live NCBI BLASTn (16S_ribosomal_RNA database).",
    )
    parser.add_argument(
        "--nj-bootstrap",
        type=int,
        default=DEFAULT_NJ_BOOTSTRAP,
        help=f"Bootstrap replicates for Neighbor-Joining & UPGMA (default: {DEFAULT_NJ_BOOTSTRAP}).",
    )
    parser.add_argument(
        "--ml-bootstrap",
        type=int,
        default=DEFAULT_ML_BOOTSTRAP,
        help=f"Bootstrap replicates for Maximum Likelihood (default: {DEFAULT_ML_BOOTSTRAP}).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    ensure_project_dirs()

    print("[1/7] Loading/fetching 16S rRNA sequences from NCBI Entrez...")
    metadata = fetch_species_sequences(force_download=args.download)
    records = load_species_records()
    for row in metadata:
        print(
            f"  - {row['species']} ({row['accession']}): {row['length_bp']} bp "
            f"[Gram-{row['gram_reaction']}, {row['shape']}]"
        )

    print("[2/7] Calculating nucleotide composition & GC content...")
    comp_df = analyze_all_compositions(records)
    print(comp_df[["short_name", "gram_reaction", "shape", "length_bp", "gc_content_pct"]].to_string(index=False))

    print("[3/7] Running pairwise BLASTn-style local & global comparisons...")
    pairwise_df, _, _ = compute_pairwise_blast_comparisons(records)
    print(
        pairwise_df[["short_a", "short_b", "local_identity_pct", "global_full_identity_pct", "local_gaps"]]
        .head(5)
        .to_string(index=False)
    )

    batch_xml = BLAST_DIR / "ncbi_blastn_batch.xml"
    ebi_json = BLAST_DIR / "ebi_ncbiblast_results.json"
    if args.ncbi_blast or batch_xml.exists() or ebi_json.exists():
        print("[3b/7] Verifying sequences against BLASTn prokaryotic rRNA database...")
        hits_df = run_ncbi_remote_blastn(records, force_run=args.ncbi_blast)
        top1 = hits_df[hits_df["hit_rank"] == 1]
        print(top1[["query_short_name", "hit_accession", "identity_pct", "query_coverage_pct", "e_value"]].to_string(index=False))
    else:
        print("[3b/7] Skipping remote BLASTn verification (pass --ncbi-blast to submit live queries).")

    print("[4/7] Running / loading Multiple Sequence Alignment (Clustal Omega & MEGA export)...")
    alignment, msa_method = run_multiple_sequence_alignment(force_run=args.run_msa)
    msa_summary, profile_df = compute_msa_conservation(alignment)
    print(
        f"  - Method: {msa_method} | Aligned length: {msa_summary['alignment_length_bp']} bp | "
        f"Conserved: {msa_summary['strictly_conserved_pct']}% | "
        f"Parsimony-informative sites: {msa_summary['parsimony_informative_sites']}"
    )

    print("[5/7] Computing p-distance, JC69, K2P, NJ, UPGMA, Maximum Likelihood & Bootstrap support...")
    matrices = compute_msa_pairwise_matrices(alignment)
    phylo = build_phylogenetic_trees(
        alignment,
        k2p_df=matrices["k2p"],
        nj_bootstrap=args.nj_bootstrap,
        ml_bootstrap=args.ml_bootstrap,
    )
    print(f"  - ML best log-likelihood (K2P, kappa={phylo['ml_kappa']:.3f}): {phylo['ml_log_likelihood']:.3f}")
    print(f"  - NJ Newick: {phylo['nj_newick']}")
    print(f"  - ML Newick: {phylo['ml_newick']}")
    if not phylo["bootstrap_support"].empty:
        print(phylo["bootstrap_support"][["bipartition_clade", "nj_bootstrap_pct", "ml_bootstrap_pct"]].to_string(index=False))

    print("[6/7] Generating publication-grade figures...")
    fig1 = plot_nucleotide_composition_and_gc(comp_df)
    fig2 = plot_similarity_and_k2p_heatmaps(matrices["identity"], matrices["k2p"])
    fig3, fig6 = plot_phylogenetic_trees(
        phylo["nj_tree"],
        phylo["ml_tree"],
        phylo["upgma_tree"],
        bootstrap_df=phylo["bootstrap_support"],
    )
    fig4 = plot_conservation_profile(profile_df)
    fig5 = plot_blast_and_substitutions(pairwise_df, matrices["substitution_stats"])
    for fig_path in (fig1, fig2, fig3, fig4, fig5, fig6):
        print(f"  - Saved {fig_path.name}")

    print("[7/7] Updating interactive Jupyter / Google Colab notebook...")
    nb_path = build_colab_notebook()
    print(f"  - Saved {nb_path.relative_to(PROJECT_ROOT)}")

    print("\nPipeline completed successfully.")


if __name__ == "__main__":
    main()
