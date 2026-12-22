"""Publication-quality bioinformatics visualizations for 16S rRNA phylogenetic analysis."""

from __future__ import annotations

import copy
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mplconfig_16s_phylo"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree

from src.config import FIGURES_DIR, TARGET_SPECIES, ensure_project_dirs
from src.msa_analysis import HYPERVARIABLE_REGIONS
from src.phylogeny import _canonical_split

sns.set_theme(style="whitegrid", context="notebook")

GRAM_PALETTE = {
    "Negative": "#1f77b4",
    "Positive": "#d62728",
}

TAXON_GRAM_MAP = {t.taxon_id: t.gram_reaction for t in TARGET_SPECIES}
DISPLAY_GRAM_MAP = {f"{t.short_name} ({t.shape}, Gram-)": t.gram_reaction for t in TARGET_SPECIES}
TAXON_TO_DISPLAY = {
    t.taxon_id: f"{t.short_name} ({'Gram-' if t.gram_reaction == 'Negative' else 'Gram+'}, {t.shape})"
    for t in TARGET_SPECIES
}
TAXON_TO_SHORT = {t.taxon_id: t.short_name for t in TARGET_SPECIES}
SHORT_GRAM_MAP = {t.short_name: t.gram_reaction for t in TARGET_SPECIES}


def plot_nucleotide_composition_and_gc(comp_df: pd.DataFrame) -> Path:
    """Plot A/T/G/C composition and GC% colored by Gram reaction."""
    ensure_project_dirs()
    ordered = comp_df.sort_values("gc_content_pct", ascending=False).reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.2), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.suptitle(
        "16S rRNA Nucleotide Composition & GC Content Across Five Bacterial Species",
        fontsize=14.5,
        fontweight="bold",
        y=0.98,
    )

    x = np.arange(len(ordered))
    width = 0.19
    bases = [
        ("pct_A", "A (%)", "#4c72b0"),
        ("pct_T", "T (%)", "#dd8452"),
        ("pct_G", "G (%)", "#55a868"),
        ("pct_C", "C (%)", "#c44e52"),
    ]
    for idx, (col, label, color) in enumerate(bases):
        bars = ax1.bar(
            x + (idx - 1.5) * width,
            ordered[col],
            width=width,
            label=label,
            color=color,
            edgecolor="white",
            linewidth=0.6,
        )
        for bar in bars:
            val = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                val + 0.4,
                f"{val:.1f}",
                ha="center",
                va="bottom",
                fontsize=7.5,
                rotation=90,
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels(ordered["short_name"], fontsize=10, fontweight="bold")
    ax1.set_ylabel("Nucleotide Proportion (%)", fontsize=11)
    ax1.set_ylim(0, 42)
    ax1.set_title("A. Base Composition (A, T, G, C)", fontsize=12, fontweight="bold", pad=10)
    ax1.legend(frameon=True, ncol=4, loc="upper right", fontsize=9)
    ax1.grid(axis="x", visible=False)

    y_pos = np.arange(len(ordered))
    colors = [GRAM_PALETTE[g] for g in ordered["gram_reaction"]]
    bars2 = ax2.barh(
        y_pos,
        ordered["gc_content_pct"],
        color=colors,
        height=0.55,
        edgecolor="#222222",
        linewidth=0.6,
    )
    ax2.invert_yaxis()

    for idx, bar in enumerate(bars2):
        gc_val = ordered.loc[idx, "gc_content_pct"]
        seq_len = ordered.loc[idx, "length_bp"]
        ax2.text(
            gc_val + 0.45,
            bar.get_y() + bar.get_height() / 2,
            f"{gc_val:.2f}%  ({seq_len:,} bp)",
            va="center",
            ha="left",
            fontsize=9.5,
            fontweight="bold",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(
        [f"{row['short_name']}\n({row['accession']})" for _, row in ordered.iterrows()],
        fontsize=9.5,
    )
    ax2.set_xlabel("GC Content (%)", fontsize=11)
    ax2.set_xlim(0, 69)
    ax2.axvline(50.0, color="#666666", linestyle="--", linewidth=1.0, alpha=0.8)
    ax2.set_title("B. GC Content (%) & Sequence Length", fontsize=12, fontweight="bold", pad=10)
    ax2.grid(axis="y", visible=False)

    legend_handles = [
        mpatches.Patch(color=GRAM_PALETTE["Negative"], label="Gram-negative (Pseudomonadota)"),
        mpatches.Patch(color=GRAM_PALETTE["Positive"], label="Gram-positive (Bacillota)"),
    ]
    ax2.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.14),
        ncol=2,
        frameon=True,
        fontsize=8.8,
    )

    plt.tight_layout(rect=[0, 0.06, 1, 0.93])
    out_path = FIGURES_DIR / "fig1_nucleotide_composition_and_gc.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_similarity_and_k2p_heatmaps(
    msa_identity_df: pd.DataFrame,
    k2p_distance_df: pd.DataFrame,
) -> Path:
    """Plot side-by-side heatmaps of MSA pairwise identity (%) and Kimura 2-Parameter distance."""
    ensure_project_dirs()
    id_df = msa_identity_df.copy()
    dist_df = k2p_distance_df.copy()
    id_df.index = [TAXON_TO_SHORT.get(i, i) for i in id_df.index]
    id_df.columns = [TAXON_TO_SHORT.get(c, c) for c in id_df.columns]
    dist_df.index = [TAXON_TO_SHORT.get(i, i) for i in dist_df.index]
    dist_df.columns = [TAXON_TO_SHORT.get(c, c) for c in dist_df.columns]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.2))
    fig.suptitle(
        "Pairwise 16S rRNA Sequence Identity & Kimura 2-Parameter (K2P) Distance Matrices",
        fontsize=14.5,
        fontweight="bold",
        y=0.98,
    )

    sns.heatmap(
        id_df,
        annot=True,
        fmt=".2f",
        cmap="YlGnBu",
        vmin=72,
        vmax=100,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Sequence Identity (%)"},
        ax=ax1,
        annot_kws={"fontsize": 10, "fontweight": "bold"},
    )
    ax1.set_title("A. MSA Pairwise Sequence Identity (%)", fontsize=12, fontweight="bold", pad=10)
    ax1.tick_params(axis="x", rotation=25)
    ax1.tick_params(axis="y", rotation=0)

    sns.heatmap(
        dist_df,
        annot=True,
        fmt=".4f",
        cmap="OrRd",
        vmin=0.0,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "K2P Distance (substitutions/site)"},
        ax=ax2,
        annot_kws={"fontsize": 10, "fontweight": "bold"},
    )
    ax2.set_title("B. Kimura 2-Parameter (K2P) Evolutionary Distance", fontsize=12, fontweight="bold", pad=10)
    ax2.tick_params(axis="x", rotation=25)
    ax2.tick_params(axis="y", rotation=0)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out_path = FIGURES_DIR / "fig2_identity_and_k2p_heatmaps.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def _prepare_rooted_viz_tree(tree: Tree, bootstrap_df: pd.DataFrame | None, col_name: str) -> Tree:
    """Create a midpoint-rooted copy of an unrooted tree with deduplicated split bootstrap labels."""
    viz_tree = copy.deepcopy(tree)
    all_leaves = {t.name for t in viz_tree.get_terminals() if t.name}

    split_pct_map: dict[frozenset[str], float] = {}
    if bootstrap_df is not None and not bootstrap_df.empty and col_name in bootstrap_df.columns:
        for _, row in bootstrap_df.iterrows():
            if pd.notna(row[col_name]):
                taxa = {s.strip() for s in str(row["bipartition_clade"]).split(",") if s.strip()}
                split_pct_map[_canonical_split(taxa, all_leaves)] = float(row[col_name])
    else:
        for clade in viz_tree.get_nonterminals():
            leaves = {t.name for t in clade.get_terminals() if t.name}
            if 1 < len(leaves) < len(all_leaves) - 1 and clade.confidence is not None:
                split_pct_map[_canonical_split(leaves, all_leaves)] = float(clade.confidence)

    viz_tree.root_at_midpoint()
    viz_tree.ladderize(reverse=True)

    # Clear confidences everywhere, then assign each unique unrooted split once (smallest clade first)
    for clade in viz_tree.find_clades():
        clade.confidence = None
        if not clade.is_terminal():
            clade.name = None

    non_root_internal = [
        c
        for c in viz_tree.get_nonterminals()
        if c is not viz_tree.root and 1 < len(c.get_terminals()) < len(all_leaves)
    ]
    non_root_internal.sort(key=lambda c: len(c.get_terminals()))
    labeled_splits: set[frozenset[str]] = set()
    for clade in non_root_internal:
        leaves = {t.name for t in clade.get_terminals() if t.name}
        split = _canonical_split(leaves, all_leaves)
        if split not in labeled_splits and split in split_pct_map:
            clade.confidence = split_pct_map[split]
            labeled_splits.add(split)

    return viz_tree


def _draw_annotated_tree(ax: plt.Axes, tree: Tree, title: str) -> None:
    """Render a Biopython phylogenetic tree with Gram-colored leaves and bootstrap branch badges."""
    label_func = lambda c: TAXON_TO_DISPLAY.get(c.name, c.name) if c.is_terminal() else None
    branch_labels = (
        lambda c: f"{int(round(c.confidence))}%"
        if (not c.is_terminal() and c.confidence is not None)
        else None
    )
    Phylo.draw(tree, axes=ax, do_show=False, label_func=label_func, branch_labels=branch_labels)
    ax.set_title(title, fontsize=11.8, fontweight="bold", pad=10)
    ax.set_xlabel("Evolutionary Distance (substitutions/site)", fontsize=10.5)
    ax.set_ylabel("")
    ax.set_yticks([])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    x_min, x_max = ax.get_xlim()
    ax.set_xlim(x_min, x_max + (x_max - x_min) * 0.42)

    for text_obj in ax.texts:
        txt = text_obj.get_text().strip()
        if txt.endswith("%"):
            text_obj.set_color("#222222")
            text_obj.set_fontsize(9.0)
            text_obj.set_fontweight("bold")
            text_obj.set_bbox(
                dict(boxstyle="round,pad=0.18", facecolor="#fff3cd", edgecolor="#d4a017", alpha=0.92)
            )
            continue

        matched_gram = None
        for tid, display_lbl in TAXON_TO_DISPLAY.items():
            if txt == display_lbl or txt == tid or txt == TAXON_TO_SHORT.get(tid):
                matched_gram = TAXON_GRAM_MAP[tid]
                break
        if matched_gram:
            text_obj.set_color(GRAM_PALETTE[matched_gram])
            text_obj.set_fontweight("bold")
            text_obj.set_fontsize(9.8)


def plot_phylogenetic_trees(
    nj_tree: Tree,
    ml_tree: Tree | None,
    upgma_tree: Tree,
    bootstrap_df: pd.DataFrame | None = None,
) -> tuple[Path, Path]:
    """Generate NJ + Maximum Likelihood comparison figure and a standalone UPGMA bootstrap figure."""
    ensure_project_dirs()

    nj_viz = _prepare_rooted_viz_tree(nj_tree, bootstrap_df, "nj_bootstrap_pct")
    if ml_tree is not None:
        ml_viz = _prepare_rooted_viz_tree(ml_tree, bootstrap_df, "ml_bootstrap_pct")
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.5, 6.5))
        fig.suptitle(
            "16S rRNA Phylogenetic Reconstruction with Bootstrap Branch Support (Midpoint-Rooted View)",
            fontsize=14.5,
            fontweight="bold",
            y=0.98,
        )
        _draw_annotated_tree(ax1, nj_viz, "A. Neighbor-Joining Tree (K2P, 1,000 Bootstrap Replicates)")
        _draw_annotated_tree(ax2, ml_viz, "B. Maximum Likelihood Tree (K2P, 500 Bootstrap Replicates)")
    else:
        fig, ax1 = plt.subplots(1, 1, figsize=(9.5, 6.0))
        fig.suptitle("16S rRNA Neighbor-Joining Phylogenetic Tree", fontsize=14, fontweight="bold")
        _draw_annotated_tree(ax1, nj_viz, "Neighbor-Joining Tree (K2P, Bootstrap Support)")

    legend_handles = [
        mpatches.Patch(color=GRAM_PALETTE["Negative"], label="Gram-negative (Pseudomonadota)"),
        mpatches.Patch(color=GRAM_PALETTE["Positive"], label="Gram-positive (Bacillota)"),
        mpatches.Patch(facecolor="#fff3cd", edgecolor="#d4a017", label="Bootstrap Support (%)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=3,
        frameon=True,
        fontsize=9.8,
        bbox_to_anchor=(0.5, 0.01),
    )
    plt.tight_layout(rect=[0, 0.07, 1, 0.93])
    nj_ml_path = FIGURES_DIR / "fig3_phylogenetic_trees_bootstrap.png"
    fig.savefig(nj_ml_path, dpi=300)
    plt.close(fig)

    # Standalone UPGMA ultrametric dendrogram
    upgma_viz = copy.deepcopy(upgma_tree)
    upgma_viz.ladderize(reverse=True)
    for clade in upgma_viz.get_nonterminals():
        clade.name = None
    fig_u, ax_u = plt.subplots(1, 1, figsize=(10.5, 5.8))
    _draw_annotated_tree(
        ax_u,
        upgma_viz,
        "UPGMA Hierarchical Phylogenetic Tree (K2P Distance, 1,000 Bootstrap Replicates)",
    )
    fig_u.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=3,
        frameon=True,
        fontsize=9.5,
        bbox_to_anchor=(0.5, 0.01),
    )
    plt.tight_layout(rect=[0, 0.08, 1, 0.96])
    upgma_path = FIGURES_DIR / "fig6_upgma_bootstrap_tree.png"
    fig_u.savefig(upgma_path, dpi=300)
    plt.close(fig_u)

    return nj_ml_path, upgma_path


def plot_conservation_profile(profile_df: pd.DataFrame) -> Path:
    """Plot sliding-window 16S rRNA sequence conservation and Shannon entropy across V1-V9."""
    ensure_project_dirs()
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14.5, 7.6), sharex=True)
    fig.suptitle(
        "16S rRNA Conserved Domains vs. Hypervariable Regions V1–V9 (50 bp Sliding Window)",
        fontsize=14.5,
        fontweight="bold",
        y=0.98,
    )

    x = profile_df["midpoint_bp"]
    ax1.plot(x, profile_df["mean_conservation_pct"], color="#1f77b4", linewidth=2.0, label="Mean Sequence Conservation (%)")
    ax1.fill_between(x, profile_df["mean_conservation_pct"], 40, color="#1f77b4", alpha=0.14)
    ax1.set_ylabel("Conservation (%)", fontsize=11)
    ax1.set_ylim(40, 108)
    ax1.set_title("A. Sequence Conservation Profile", fontsize=11.5, fontweight="bold")

    ax2.plot(x, profile_df["mean_shannon_entropy"], color="#d62728", linewidth=2.0, label="Mean Shannon Entropy (bits)")
    ax2.fill_between(x, profile_df["mean_shannon_entropy"], 0, color="#d62728", alpha=0.14)
    ax2.set_ylabel("Shannon Entropy (bits)", fontsize=11)
    ax2.set_xlabel("Multiple Sequence Alignment Position (bp)", fontsize=11)
    ax2.set_ylim(0, max(1.1, float(profile_df["mean_shannon_entropy"].max()) * 1.24))
    ax2.set_title("B. Sequence Variability (Shannon Entropy)", fontsize=11.5, fontweight="bold")

    max_pos = int(profile_df["window_end"].max())
    for name, start, end in HYPERVARIABLE_REGIONS:
        if start > max_pos:
            continue
        ax1.axvspan(start, min(end, max_pos), color="#ffbf00", alpha=0.18)
        ax2.axvspan(start, min(end, max_pos), color="#ffbf00", alpha=0.18)
        ax1.text(
            (start + min(end, max_pos)) / 2,
            102.5,
            name,
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            color="#7a5900",
        )

    ax1.legend(loc="lower left", frameon=True)
    ax2.legend(loc="upper left", frameon=True)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path = FIGURES_DIR / "fig4_conserved_vs_variable_regions.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_blast_and_substitutions(pairwise_df: pd.DataFrame, subst_df: pd.DataFrame) -> Path:
    """Plot BLAST local vs global identity alongside Transition/Transversion counts."""
    ensure_project_dirs()
    df = pairwise_df.copy()
    df["pair_label"] = df["short_a"] + " vs " + df["short_b"]
    df = df.sort_values("local_identity_pct", ascending=True).reset_index(drop=True)

    # Merge Ti/Tv counts on sorted short names
    subst_map: dict[tuple[str, str], tuple[int, int]] = {}
    for _, row in subst_df.iterrows():
        s_a = TAXON_TO_SHORT.get(row["taxon_a"], row["taxon_a"])
        s_b = TAXON_TO_SHORT.get(row["taxon_b"], row["taxon_b"])
        key = tuple(sorted((s_a, s_b)))
        subst_map[key] = (int(row["transitions_ti"]), int(row["transversions_tv"]))

    ti_vals = []
    tv_vals = []
    for _, row in df.iterrows():
        key = tuple(sorted((row["short_a"], row["short_b"])))
        ti, tv = subst_map.get(key, (0, 0))
        ti_vals.append(ti)
        tv_vals.append(tv)

    y = np.arange(len(df))
    height = 0.36

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.0, 6.5), sharey=True)
    fig.suptitle(
        "Pairwise BLASTn Alignment Identity & Nucleotide Substitution Spectrum (Transitions vs. Transversions)",
        fontsize=14.2,
        fontweight="bold",
        y=0.98,
    )

    bars1 = ax1.barh(
        y + height / 2,
        df["local_identity_pct"],
        height=height,
        color="#2b8cbe",
        label="Local Identity (BLASTn-style)",
    )
    bars2 = ax1.barh(
        y - height / 2,
        df["global_full_identity_pct"],
        height=height,
        color="#e6550d",
        label="Global Full-Length Identity",
    )
    for bar in bars1:
        val = bar.get_width()
        ax1.text(val + 0.3, bar.get_y() + bar.get_height() / 2, f"{val:.1f}%", va="center", fontsize=8.2, fontweight="bold", color="#1b5e85")
    for bar in bars2:
        val = bar.get_width()
        ax1.text(val + 0.3, bar.get_y() + bar.get_height() / 2, f"{val:.1f}%", va="center", fontsize=8.2, fontweight="bold", color="#a63603")

    ax1.set_yticks(y)
    ax1.set_yticklabels(df["pair_label"], fontsize=9.8, fontweight="bold")
    ax1.set_xlabel("Sequence Identity (%)", fontsize=10.8)
    ax1.set_xlim(68, 104)
    ax1.set_title("A. Local vs. Global Sequence Identity", fontsize=11.8, fontweight="bold", pad=10)
    ax1.legend(loc="lower right", frameon=True, fontsize=9.0)
    ax1.grid(axis="y", visible=False)

    ax2.barh(y, ti_vals, color="#4daf4a", height=0.55, label="Transitions (A↔G, C↔T)")
    ax2.barh(y, tv_vals, left=ti_vals, color="#984ea3", height=0.55, label="Transversions (Purine↔Pyrimidine)")
    for idx, (ti, tv) in enumerate(zip(ti_vals, tv_vals)):
        total = ti + tv
        ratio_txt = f"{ti}/{tv} (Ti/Tv={ti/tv:.2f})" if tv > 0 else f"{ti}/{tv}"
        ax2.text(total + 5, y[idx], ratio_txt, va="center", fontsize=8.5, fontweight="bold", color="#222222")

    ax2.set_xlabel("Substitutions Across Comparable Aligned Positions (bp)", fontsize=10.8)
    ax2.set_xlim(0, max(ti + tv for ti, tv in zip(ti_vals, tv_vals)) * 1.42)
    ax2.set_title("B. Substitution Breakdown (Motivating K2P Model)", fontsize=11.8, fontweight="bold", pad=10)
    ax2.legend(loc="upper right", frameon=True, fontsize=9.0)
    ax2.grid(axis="y", visible=False)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out_path = FIGURES_DIR / "fig5_blast_local_vs_global_and_titv.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path
