"""Evolutionary distance models (p-distance, JC69, K2P), NJ/UPGMA/ML trees, and bootstrap analysis."""

from __future__ import annotations

import itertools
import math
from typing import Any

import numpy as np
import pandas as pd
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.BaseTree import Clade, Tree
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceMatrix, DistanceTreeConstructor
from scipy.optimize import minimize

from src.config import (
    DEFAULT_ML_BOOTSTRAP,
    DEFAULT_NJ_BOOTSTRAP,
    DEFAULT_RANDOM_SEED,
    PHYLOGENY_DIR,
    TABLES_DIR,
    ensure_project_dirs,
)

# Canonical base integer mapping: A=0, C=1, G=2, T=3, gap/ambiguous=-1
# Note: with this encoding, (a ^ b) == 2 iff {a, b} is a transition (A<->G or C<->T)!
_BASE_TO_INT = {"A": 0, "C": 1, "G": 2, "T": 3}


def _encode_alignment(alignment: MultipleSeqAlignment) -> tuple[list[str], np.ndarray]:
    """Encode an MSA into an integer matrix of shape (n_taxa, n_sites)."""
    labels = [rec.id for rec in alignment]
    n_taxa = len(labels)
    n_sites = alignment.get_alignment_length()
    arr = np.full((n_taxa, n_sites), -1, dtype=np.int8)
    for i, rec in enumerate(alignment):
        seq = str(rec.seq).upper()
        for j, ch in enumerate(seq):
            code = _BASE_TO_INT.get(ch, -1)
            if code != -1:
                arr[i, j] = code
    return labels, arr


def _compute_distance_matrices_from_encoded(
    encoded: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized computation of identity, p-distance, JC69, K2P, comparable counts, Ti, Tv."""
    n_taxa = encoded.shape[0]
    id_mat = np.full((n_taxa, n_taxa), 100.0, dtype=np.float64)
    p_mat = np.zeros((n_taxa, n_taxa), dtype=np.float64)
    jc_mat = np.zeros((n_taxa, n_taxa), dtype=np.float64)
    k2p_mat = np.zeros((n_taxa, n_taxa), dtype=np.float64)
    comp_mat = np.zeros((n_taxa, n_taxa), dtype=np.int32)
    ti_mat = np.zeros((n_taxa, n_taxa), dtype=np.int32)
    tv_mat = np.zeros((n_taxa, n_taxa), dtype=np.int32)

    for i in range(n_taxa):
        row_i = encoded[i]
        for j in range(i + 1, n_taxa):
            row_j = encoded[j]
            valid = (row_i >= 0) & (row_j >= 0)
            n_comp = int(np.count_nonzero(valid))
            if n_comp == 0:
                id_mat[i, j] = id_mat[j, i] = 0.0
                p_mat[i, j] = p_mat[j, i] = 1.0
                jc_mat[i, j] = jc_mat[j, i] = 3.0
                k2p_mat[i, j] = k2p_mat[j, i] = 3.0
                continue

            vi = row_i[valid]
            vj = row_j[valid]
            xor = vi ^ vj
            n_match = int(np.count_nonzero(xor == 0))
            n_ti = int(np.count_nonzero(xor == 2))
            n_tv = n_comp - n_match - n_ti

            pct_id = (n_match / n_comp) * 100.0
            p_dist = 1.0 - (n_match / n_comp)
            p_ti = n_ti / n_comp
            p_tv = n_tv / n_comp

            # Jukes-Cantor (1969): d = -3/4 * ln(1 - 4/3 * p)
            jc_inner = max(1e-6, 1.0 - (4.0 / 3.0) * p_dist)
            jc_dist = -0.75 * math.log(jc_inner)

            # Kimura 2-Parameter (1980): d = -1/2 * ln(1 - 2P - Q) - 1/4 * ln(1 - 2Q)
            term1 = max(1e-6, 1.0 - 2.0 * p_ti - p_tv)
            term2 = max(1e-6, 1.0 - 2.0 * p_tv)
            k2p_dist = -0.5 * math.log(term1) - 0.25 * math.log(term2)

            id_mat[i, j] = id_mat[j, i] = pct_id
            p_mat[i, j] = p_mat[j, i] = p_dist
            jc_mat[i, j] = jc_mat[j, i] = jc_dist
            k2p_mat[i, j] = k2p_mat[j, i] = k2p_dist
            comp_mat[i, j] = comp_mat[j, i] = n_comp
            ti_mat[i, j] = ti_mat[j, i] = n_ti
            tv_mat[i, j] = tv_mat[j, i] = n_tv

    return id_mat, p_mat, jc_mat, k2p_mat, comp_mat, ti_mat, tv_mat


def compute_msa_pairwise_matrices(
    alignment: MultipleSeqAlignment,
) -> dict[str, pd.DataFrame]:
    """Compute identity, p-distance, JC69, K2P matrices and pairwise substitution stats."""
    ensure_project_dirs()
    labels, encoded = _encode_alignment(alignment)
    id_mat, p_mat, jc_mat, k2p_mat, comp_mat, ti_mat, tv_mat = _compute_distance_matrices_from_encoded(encoded)

    id_df = pd.DataFrame(np.round(id_mat, 2), index=labels, columns=labels)
    pdist_df = pd.DataFrame(np.round(p_mat, 5), index=labels, columns=labels)
    jc69_df = pd.DataFrame(np.round(jc_mat, 5), index=labels, columns=labels)
    k2p_df = pd.DataFrame(np.round(k2p_mat, 5), index=labels, columns=labels)

    pair_rows: list[dict[str, Any]] = []
    n = len(labels)
    for i in range(n):
        for j in range(i + 1, n):
            n_comp = int(comp_mat[i, j])
            n_ti = int(ti_mat[i, j])
            n_tv = int(tv_mat[i, j])
            n_diff = n_ti + n_tv
            ti_tv_ratio = (n_ti / n_tv) if n_tv > 0 else float("inf")
            pair_rows.append(
                {
                    "taxon_a": labels[i],
                    "taxon_b": labels[j],
                    "comparable_bp": n_comp,
                    "identical_bp": n_comp - n_diff,
                    "transitions_ti": n_ti,
                    "transversions_tv": n_tv,
                    "total_substitutions": n_diff,
                    "ti_tv_ratio": round(ti_tv_ratio, 3) if math.isfinite(ti_tv_ratio) else None,
                    "msa_identity_pct": round(float(id_mat[i, j]), 2),
                    "p_distance": round(float(p_mat[i, j]), 5),
                    "jc69_distance": round(float(jc_mat[i, j]), 5),
                    "k2p_distance": round(float(k2p_mat[i, j]), 5),
                }
            )
    stats_df = pd.DataFrame(pair_rows).sort_values("msa_identity_pct", ascending=False).reset_index(drop=True)

    id_df.to_csv(TABLES_DIR / "msa_pairwise_identity.csv")
    pdist_df.to_csv(TABLES_DIR / "evolutionary_p_distance.csv")
    jc69_df.to_csv(TABLES_DIR / "evolutionary_jc69_distance.csv")
    k2p_df.to_csv(TABLES_DIR / "evolutionary_k2p_distance.csv")
    stats_df.to_csv(TABLES_DIR / "pairwise_substitution_stats.csv", index=False)

    return {
        "identity": id_df,
        "p_distance": pdist_df,
        "jc69": jc69_df,
        "k2p": k2p_df,
        "substitution_stats": stats_df,
    }


def _array_to_biopython_dm(names: list[str], mat: np.ndarray) -> DistanceMatrix:
    """Convert a symmetric NumPy matrix into a Biopython lower-triangular DistanceMatrix."""
    lower_tri = [[float(mat[i, j]) for j in range(i + 1)] for i in range(len(names))]
    return DistanceMatrix(names=names, matrix=lower_tri)


def _df_to_biopython_dm(dist_df: pd.DataFrame) -> DistanceMatrix:
    """Convert a symmetric square pandas DataFrame into a Biopython DistanceMatrix."""
    return _array_to_biopython_dm(list(dist_df.index), dist_df.to_numpy(dtype=np.float64))


def _canonical_split(clade_leaves: set[str], all_leaves: set[str]) -> frozenset[str]:
    """Return canonical representation of an unrooted bipartition split."""
    comp = all_leaves - clade_leaves
    if len(clade_leaves) < len(comp):
        return frozenset(clade_leaves)
    if len(comp) < len(clade_leaves):
        return frozenset(comp)
    return frozenset(min(tuple(sorted(clade_leaves)), tuple(sorted(comp))))


def _extract_unrooted_splits(tree: Tree, all_leaves: set[str]) -> set[frozenset[str]]:
    """Extract all non-trivial unrooted bipartition splits from a phylogenetic tree."""
    splits: set[frozenset[str]] = set()
    for clade in tree.get_nonterminals():
        leaves = {t.name for t in clade.get_terminals() if t.name}
        if 1 < len(leaves) < len(all_leaves) - 1:
            splits.add(_canonical_split(leaves, all_leaves))
    return splits


def _extract_rooted_clades(tree: Tree, all_leaves: set[str]) -> set[frozenset[str]]:
    """Extract all non-trivial rooted clades (size 2..N-1) from a rooted tree (UPGMA)."""
    clades: set[frozenset[str]] = set()
    for clade in tree.get_nonterminals():
        leaves = {t.name for t in clade.get_terminals() if t.name}
        if 1 < len(leaves) < len(all_leaves):
            clades.add(frozenset(leaves))
    return clades


def _clean_inner_labels(tree: Tree) -> None:
    """Remove synthetic Inner* node names produced by Biopython TreeConstruction."""
    for clade in tree.get_nonterminals():
        if clade.name and clade.name.startswith("Inner"):
            clade.name = None


def _annotate_unrooted_bootstrap(
    tree: Tree,
    split_counts: dict[frozenset[str], int],
    n_replicates: int,
    all_leaves: set[str],
) -> None:
    """Attach bootstrap support percentages (0-100) onto internal nodes of an unrooted tree."""
    _clean_inner_labels(tree)
    for clade in tree.get_nonterminals():
        leaves = {t.name for t in clade.get_terminals() if t.name}
        if 1 < len(leaves) < len(all_leaves) - 1:
            split = _canonical_split(leaves, all_leaves)
            pct = round(split_counts.get(split, 0) / n_replicates * 100.0, 1)
            clade.confidence = pct


def _annotate_rooted_bootstrap(
    tree: Tree,
    clade_counts: dict[frozenset[str], int],
    n_replicates: int,
    all_leaves: set[str],
) -> None:
    """Attach bootstrap support percentages (0-100) onto internal nodes of a rooted tree."""
    _clean_inner_labels(tree)
    for clade in tree.get_nonterminals():
        leaves = {t.name for t in clade.get_terminals() if t.name}
        if 1 < len(leaves) < len(all_leaves):
            pct = round(clade_counts.get(frozenset(leaves), 0) / n_replicates * 100.0, 1)
            clade.confidence = pct


# ---------------------------------------------------------------------------
# Exact Maximum Likelihood Phylogenetics (Felsenstein Pruning under K2P / JC69)
# ---------------------------------------------------------------------------


def _k2p_transition_matrix(t: float, kappa: float) -> np.ndarray:
    """Closed-form 4x4 K2P nucleotide substitution probability matrix P(t) for A,C,G,T."""
    t = max(float(t), 0.0)
    beta = 1.0 / (kappa + 2.0)
    alpha = kappa * beta
    e1 = math.exp(-4.0 * beta * t)
    e2 = math.exp(-2.0 * (alpha + beta) * t)

    p_same = 0.25 + 0.25 * e1 + 0.5 * e2
    p_ti = 0.25 + 0.25 * e1 - 0.5 * e2
    p_tv = 0.25 - 0.25 * e1

    # Indices: 0=A, 1=C, 2=G, 3=T. Transitions: (0,2) and (1,3).
    return np.array(
        [
            [p_same, p_tv, p_ti, p_tv],
            [p_tv, p_same, p_tv, p_ti],
            [p_ti, p_tv, p_same, p_tv],
            [p_tv, p_ti, p_tv, p_same],
        ],
        dtype=np.float64,
    )


def _compress_site_patterns(encoded: np.ndarray) -> tuple[list[np.ndarray], np.ndarray]:
    """Compress alignment columns into unique site patterns with multiplicity counts.

    Gaps/ambiguous characters (-1) receive conditional likelihood [1, 1, 1, 1] per
    standard Felsenstein pruning treatment of missing data.
    """
    unique_cols, counts = np.unique(encoded.T, axis=0, return_counts=True)
    n_taxa, n_patterns = encoded.shape[0], unique_cols.shape[0]

    eye4 = np.eye(4, dtype=np.float64)
    ones4 = np.ones(4, dtype=np.float64)
    leaf_likelihoods: list[np.ndarray] = []
    for taxon_idx in range(n_taxa):
        mat = np.empty((n_patterns, 4), dtype=np.float64)
        codes = unique_cols[:, taxon_idx]
        for p_idx, code in enumerate(codes):
            mat[p_idx] = eye4[code] if code >= 0 else ones4
        leaf_likelihoods.append(mat)
    return leaf_likelihoods, counts.astype(np.float64)


def _enumerate_5taxon_topologies() -> list[tuple[tuple[int, int], tuple[int, int], int]]:
    """Enumerate all 15 exact unrooted binary topologies on 5 taxa: ((a, b), (c, d), e)."""
    topologies: list[tuple[tuple[int, int], tuple[int, int], int]] = []
    all_idx = {0, 1, 2, 3, 4}
    for e in range(5):
        rem = sorted(all_idx - {e})
        first = rem[0]
        for partner in rem[1:]:
            pair1 = (first, partner)
            other_two = [x for x in rem if x not in pair1]
            pair2 = (other_two[0], other_two[1])
            if pair1 > pair2:
                pair1, pair2 = pair2, pair1
            topologies.append((pair1, pair2, e))
    return topologies


def _felsenstein_log_likelihood_5taxon(
    topology: tuple[tuple[int, int], tuple[int, int], int],
    branch_lengths: np.ndarray,
    kappa: float,
    leaf_likelihoods: list[np.ndarray],
    pattern_counts: np.ndarray,
) -> float:
    """Compute exact log-likelihood ln(L) for topology ((a,b):t4, (c,d):t5, e:t6) under K2P."""
    (a, b), (c, d), e = topology
    t0, t1, t2, t3, t4, t5, t6 = branch_lengths

    l_u = (leaf_likelihoods[a] @ _k2p_transition_matrix(t0, kappa).T) * (
        leaf_likelihoods[b] @ _k2p_transition_matrix(t1, kappa).T
    )
    l_v = (leaf_likelihoods[c] @ _k2p_transition_matrix(t2, kappa).T) * (
        leaf_likelihoods[d] @ _k2p_transition_matrix(t3, kappa).T
    )
    l_w = (
        (l_u @ _k2p_transition_matrix(t4, kappa).T)
        * (l_v @ _k2p_transition_matrix(t5, kappa).T)
        * (leaf_likelihoods[e] @ _k2p_transition_matrix(t6, kappa).T)
    )
    site_l = np.maximum(0.25 * l_w.sum(axis=1), 1e-300)
    return float(np.sum(pattern_counts * np.log(site_l)))


def _optimize_5taxon_topology(
    topology: tuple[tuple[int, int], tuple[int, int], int],
    leaf_likelihoods: list[np.ndarray],
    pattern_counts: np.ndarray,
    estimate_kappa: bool = True,
    fixed_kappa: float = 2.0,
    init_branches: np.ndarray | None = None,
) -> tuple[float, np.ndarray, float]:
    """Maximize K2P log-likelihood over the 7 branch lengths (and optionally kappa)."""
    if init_branches is None:
        init_branches = np.full(7, 0.04, dtype=np.float64)

    bounds_branches = [(1e-5, 5.0)] * 7

    if estimate_kappa:
        x0 = np.append(init_branches, fixed_kappa)
        bounds = bounds_branches + [(0.2, 20.0)]

        def neg_ll(params: np.ndarray) -> float:
            return -_felsenstein_log_likelihood_5taxon(
                topology, params[:7], float(params[7]), leaf_likelihoods, pattern_counts
            )

        res = minimize(neg_ll, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-8, "maxiter": 120})
        return float(-res.fun), res.x[:7].copy(), float(res.x[7])

    def neg_ll_fixed(branches: np.ndarray) -> float:
        return -_felsenstein_log_likelihood_5taxon(
            topology, branches, fixed_kappa, leaf_likelihoods, pattern_counts
        )

    res = minimize(
        neg_ll_fixed,
        init_branches,
        method="L-BFGS-B",
        bounds=bounds_branches,
        options={"ftol": 1e-7, "maxiter": 80},
    )
    return float(-res.fun), res.x.copy(), fixed_kappa


def _topology_to_biopython_tree(
    topology: tuple[tuple[int, int], tuple[int, int], int],
    branches: np.ndarray,
    labels: list[str],
) -> Tree:
    """Convert an unrooted 5-taxon topology + 7 branch lengths into a Biopython Tree."""
    (a, b), (c, d), e = topology
    t0, t1, t2, t3, t4, t5, t6 = [round(float(x), 6) for x in branches]

    clade_u = Clade(
        branch_length=t4,
        clades=[
            Clade(name=labels[a], branch_length=t0),
            Clade(name=labels[b], branch_length=t1),
        ],
    )
    clade_v = Clade(
        branch_length=t5,
        clades=[
            Clade(name=labels[c], branch_length=t2),
            Clade(name=labels[d], branch_length=t3),
        ],
    )
    clade_e = Clade(name=labels[e], branch_length=t6)
    root = Clade(branch_length=0.0, clades=[clade_u, clade_v, clade_e])
    return Tree(root=root, rooted=False)


def _topology_splits_summary(
    topology: tuple[tuple[int, int], tuple[int, int], int],
    labels: list[str],
) -> str:
    """Return a readable string describing the two internal clades of a 5-taxon tree."""
    (a, b), (c, d), e = topology
    return f"({labels[a]}, {labels[b]}) | ({labels[c]}, {labels[d]}) | [{labels[e]}]"


def build_phylogenetic_trees(
    alignment: MultipleSeqAlignment,
    k2p_df: pd.DataFrame | None = None,
    nj_bootstrap: int = DEFAULT_NJ_BOOTSTRAP,
    ml_bootstrap: int = DEFAULT_ML_BOOTSTRAP,
    seed: int = DEFAULT_RANDOM_SEED,
) -> dict[str, Any]:
    """Reconstruct NJ, UPGMA, and Maximum Likelihood trees with bootstrap support."""
    ensure_project_dirs()
    labels, encoded = _encode_alignment(alignment)
    n_taxa, n_sites = encoded.shape
    all_leaves = set(labels)

    matrices = compute_msa_pairwise_matrices(alignment)
    if k2p_df is None:
        k2p_df = matrices["k2p"]
    jc69_df = matrices["jc69"]

    # 1. Base NJ and UPGMA trees from K2P evolutionary distances
    k2p_dm = _df_to_biopython_dm(k2p_df)
    constructor = DistanceTreeConstructor()
    nj_tree = constructor.nj(k2p_dm)
    upgma_tree = constructor.upgma(k2p_dm)

    # Cross-check with Biopython's built-in identity distance matrix
    bp_dm = DistanceCalculator("identity").get_distance(alignment)
    bp_rows = [[round(bp_dm[r, c], 5) for c in bp_dm.names] for r in bp_dm.names]
    pd.DataFrame(bp_rows, index=bp_dm.names, columns=bp_dm.names).to_csv(
        TABLES_DIR / "biopython_identity_distance.csv"
    )

    # 2. Bootstrap resampling for NJ and UPGMA
    rng = np.random.default_rng(seed)
    nj_split_counts: dict[frozenset[str], int] = {}
    upgma_clade_counts: dict[frozenset[str], int] = {}

    if nj_bootstrap > 0:
        for _ in range(nj_bootstrap):
            col_idx = rng.integers(0, n_sites, size=n_sites)
            boot_encoded = encoded[:, col_idx]
            _, _, _, boot_k2p, _, _, _ = _compute_distance_matrices_from_encoded(boot_encoded)
            boot_dm = _array_to_biopython_dm(labels, boot_k2p)

            boot_nj = constructor.nj(boot_dm)
            for split in _extract_unrooted_splits(boot_nj, all_leaves):
                nj_split_counts[split] = nj_split_counts.get(split, 0) + 1

            boot_upgma = constructor.upgma(boot_dm)
            for clade_set in _extract_rooted_clades(boot_upgma, all_leaves):
                upgma_clade_counts[clade_set] = upgma_clade_counts.get(clade_set, 0) + 1

        _annotate_unrooted_bootstrap(nj_tree, nj_split_counts, nj_bootstrap, all_leaves)
        _annotate_rooted_bootstrap(upgma_tree, upgma_clade_counts, nj_bootstrap, all_leaves)
    else:
        _clean_inner_labels(nj_tree)
        _clean_inner_labels(upgma_tree)

    # 3. Exhaustive Maximum Likelihood tree (K2P via Felsenstein pruning) for 5-taxon datasets
    ml_tree: Tree | None = None
    ml_comp_df = pd.DataFrame()
    ml_split_counts: dict[frozenset[str], int] = {}
    best_kappa = 2.0
    best_ml_ll = None

    if n_taxa == 5:
        topologies = _enumerate_5taxon_topologies()
        leaf_lls, pat_counts = _compress_site_patterns(encoded)

        topo_results: list[dict[str, Any]] = []
        optimized_cache: dict[tuple[tuple[int, int], tuple[int, int], int], tuple[float, np.ndarray, float]] = {}

        for idx, topo in enumerate(topologies, start=1):
            ll, br, est_kappa = _optimize_5taxon_topology(
                topo, leaf_lls, pat_counts, estimate_kappa=True, fixed_kappa=2.0
            )
            optimized_cache[topo] = (ll, br, est_kappa)
            n_params = 8  # 7 branch lengths + 1 Ti/Tv rate parameter (kappa)
            aic = 2 * n_params - 2 * ll
            bic = n_params * math.log(max(1, n_sites)) - 2 * ll
            topo_results.append(
                {
                    "topology_rank": idx,
                    "topology_structure": _topology_splits_summary(topo, labels),
                    "log_likelihood": round(ll, 4),
                    "kappa_est": round(est_kappa, 4),
                    "total_tree_length": round(float(np.sum(br)), 5),
                    "aic": round(aic, 2),
                    "bic": round(bic, 2),
                    "_topo_obj": topo,
                    "_branches": br,
                }
            )

        topo_results.sort(key=lambda r: r["log_likelihood"], reverse=True)
        best_row = topo_results[0]
        best_ml_ll = best_row["log_likelihood"]
        best_kappa = float(best_row["kappa_est"])
        best_topo = best_row["_topo_obj"]
        best_branches = best_row["_branches"]

        for rank, row in enumerate(topo_results, start=1):
            row["topology_rank"] = rank
            row["delta_logL"] = round(row["log_likelihood"] - best_ml_ll, 4)

        ml_comp_df = pd.DataFrame(
            [{k: v for k, v in r.items() if not k.startswith("_")} for r in topo_results]
        )
        ml_comp_df.to_csv(TABLES_DIR / "ml_topology_comparison.csv", index=False)

        ml_tree = _topology_to_biopython_tree(best_topo, best_branches, labels)

        if ml_bootstrap > 0:
            # Evaluate all 15 topologies with warm-start initial branches and MLE kappa
            for _ in range(ml_bootstrap):
                col_idx = rng.integers(0, n_sites, size=n_sites)
                boot_encoded = encoded[:, col_idx]
                b_leaf_lls, b_counts = _compress_site_patterns(boot_encoded)

                rep_best_ll = -float("inf")
                rep_best_topo = best_topo
                for topo in topologies:
                    _, warm_br, _ = optimized_cache[topo]
                    ll_rep, _, _ = _optimize_5taxon_topology(
                        topo,
                        b_leaf_lls,
                        b_counts,
                        estimate_kappa=False,
                        fixed_kappa=best_kappa,
                        init_branches=warm_br,
                    )
                    if ll_rep > rep_best_ll:
                        rep_best_ll = ll_rep
                        rep_best_topo = topo

                (a, b), (c, d), _ = rep_best_topo
                s1 = _canonical_split({labels[a], labels[b]}, all_leaves)
                s2 = _canonical_split({labels[c], labels[d]}, all_leaves)
                ml_split_counts[s1] = ml_split_counts.get(s1, 0) + 1
                ml_split_counts[s2] = ml_split_counts.get(s2, 0) + 1

            _annotate_unrooted_bootstrap(ml_tree, ml_split_counts, ml_bootstrap, all_leaves)

    # 4. Save Newick tree files
    nj_path = PHYLOGENY_DIR / "16s_nj_bootstrap.nwk"
    upgma_path = PHYLOGENY_DIR / "16s_upgma_bootstrap.nwk"
    Phylo.write(nj_tree, str(nj_path), "newick")
    Phylo.write(upgma_tree, str(upgma_path), "newick")

    ml_newick_str = ""
    ml_path = PHYLOGENY_DIR / "16s_ml_bootstrap.nwk"
    if ml_tree is not None:
        Phylo.write(ml_tree, str(ml_path), "newick")
        ml_newick_str = ml_path.read_text(encoding="utf-8").strip()

    # 5. Export consolidated bootstrap support table across splits/clades
    support_rows: list[dict[str, Any]] = []
    seen_splits = set(nj_split_counts.keys()) | set(ml_split_counts.keys())
    if not seen_splits:
        seen_splits = _extract_unrooted_splits(nj_tree, all_leaves)

    for split in sorted(seen_splits, key=lambda s: (len(s), sorted(s))):
        other = sorted(all_leaves - split)
        nj_pct = round(nj_split_counts.get(split, 0) / max(1, nj_bootstrap) * 100.0, 1) if nj_bootstrap else None
        ml_pct = round(ml_split_counts.get(split, 0) / max(1, ml_bootstrap) * 100.0, 1) if (ml_bootstrap and n_taxa == 5) else None
        support_rows.append(
            {
                "bipartition_clade": ", ".join(sorted(split)),
                "complement_taxa": ", ".join(other),
                "nj_bootstrap_pct": nj_pct,
                "nj_replicates": nj_bootstrap,
                "ml_bootstrap_pct": ml_pct,
                "ml_replicates": ml_bootstrap if n_taxa == 5 else 0,
                "in_best_nj_tree": split in _extract_unrooted_splits(nj_tree, all_leaves),
                "in_best_ml_tree": (split in _extract_unrooted_splits(ml_tree, all_leaves)) if ml_tree else False,
            }
        )
    support_df = pd.DataFrame(support_rows)
    if not support_df.empty:
        support_df = support_df.sort_values(
            by=["in_best_ml_tree", "in_best_nj_tree", "nj_bootstrap_pct"],
            ascending=[False, False, False],
        ).reset_index(drop=True)
    support_df.to_csv(TABLES_DIR / "bootstrap_clade_support.csv", index=False)

    return {
        "nj_tree": nj_tree,
        "upgma_tree": upgma_tree,
        "ml_tree": ml_tree,
        "nj_newick": nj_path.read_text(encoding="utf-8").strip(),
        "upgma_newick": upgma_path.read_text(encoding="utf-8").strip(),
        "ml_newick": ml_newick_str,
        "ml_kappa": best_kappa,
        "ml_log_likelihood": best_ml_ll,
        "ml_topology_comparison": ml_comp_df,
        "bootstrap_support": support_df,
        "jc69_df": jc69_df,
        "k2p_df": k2p_df,
    }
