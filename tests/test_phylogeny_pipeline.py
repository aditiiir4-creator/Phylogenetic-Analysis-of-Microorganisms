"""Automated unit and integration tests for the 16S rRNA phylogenetic analysis pipeline."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import nbformat as nbf
import numpy as np
import pandas as pd
import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import src.blast_analysis as blast_mod
import src.msa_analysis as msa_mod
import src.phylogeny as phylo_mod
from src.blast_analysis import compute_pairwise_blast_comparisons, parse_blast_xml, parse_ebi_blast_json
from src.config import (
    ALIGNMENT_DIR,
    FIGURES_DIR,
    NOTEBOOKS_DIR,
    PHYLOGENY_DIR,
    PROCESSED_DIR,
    RAW_FASTA_DIR,
    RAW_GENBANK_DIR,
    TABLES_DIR,
    TARGET_SPECIES,
    SpeciesTarget,
)
from src.msa_analysis import compute_msa_conservation, write_clustal_format, write_mega_format
from src.phylogeny import (
    _k2p_transition_matrix,
    build_phylogenetic_trees,
    compute_msa_pairwise_matrices,
)
from src.sequence_metrics import compute_sequence_composition


def _make_target(key: str, short: str, species: str, gram: str, shape: str, family: str) -> SpeciesTarget:
    return SpeciesTarget(
        key=key,
        species=species,
        short_name=short,
        taxon_id=short.replace(". ", "_").replace(" ", "_"),
        accession=f"TEST_{key.upper()}",
        strain="Type strain",
        gram_reaction=gram,
        shape=shape,
        phylum="Pseudomonadota" if gram == "Negative" else "Bacillota",
        tax_class="Gammaproteobacteria" if gram == "Negative" else "Bacilli",
        order="OrderTest",
        family=family,
        genus=species.split()[0],
        color="#000000",
    )


def test_sequence_composition_exact_counts_and_gc_formula():
    target = _make_target("ecoli", "E. coli", "Escherichia coli", "Negative", "Rod", "Enterobacteriaceae")
    rec = SeqRecord(Seq("AAAATTTTGGGGCCCCNN"), id="TEST_ECOLI")
    metrics = compute_sequence_composition(target, rec)

    assert metrics["length_bp"] == 18
    assert metrics["canonical_bp"] == 16
    assert metrics["ambiguous_bp"] == 2
    assert metrics["count_A"] == 4
    assert metrics["count_T"] == 4
    assert metrics["count_G"] == 4
    assert metrics["count_C"] == 4
    assert metrics["gc_content_pct"] == 50.0
    assert metrics["gc_canonical_pct"] == 50.0
    assert metrics["at_content_pct"] == 50.0
    assert metrics["at_gc_ratio"] == 1.0
    assert metrics["purine_pyrimidine_ratio"] == 1.0


def test_pairwise_blast_local_vs_global_and_xml_parsing(monkeypatch, tmp_path):
    monkeypatch.setattr(blast_mod, "BLAST_DIR", tmp_path / "blast")
    monkeypatch.setattr(blast_mod, "TABLES_DIR", tmp_path / "tables")
    (tmp_path / "blast").mkdir()
    (tmp_path / "tables").mkdir()

    t1 = _make_target("a", "Sp A", "Species alpha", "Negative", "Rod", "Fam1")
    t2 = _make_target("b", "Sp B", "Species beta", "Positive", "Cocci", "Fam2")
    core = "ATGCGTACGTTAGCTAGCATCGATCGATCGATCG"
    r1 = SeqRecord(Seq("AAAAAAAA" + core + "TTTTTTTT"), id="A")
    r2 = SeqRecord(Seq("CCCCCCCC" + core + "GGGGGGGG"), id="B")

    pairwise_df, local_mat, global_mat = compute_pairwise_blast_comparisons([(t1, r1), (t2, r2)])
    row = pairwise_df.iloc[0]

    assert row["local_identity_pct"] == 100.0
    assert row["global_full_identity_pct"] < row["local_identity_pct"]
    assert local_mat.loc["Sp A", "Sp A"] == 100.0
    assert global_mat.loc["Sp A", "Sp B"] == global_mat.loc["Sp B", "Sp A"]

    # Minimal synthetic BLAST XML sanity test
    sample_xml = tmp_path / "sample_blast.xml"
    sample_xml.write_text(
        """<?xml version="1.0"?>
<!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" "http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd">
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_version>BLASTN 2.15.0+</BlastOutput_version>
  <BlastOutput_query-ID>Query_1</BlastOutput_query-ID>
  <BlastOutput_query-def>Sp A</BlastOutput_query-def>
  <BlastOutput_query-len>50</BlastOutput_query-len>
  <BlastOutput_param>
    <Parameters>
      <Parameters_expect>1e-10</Parameters_expect>
    </Parameters>
  </BlastOutput_param>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_iter-num>1</Iteration_iter-num>
      <Iteration_query-len>50</Iteration_query-len>
      <Iteration_hits>
        <Hit>
          <Hit_num>1</Hit_num>
          <Hit_id>ref|NR_TEST.1|</Hit_id>
          <Hit_def>Species alpha 16S ribosomal RNA</Hit_def>
          <Hit_accession>NR_TEST</Hit_accession>
          <Hit_len>50</Hit_len>
          <Hit_hsps>
            <Hsp>
              <Hsp_num>1</Hsp_num>
              <Hsp_bit-score>93.5</Hsp_bit-score>
              <Hsp_evalue>1e-25</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>50</Hsp_query-to>
              <Hsp_hit-from>1</Hsp_hit-from>
              <Hsp_hit-to>50</Hsp_hit-to>
              <Hsp_identity>50</Hsp_identity>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>50</Hsp_align-len>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>
""",
        encoding="utf-8",
    )
    hits_df = parse_blast_xml(sample_xml, records=[(t1, r1)], hitlist_size=5)
    assert len(hits_df) == 1
    assert hits_df.iloc[0]["identity_pct"] == 100.0
    assert hits_df.iloc[0]["query_coverage_pct"] == 100.0

    # EBI NCBI BLAST+ JSON parser test
    ebi_payload = [
        {
            "query_len": 50,
            "version": "BLASTN 2.16.0+",
            "hits": [
                {
                    "hit_acc": "ACC_1",
                    "hit_desc": "Species alpha 16S rRNA",
                    "hit_hsps": [
                        {
                            "hsp_align_len": 50,
                            "hsp_identity": 100.0,
                            "hsp_mseq": "|" * 50,
                            "hsp_query_from": 1,
                            "hsp_query_to": 50,
                            "hsp_gaps": 0,
                            "hsp_expect": 0.0,
                            "hsp_bit_score": 95.0,
                        }
                    ],
                }
            ],
        }
    ]
    ebi_df = parse_ebi_blast_json(ebi_payload, records=[(t1, r1)], hitlist_size=5)
    assert len(ebi_df) == 1
    assert ebi_df.iloc[0]["identities"] == 50
    assert ebi_df.iloc[0]["identity_pct"] == 100.0


def test_distance_models_p_jc69_k2p_exact_math(monkeypatch, tmp_path):
    monkeypatch.setattr(phylo_mod, "TABLES_DIR", tmp_path / "tables")
    (tmp_path / "tables").mkdir()

    # 10 bases: 8 identical, 1 transition (A->G at pos 8), 1 transversion (A->C at pos 9)
    aln = MultipleSeqAlignment(
        [
            SeqRecord(Seq("AAAAAAAA" + "A" + "A"), id="Taxon1"),
            SeqRecord(Seq("AAAAAAAA" + "G" + "C"), id="Taxon2"),
        ]
    )
    mats = compute_msa_pairwise_matrices(aln)
    stats = mats["substitution_stats"].iloc[0]

    assert stats["comparable_bp"] == 10
    assert stats["transitions_ti"] == 1
    assert stats["transversions_tv"] == 1
    assert stats["ti_tv_ratio"] == 1.0
    assert mats["identity"].loc["Taxon1", "Taxon2"] == 80.0
    assert mats["p_distance"].loc["Taxon1", "Taxon2"] == pytest.approx(0.2, abs=1e-5)

    expected_jc69 = -0.75 * math.log(1.0 - (4.0 / 3.0) * 0.2)
    expected_k2p = -0.5 * math.log(1.0 - 0.2 - 0.1) - 0.25 * math.log(1.0 - 0.2)
    assert mats["jc69"].loc["Taxon1", "Taxon2"] == pytest.approx(expected_jc69, abs=1e-5)
    assert mats["k2p"].loc["Taxon1", "Taxon2"] == pytest.approx(expected_k2p, abs=1e-5)


def test_k2p_matrix_properties_and_ml_bootstrap_recovers_true_clades(monkeypatch, tmp_path):
    monkeypatch.setattr(phylo_mod, "TABLES_DIR", tmp_path / "tables")
    monkeypatch.setattr(phylo_mod, "PHYLOGENY_DIR", tmp_path / "phylo")
    (tmp_path / "tables").mkdir()
    (tmp_path / "phylo").mkdir()

    # Check K2P transition matrix row sums and JC69 equivalence at kappa=1.0
    p0 = _k2p_transition_matrix(0.0, kappa=3.0)
    assert np.allclose(p0, np.eye(4))
    p_k2p = _k2p_transition_matrix(0.25, kappa=2.5)
    assert np.allclose(p_k2p.sum(axis=1), np.ones(4))
    p_jc = _k2p_transition_matrix(0.25, kappa=1.0)
    assert np.isclose(p_jc[0, 1], p_jc[0, 2])  # transition == transversion when kappa=1

    # Synthetic 5-taxon alignment generated with genuine synapomorphies on both internal edges:
    # - conserved backbone (80 bp)
    # - split {T1, T2} vs {T3, T4, T5}: 6 shared substitutions on (T1, T2) stem
    # - split {T3, T4} vs {T1, T2, T5}: 6 shared substitutions on (T3, T4) stem
    # - plus taxon-specific terminal substitutions
    backbone = "ACGT" * 20
    s1 = backbone + "AAAAAA" + "CCCCCC" + "GGGG" + "AAAA"
    s2 = backbone + "AAAAAA" + "CCCCCC" + "GGGA" + "AAAA"
    s3 = backbone + "TTTTTT" + "GGGGGG" + "TTTT" + "TTTT"
    s4 = backbone + "TTTTTT" + "GGGGGG" + "TTTC" + "TTTT"
    s5 = backbone + "TTTTTT" + "CCCCCC" + "CCCC" + "GGGG"

    aln = MultipleSeqAlignment(
        [
            SeqRecord(Seq(s1 * 4), id="T1"),
            SeqRecord(Seq(s2 * 4), id="T2"),
            SeqRecord(Seq(s3 * 4), id="T3"),
            SeqRecord(Seq(s4 * 4), id="T4"),
            SeqRecord(Seq(s5 * 4), id="T5"),
        ]
    )

    phylo = build_phylogenetic_trees(aln, nj_bootstrap=50, ml_bootstrap=25, seed=7)
    support_df = phylo["bootstrap_support"]
    top_topo = phylo["ml_topology_comparison"].iloc[0]["topology_structure"]

    assert "(T1, T2)" in top_topo and "(T3, T4)" in top_topo
    t1_t2_row = support_df[support_df["bipartition_clade"] == "T1, T2"].iloc[0]
    assert t1_t2_row["nj_bootstrap_pct"] >= 95.0
    assert t1_t2_row["ml_bootstrap_pct"] >= 95.0


def test_msa_conservation_and_mega_clustal_exports(monkeypatch, tmp_path):
    monkeypatch.setattr(msa_mod, "TABLES_DIR", tmp_path / "tables")
    (tmp_path / "tables").mkdir()

    aln = MultipleSeqAlignment(
        [
            SeqRecord(Seq("ATGCGT--AA"), id="Sp1"),
            SeqRecord(Seq("ATGCGT--AA"), id="Sp2"),
            SeqRecord(Seq("ATGCGG--TT"), id="Sp3"),
            SeqRecord(Seq("TTGCGGAATT"), id="Sp4"),
        ]
    )
    summary, profile_df = compute_msa_conservation(aln, window_size=4, step_size=2)
    assert summary["alignment_length_bp"] == 10
    assert summary["gap_containing_columns"] == 2
    assert summary["parsimony_informative_sites"] >= 2
    assert not profile_df.empty

    meg_path = tmp_path / "test.meg"
    aln_path = tmp_path / "test.aln"
    write_mega_format(aln, meg_path)
    write_clustal_format(aln, aln_path, header_note="Test Aligner")
    assert meg_path.read_text(encoding="utf-8").startswith("#mega")
    assert "CLUSTAL" in aln_path.read_text(encoding="utf-8")


def test_generated_project_outputs_exist_and_are_valid():
    """Verify full NCBI-backed pipeline artifacts, BLAST verification, trees, figures, and notebook."""
    metadata_csv = PROCESSED_DIR / "species_metadata.csv"
    if not metadata_csv.exists():
        pytest.skip("Run `python run_pipeline.py` first to generate real NCBI outputs.")

    meta_df = pd.read_csv(metadata_csv)
    assert len(meta_df) == 5
    assert set(meta_df["species"]) == {t.species for t in TARGET_SPECIES}
    assert set(meta_df["gram_reaction"]) == {"Negative", "Positive"}
    assert set(meta_df["shape"]) == {"Rod", "Cocci"}
    assert (meta_df["length_bp"] >= 1400).all()

    for t in TARGET_SPECIES:
        assert (RAW_FASTA_DIR / f"{t.key}_{t.accession}.fasta").exists()
        assert (RAW_GENBANK_DIR / f"{t.key}_{t.accession}.gb").exists()

    comp_df = pd.read_csv(TABLES_DIR / "nucleotide_composition.csv")
    assert len(comp_df) == 5
    assert ((comp_df["gc_content_pct"] > 45) & (comp_df["gc_content_pct"] < 65)).all()

    # Verify NCBI BLASTn top hits if present
    blast_hits_csv = TABLES_DIR / "ncbi_blastn_top_hits.csv"
    assert blast_hits_csv.exists(), "Expected NCBI BLASTn verification hits table."
    hits_df = pd.read_csv(blast_hits_csv)
    top1 = hits_df[hits_df["hit_rank"] == 1]
    assert len(top1) == 5
    assert (top1["identity_pct"] >= 99.0).all()

    # Check K2P evolutionary distances reflect Enterobacteriaceae sister pairing
    k2p_df = pd.read_csv(TABLES_DIR / "evolutionary_k2p_distance.csv", index_col=0)
    assert k2p_df.loc["E_coli", "S_enterica"] < k2p_df.loc["E_coli", "P_aeruginosa"]
    assert k2p_df.loc["E_coli", "P_aeruginosa"] < k2p_df.loc["E_coli", "B_subtilis"]
    assert k2p_df.loc["B_subtilis", "S_aureus"] < k2p_df.loc["B_subtilis", "E_coli"]

    # Check bootstrap clade support table
    boot_df = pd.read_csv(TABLES_DIR / "bootstrap_clade_support.csv")
    assert not boot_df.empty
    assert ((boot_df["nj_bootstrap_pct"] >= 0) & (boot_df["nj_bootstrap_pct"] <= 100)).all()
    assert ((boot_df["ml_bootstrap_pct"] >= 0) & (boot_df["ml_bootstrap_pct"] <= 100)).all()

    # Check alignment & Newick outputs
    assert (ALIGNMENT_DIR / "aligned_16s_rrna.fasta").exists()
    assert (ALIGNMENT_DIR / "aligned_16s_rrna.aln").exists()
    assert (ALIGNMENT_DIR / "aligned_16s_rrna.meg").exists()
    assert (PHYLOGENY_DIR / "16s_nj_bootstrap.nwk").exists()
    assert (PHYLOGENY_DIR / "16s_ml_bootstrap.nwk").exists()
    assert (PHYLOGENY_DIR / "16s_upgma_bootstrap.nwk").exists()

    # Check all 6 figures
    expected_figs = [
        "fig1_nucleotide_composition_and_gc.png",
        "fig2_identity_and_k2p_heatmaps.png",
        "fig3_phylogenetic_trees_bootstrap.png",
        "fig4_conserved_vs_variable_regions.png",
        "fig5_blast_local_vs_global_and_titv.png",
        "fig6_upgma_bootstrap_tree.png",
    ]
    for fig_name in expected_figs:
        fig_path = FIGURES_DIR / fig_name
        assert fig_path.exists() and fig_path.stat().st_size > 10_000

    # Check valid notebook schema
    nb_path = NOTEBOOKS_DIR / "phylogenetic_analysis_16s_rrna.ipynb"
    assert nb_path.exists()
    nb_obj = nbf.read(str(nb_path), as_version=4)
    nbf.validate(nb_obj)
