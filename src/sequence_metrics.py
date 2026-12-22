"""Nucleotide composition, GC content, and comparative morphology summaries."""

from __future__ import annotations

import json
from typing import Any

import pandas as pd
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction

from src.config import TABLES_DIR, SpeciesTarget, ensure_project_dirs


def compute_sequence_composition(target: SpeciesTarget, record: SeqRecord) -> dict[str, Any]:
    """Compute base counts, nucleotide percentages, GC/AT content, and ratios."""
    seq = record.seq.upper()
    seq_str = str(seq)
    total_len = len(seq_str)

    count_a = seq_str.count("A")
    count_t = seq_str.count("T")
    count_g = seq_str.count("G")
    count_c = seq_str.count("C")
    canonical_sum = count_a + count_t + count_g + count_c
    ambiguous_bp = total_len - canonical_sum

    gc_biopython_pct = float(gc_fraction(seq) * 100.0)
    gc_canonical_pct = ((count_g + count_c) / canonical_sum * 100.0) if canonical_sum else 0.0
    at_pct = ((count_a + count_t) / canonical_sum * 100.0) if canonical_sum else 0.0

    purine_count = count_a + count_g
    pyrimidine_count = count_t + count_c

    return {
        "key": target.key,
        "taxon_id": target.taxon_id,
        "short_name": target.short_name,
        "species": target.species,
        "accession": target.accession,
        "strain": target.strain,
        "gram_reaction": target.gram_reaction,
        "shape": target.shape,
        "phylum": target.phylum,
        "tax_class": target.tax_class,
        "family": target.family,
        "length_bp": total_len,
        "canonical_bp": canonical_sum,
        "ambiguous_bp": ambiguous_bp,
        "count_A": count_a,
        "count_T": count_t,
        "count_G": count_g,
        "count_C": count_c,
        "pct_A": round(count_a / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pct_T": round(count_t / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pct_G": round(count_g / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pct_C": round(count_c / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "gc_content_pct": round(gc_biopython_pct, 2),
        "gc_canonical_pct": round(gc_canonical_pct, 2),
        "at_content_pct": round(at_pct, 2),
        "purine_pct": round(purine_count / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pyrimidine_pct": round(pyrimidine_count / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "at_gc_ratio": round((count_a + count_t) / (count_g + count_c), 3) if (count_g + count_c) else 0.0,
        "purine_pyrimidine_ratio": round(purine_count / pyrimidine_count, 3) if pyrimidine_count else 0.0,
    }


def analyze_all_compositions(records: list[tuple[SpeciesTarget, SeqRecord]]) -> pd.DataFrame:
    """Compute composition metrics across all species and export CSV, JSON, and phenotype table."""
    ensure_project_dirs()
    rows = [compute_sequence_composition(target, record) for target, record in records]
    df = pd.DataFrame(rows)

    df.to_csv(TABLES_DIR / "nucleotide_composition.csv", index=False)
    (TABLES_DIR / "nucleotide_composition.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")

    # Comparative microbiology summary table requested for academic reporting
    comp_table = df[
        [
            "species",
            "short_name",
            "accession",
            "strain",
            "gram_reaction",
            "shape",
            "phylum",
            "family",
            "length_bp",
            "gc_content_pct",
        ]
    ]
    comp_table.to_csv(TABLES_DIR / "comparative_species_characteristics.csv", index=False)
    return df
