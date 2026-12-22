"""Central configuration and species metadata for 16S rRNA phylogenetic analysis."""

from __future__ import annotations

from dataclasses import dataclass
import os
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data"
RAW_FASTA_DIR = DATA_DIR / "raw" / "fasta"
RAW_GENBANK_DIR = DATA_DIR / "raw" / "genbank"
PROCESSED_DIR = DATA_DIR / "processed"

RESULTS_DIR = BASE_DIR / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
BLAST_DIR = RESULTS_DIR / "blast"
ALIGNMENT_DIR = RESULTS_DIR / "alignment"
PHYLOGENY_DIR = RESULTS_DIR / "phylogeny"

NOTEBOOKS_DIR = BASE_DIR / "notebooks"
DOCS_DIR = BASE_DIR / "docs"

NCBI_EMAIL = os.environ.get("BIOINFORMATICS_EMAIL", "bioinformatics.pipeline@users.noreply.github.com")
NCBI_TOOL = "phylogenetic_analysis_microorganisms"
NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EBI_CLUSTALO_BASE = "https://www.ebi.ac.uk/Tools/services/rest/clustalo"
EBI_BLAST_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"
NCBI_BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"

# Default reproducible bootstrap replicates
DEFAULT_NJ_BOOTSTRAP = 1000
DEFAULT_ML_BOOTSTRAP = 500
DEFAULT_RANDOM_SEED = 42


@dataclass(frozen=True)
class SpeciesTarget:
    """Metadata and curated NCBI RefSeq accession for a target bacterial species."""

    key: str
    species: str
    short_name: str
    taxon_id: str
    accession: str
    strain: str
    gram_reaction: str
    shape: str
    phylum: str
    tax_class: str
    order: str
    family: str
    genus: str
    color: str


TARGET_SPECIES: tuple[SpeciesTarget, ...] = (
    SpeciesTarget(
        key="escherichia_coli",
        species="Escherichia coli",
        short_name="E. coli",
        taxon_id="E_coli",
        accession="NR_102804.1",
        strain="K-12 substr. MG1655",
        gram_reaction="Negative",
        shape="Rod",
        phylum="Pseudomonadota",
        tax_class="Gammaproteobacteria",
        order="Enterobacterales",
        family="Enterobacteriaceae",
        genus="Escherichia",
        color="#1f77b4",
    ),
    SpeciesTarget(
        key="bacillus_subtilis",
        species="Bacillus subtilis",
        short_name="B. subtilis",
        taxon_id="B_subtilis",
        accession="NR_112116.2",
        strain="IAM 12118",
        gram_reaction="Positive",
        shape="Rod",
        phylum="Bacillota",
        tax_class="Bacilli",
        order="Bacillales",
        family="Bacillaceae",
        genus="Bacillus",
        color="#d62728",
    ),
    SpeciesTarget(
        key="staphylococcus_aureus",
        species="Staphylococcus aureus",
        short_name="S. aureus",
        taxon_id="S_aureus",
        accession="NR_118997.2",
        strain="ATCC 12600",
        gram_reaction="Positive",
        shape="Cocci",
        phylum="Bacillota",
        tax_class="Bacilli",
        order="Bacillales",
        family="Staphylococcaceae",
        genus="Staphylococcus",
        color="#ff7f0e",
    ),
    SpeciesTarget(
        key="pseudomonas_aeruginosa",
        species="Pseudomonas aeruginosa",
        short_name="P. aeruginosa",
        taxon_id="P_aeruginosa",
        accession="NR_117678.1",
        strain="DSM 50071",
        gram_reaction="Negative",
        shape="Rod",
        phylum="Pseudomonadota",
        tax_class="Gammaproteobacteria",
        order="Pseudomonadales",
        family="Pseudomonadaceae",
        genus="Pseudomonas",
        color="#2ca02c",
    ),
    SpeciesTarget(
        key="salmonella_enterica",
        species="Salmonella enterica",
        short_name="S. enterica",
        taxon_id="S_enterica",
        accession="NR_119108.1",
        strain="subsp. enterica serovar Typhimurium ATCC 13311",
        gram_reaction="Negative",
        shape="Rod",
        phylum="Pseudomonadota",
        tax_class="Gammaproteobacteria",
        order="Enterobacterales",
        family="Enterobacteriaceae",
        genus="Salmonella",
        color="#17becf",
    ),
)


def ensure_project_dirs() -> None:
    """Create all expected data, results, docs, and notebook directories."""
    for directory in (
        RAW_FASTA_DIR,
        RAW_GENBANK_DIR,
        PROCESSED_DIR,
        TABLES_DIR,
        FIGURES_DIR,
        BLAST_DIR,
        ALIGNMENT_DIR,
        PHYLOGENY_DIR,
        NOTEBOOKS_DIR,
        DOCS_DIR,
    ):
        directory.mkdir(parents=True, exist_ok=True)
