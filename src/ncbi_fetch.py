"""NCBI Entrez 16S rRNA sequence retrieval and metadata validation."""

from __future__ import annotations

import csv
import time
from pathlib import Path
from typing import Any

import requests
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord

from src.config import (
    NCBI_EMAIL,
    NCBI_EUTILS_BASE,
    NCBI_TOOL,
    PROCESSED_DIR,
    RAW_FASTA_DIR,
    RAW_GENBANK_DIR,
    TARGET_SPECIES,
    SpeciesTarget,
    ensure_project_dirs,
)


def _fetch_text_eutils(db: str, accession: str, rettype: str, retmode: str = "text") -> str:
    """Download a raw record from NCBI E-utilities with fallback HTTP client."""
    Entrez.email = NCBI_EMAIL
    Entrez.tool = NCBI_TOOL
    try:
        with Entrez.efetch(db=db, id=accession, rettype=rettype, retmode=retmode) as handle:
            content = handle.read()
        if isinstance(content, bytes):
            content = content.decode("utf-8")
        return content
    except Exception:
        params = {
            "db": db,
            "id": accession,
            "rettype": rettype,
            "retmode": retmode,
            "tool": NCBI_TOOL,
            "email": NCBI_EMAIL,
        }
        resp = requests.get(f"{NCBI_EUTILS_BASE}/efetch.fcgi", params=params, timeout=30)
        resp.raise_for_status()
        return resp.text


def _find_existing_file(directory: Path, key: str, suffix: str) -> Path | None:
    """Locate an existing raw file matching species key and suffix."""
    matches = sorted(directory.glob(f"{key}_*{suffix}"))
    return matches[0] if matches else None


def fetch_species_sequences(force_download: bool = False) -> list[dict[str, Any]]:
    """Retrieve (or load cached) FASTA and GenBank 16S rRNA records for all target species."""
    ensure_project_dirs()
    metadata_rows: list[dict[str, Any]] = []
    combined_records: list[SeqRecord] = []

    for idx, target in enumerate(TARGET_SPECIES):
        fasta_path = RAW_FASTA_DIR / f"{target.key}_{target.accession}.fasta"
        gb_path = RAW_GENBANK_DIR / f"{target.key}_{target.accession}.gb"

        if force_download or not fasta_path.exists():
            if idx > 0:
                time.sleep(0.4)
            fasta_text = _fetch_text_eutils("nuccore", target.accession, rettype="fasta", retmode="text")
            if not fasta_text.strip().startswith(">"):
                raise ValueError(f"Unexpected FASTA response for {target.accession}: {fasta_text[:120]}")
            fasta_path.write_text(fasta_text.strip() + "\n", encoding="utf-8")

        if force_download or not gb_path.exists():
            time.sleep(0.4)
            gb_text = _fetch_text_eutils("nuccore", target.accession, rettype="gb", retmode="text")
            if "LOCUS" not in gb_text[:200]:
                raise ValueError(f"Unexpected GenBank response for {target.accession}: {gb_text[:120]}")
            gb_path.write_text(gb_text.strip() + "\n", encoding="utf-8")

        fasta_record = SeqIO.read(str(fasta_path), "fasta")
        gb_record = SeqIO.read(str(gb_path), "genbank") if gb_path.exists() else None

        seq_len = len(fasta_record.seq)
        if seq_len < 1200 or seq_len > 1800:
            raise ValueError(
                f"Expected near-full-length 16S rRNA (~1200-1800 bp) for {target.species}, got {seq_len} bp"
            )

        organism = gb_record.annotations.get("organism", target.species) if gb_record else target.species
        genus_token = target.species.split()[0].lower()
        if genus_token not in organism.lower() and genus_token not in fasta_record.description.lower():
            raise ValueError(f"Organism mismatch for {target.accession}: expected {target.species}, got {organism}")

        taxonomy_list = gb_record.annotations.get("taxonomy", []) if gb_record else []
        accession_version = gb_record.id if gb_record else fasta_record.id

        combined_records.append(
            SeqRecord(
                fasta_record.seq.upper(),
                id=target.taxon_id,
                name=target.taxon_id,
                description=f"{accession_version} | {target.species} ({target.strain}) 16S rRNA gene",
            )
        )

        metadata_rows.append(
            {
                "key": target.key,
                "taxon_id": target.taxon_id,
                "short_name": target.short_name,
                "species": target.species,
                "accession": accession_version,
                "strain": target.strain,
                "gram_reaction": target.gram_reaction,
                "shape": target.shape,
                "phylum": target.phylum,
                "class": target.tax_class,
                "order": target.order,
                "family": target.family,
                "genus": target.genus,
                "length_bp": seq_len,
                "ncbi_description": fasta_record.description,
                "ncbi_organism": organism,
                "ncbi_taxonomy": "; ".join(taxonomy_list),
                "ncbi_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{accession_version}",
                "fasta_file": str(fasta_path.relative_to(PROCESSED_DIR.parent.parent)).replace("\\", "/"),
                "genbank_file": str(gb_path.relative_to(PROCESSED_DIR.parent.parent)).replace("\\", "/"),
            }
        )

    combined_fasta = PROCESSED_DIR / "all_16s_rrna.fasta"
    SeqIO.write(combined_records, str(combined_fasta), "fasta")

    metadata_csv = PROCESSED_DIR / "species_metadata.csv"
    if metadata_rows:
        with metadata_csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(metadata_rows[0].keys()))
            writer.writeheader()
            writer.writerows(metadata_rows)

    return metadata_rows


def load_species_records() -> list[tuple[SpeciesTarget, SeqRecord]]:
    """Load individual FASTA records in canonical TARGET_SPECIES order."""
    records: list[tuple[SpeciesTarget, SeqRecord]] = []
    for target in TARGET_SPECIES:
        fasta_path = RAW_FASTA_DIR / f"{target.key}_{target.accession}.fasta"
        if not fasta_path.exists():
            existing = _find_existing_file(RAW_FASTA_DIR, target.key, ".fasta")
            if existing is None:
                raise FileNotFoundError(
                    f"Missing FASTA file for {target.species}. Run fetch_species_sequences() first."
                )
            fasta_path = existing
        rec = SeqIO.read(str(fasta_path), "fasta")
        records.append((target, rec))
    return records
