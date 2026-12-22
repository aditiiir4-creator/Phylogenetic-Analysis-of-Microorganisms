"""Pairwise BLASTn-style alignment comparisons and live NCBI BLASTn verification."""

from __future__ import annotations

import json
import re
import time
from typing import Any

import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.Blast import NCBIXML
from Bio.SeqRecord import SeqRecord

from src.config import (
    BLAST_DIR,
    EBI_BLAST_BASE,
    NCBI_BLAST_URL,
    NCBI_EMAIL,
    NCBI_TOOL,
    TABLES_DIR,
    SpeciesTarget,
    ensure_project_dirs,
)


def _create_blastn_local_aligner() -> PairwiseAligner:
    """Local aligner calibrated with NCBI BLASTn nucleotide scoring."""
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -2.0
    return aligner


def _create_global_aligner() -> PairwiseAligner:
    """Global Needleman-Wunsch aligner for full-length pairwise comparison."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    return aligner


def compute_pairwise_blast_comparisons(
    records: list[tuple[SpeciesTarget, SeqRecord]],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compare all species pairs using local (BLASTn-style) and global alignment."""
    ensure_project_dirs()
    local_aligner = _create_blastn_local_aligner()
    global_aligner = _create_global_aligner()

    n = len(records)
    labels = [t.short_name for t, _ in records]
    local_mat = [[100.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    global_mat = [[100.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    pair_rows: list[dict[str, Any]] = []
    excerpt_blocks: list[str] = []

    for i in range(n):
        target_a, rec_a = records[i]
        seq_a = str(rec_a.seq).upper()
        for j in range(i + 1, n):
            target_b, rec_b = records[j]
            seq_b = str(rec_b.seq).upper()

            local_aln = local_aligner.align(seq_a, seq_b)[0]
            local_counts = local_aln.counts()
            local_aln_len = len(local_aln[0])
            local_identical = int(local_counts.identities)
            local_mismatches = int(local_counts.mismatches)
            local_gaps = int(
                local_counts.internal_gaps + local_counts.left_gaps + local_counts.right_gaps
            )
            local_id_pct = (local_identical / local_aln_len * 100.0) if local_aln_len else 0.0

            a_blocks, b_blocks = local_aln.aligned
            span_a = int(a_blocks[-1][1] - a_blocks[0][0]) if len(a_blocks) else 0
            span_b = int(b_blocks[-1][1] - b_blocks[0][0]) if len(b_blocks) else 0
            cov_a_pct = span_a / len(seq_a) * 100.0 if seq_a else 0.0
            cov_b_pct = span_b / len(seq_b) * 100.0 if seq_b else 0.0

            global_aln = global_aligner.align(seq_a, seq_b)[0]
            global_counts = global_aln.counts()
            global_aln_len = len(global_aln[0])
            global_identical = int(global_counts.identities)
            global_mismatches = int(global_counts.mismatches)
            global_comparable = global_identical + global_mismatches
            global_full_id_pct = (global_identical / global_aln_len * 100.0) if global_aln_len else 0.0
            global_ungapped_id_pct = (
                (global_identical / global_comparable * 100.0) if global_comparable else 0.0
            )

            local_mat[i][j] = local_mat[j][i] = round(local_id_pct, 2)
            global_mat[i][j] = global_mat[j][i] = round(global_full_id_pct, 2)

            pair_rows.append(
                {
                    "species_a": target_a.species,
                    "short_a": target_a.short_name,
                    "accession_a": target_a.accession,
                    "species_b": target_b.species,
                    "short_b": target_b.short_name,
                    "accession_b": target_b.accession,
                    "same_family": target_a.family == target_b.family,
                    "same_gram_reaction": target_a.gram_reaction == target_b.gram_reaction,
                    "local_score": round(float(local_aln.score), 1),
                    "local_align_len_bp": local_aln_len,
                    "local_identities": local_identical,
                    "local_mismatches": local_mismatches,
                    "local_gaps": local_gaps,
                    "local_identity_pct": round(local_id_pct, 2),
                    "query_coverage_a_pct": round(cov_a_pct, 2),
                    "query_coverage_b_pct": round(cov_b_pct, 2),
                    "global_align_len_bp": global_aln_len,
                    "global_identities": global_identical,
                    "global_full_identity_pct": round(global_full_id_pct, 2),
                    "global_ungapped_identity_pct": round(global_ungapped_id_pct, 2),
                }
            )

            excerpt_blocks.append(
                f"=== {target_a.species} ({target_a.accession}) vs {target_b.species} ({target_b.accession}) ===\n"
                f"Local BLASTn-style Score: {local_aln.score:.1f} | Identity: {local_identical}/{local_aln_len} ({local_id_pct:.2f}%) | "
                f"Gaps: {local_gaps} | Coverage: {cov_a_pct:.1f}% / {cov_b_pct:.1f}%\n"
                f"Global Identity (with gaps): {global_full_id_pct:.2f}% | Global Identity (ungapped comparable): {global_ungapped_id_pct:.2f}%\n"
                + "\n".join(str(local_aln).splitlines()[:12])
                + "\n"
            )

    pairwise_df = (
        pd.DataFrame(pair_rows)
        .sort_values("local_identity_pct", ascending=False)
        .reset_index(drop=True)
    )
    local_matrix_df = pd.DataFrame(local_mat, index=labels, columns=labels)
    global_matrix_df = pd.DataFrame(global_mat, index=labels, columns=labels)

    pairwise_df.to_csv(BLAST_DIR / "pairwise_blast_comparison.csv", index=False)
    pairwise_df.to_csv(TABLES_DIR / "pairwise_blast_comparison.csv", index=False)
    local_matrix_df.to_csv(TABLES_DIR / "pairwise_local_identity_matrix.csv")
    global_matrix_df.to_csv(TABLES_DIR / "pairwise_global_identity_matrix.csv")
    (BLAST_DIR / "blast_alignment_excerpts.txt").write_text("\n".join(excerpt_blocks), encoding="utf-8")

    return pairwise_df, local_matrix_df, global_matrix_df


def _submit_ncbi_blast_batch(
    multi_fasta: str,
    database: str = "16S_ribosomal_RNA",
    hitlist_size: int = 5,
    timeout_seconds: int = 240,
) -> str:
    """Submit a batch FASTA query to NCBI BLAST CGI and poll until XML completes."""
    put_resp = requests.post(
        NCBI_BLAST_URL,
        data={
            "CMD": "Put",
            "PROGRAM": "blastn",
            "DATABASE": database,
            "QUERY": multi_fasta,
            "HITLIST_SIZE": str(hitlist_size),
            "EXPECT": "1e-10",
            "MEGABLAST": "yes",
            "TOOL": NCBI_TOOL,
            "EMAIL": NCBI_EMAIL,
        },
        timeout=30,
    )
    put_resp.raise_for_status()

    rid_match = re.search(r"RID\s*=\s*([A-Z0-9]+)", put_resp.text)
    if not rid_match:
        raise RuntimeError("NCBI BLAST submission did not return a Request ID (RID).")
    rid = rid_match.group(1)

    rtoe_match = re.search(r"RTOE\s*=\s*(\d+)", put_resp.text)
    rtoe = int(rtoe_match.group(1)) if rtoe_match else 12
    time.sleep(max(10, min(rtoe, 25)))

    deadline = time.time() + timeout_seconds
    while time.time() < deadline:
        status_resp = requests.get(
            NCBI_BLAST_URL,
            params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid},
            timeout=30,
        )
        status_resp.raise_for_status()
        status_text = status_resp.text
        if "Status=READY" in status_text:
            break
        if "Status=FAILED" in status_text or "Status=UNKNOWN" in status_text:
            raise RuntimeError(f"NCBI BLAST job {rid} failed: {status_text[:300]}")
        time.sleep(10)
    else:
        raise TimeoutError(f"NCBI BLAST job {rid} timed out after {timeout_seconds}s")

    xml_resp = requests.get(
        NCBI_BLAST_URL,
        params={
            "CMD": "Get",
            "FORMAT_TYPE": "XML",
            "RID": rid,
            "HITLIST_SIZE": str(hitlist_size),
        },
        timeout=60,
    )
    xml_resp.raise_for_status()
    if "<BlastOutput>" not in xml_resp.text:
        raise RuntimeError(f"Unexpected BLAST XML payload for RID {rid}")
    return xml_resp.text


def parse_blast_xml(
    xml_path: str | Any,
    records: list[tuple[SpeciesTarget, SeqRecord]],
    hitlist_size: int = 5,
) -> pd.DataFrame:
    """Parse an NCBI BLASTn XML output file into a structured top-hits DataFrame."""
    all_hits: list[dict[str, Any]] = []
    with open(xml_path, "r", encoding="utf-8") as xml_handle:
        blast_records = list(NCBIXML.parse(xml_handle))

    for (target, record), blast_rec in zip(records, blast_records):
        q_len = blast_rec.query_length or len(record.seq)
        for rank, alignment in enumerate(blast_rec.alignments[:hitlist_size], start=1):
            if not alignment.hsps:
                continue
            hsp = alignment.hsps[0]
            pct_id = (hsp.identities / hsp.align_length * 100.0) if hsp.align_length else 0.0
            q_cov = ((hsp.query_end - hsp.query_start + 1) / q_len * 100.0) if q_len else 0.0
            gaps = int(hsp.gaps) if hsp.gaps is not None else 0
            all_hits.append(
                {
                    "query_species": target.species,
                    "query_short_name": target.short_name,
                    "query_accession": target.accession,
                    "hit_rank": rank,
                    "hit_accession": alignment.accession,
                    "hit_title": alignment.hit_def,
                    "identity_pct": round(pct_id, 2),
                    "align_length": int(hsp.align_length),
                    "identities": int(hsp.identities),
                    "gaps": gaps,
                    "query_coverage_pct": round(q_cov, 2),
                    "e_value": float(hsp.expect),
                    "bit_score": round(float(hsp.bits), 1),
                }
            )
    return pd.DataFrame(all_hits)


def parse_ebi_blast_json(
    results_payload: list[dict[str, Any]],
    records: list[tuple[SpeciesTarget, SeqRecord]],
    hitlist_size: int = 5,
) -> pd.DataFrame:
    """Parse EMBL-EBI NCBI BLAST+ JSON results into a unified top-hits DataFrame."""
    all_hits: list[dict[str, Any]] = []
    for (target, record), blast_json in zip(records, results_payload):
        q_len = int(blast_json.get("query_len") or len(record.seq))
        for rank, hit in enumerate(blast_json.get("hits", [])[:hitlist_size], start=1):
            hsps = hit.get("hit_hsps", [])
            if not hsps:
                continue
            hsp = hsps[0]
            align_len = int(hsp.get("hsp_align_len", 0))
            pct_id = float(hsp.get("hsp_identity", 0.0))
            mseq = str(hsp.get("hsp_mseq", ""))
            identities = mseq.count("|") if mseq else int(round(pct_id * align_len / 100.0))
            q_from = int(hsp.get("hsp_query_from", 1))
            q_to = int(hsp.get("hsp_query_to", q_len))
            q_cov = (abs(q_to - q_from) + 1) / q_len * 100.0 if q_len else 0.0
            all_hits.append(
                {
                    "query_species": target.species,
                    "query_short_name": target.short_name,
                    "query_accession": target.accession,
                    "hit_rank": rank,
                    "hit_accession": str(hit.get("hit_acc") or hit.get("hit_id", "")),
                    "hit_title": str(hit.get("hit_desc") or hit.get("hit_def", "")),
                    "identity_pct": round(pct_id, 2),
                    "align_length": align_len,
                    "identities": identities,
                    "gaps": int(hsp.get("hsp_gaps", 0)),
                    "query_coverage_pct": round(q_cov, 2),
                    "e_value": float(hsp.get("hsp_expect", 0.0)),
                    "bit_score": round(float(hsp.get("hsp_bit_score", 0.0)), 1),
                    "blast_engine": str(blast_json.get("version", "BLASTN")),
                    "blast_database": "em_rrna_pro",
                }
            )
    return pd.DataFrame(all_hits)


def _submit_ebi_blast_batch(
    records: list[tuple[SpeciesTarget, SeqRecord]],
    database: str = "em_rrna_pro",
    hitlist_size: int = 5,
    timeout_seconds: int = 180,
) -> list[dict[str, Any]]:
    """Submit all target sequences to EMBL-EBI NCBI BLAST+ REST API and poll concurrently."""
    job_ids: list[str] = []
    for target, rec in records:
        fasta_seq = f">{target.accession} {target.species}\n{str(rec.seq).upper()}\n"
        resp = requests.post(
            f"{EBI_BLAST_BASE}/run",
            data={
                "email": NCBI_EMAIL,
                "program": "blastn",
                "stype": "dna",
                "database": database,
                "sequence": fasta_seq,
                "alignments": str(hitlist_size),
                "scores": str(hitlist_size),
            },
            timeout=30,
        )
        resp.raise_for_status()
        jid = resp.text.strip()
        if not jid:
            raise RuntimeError(f"EBI NCBI BLAST+ returned empty job ID for {target.species}")
        job_ids.append(jid)
        time.sleep(0.3)

    deadline = time.time() + timeout_seconds
    finished: dict[str, bool] = {jid: False for jid in job_ids}
    while time.time() < deadline and not all(finished.values()):
        for jid in job_ids:
            if finished[jid]:
                continue
            st_resp = requests.get(f"{EBI_BLAST_BASE}/status/{jid}", timeout=30)
            st_resp.raise_for_status()
            status = st_resp.text.strip().upper()
            if status == "FINISHED":
                finished[jid] = True
            elif status in {"FAILURE", "ERROR", "NOT_FOUND"}:
                raise RuntimeError(f"EBI NCBI BLAST+ job {jid} failed with status: {status}")
        if not all(finished.values()):
            time.sleep(4)

    if not all(finished.values()):
        raise TimeoutError("Timed out waiting for EBI NCBI BLAST+ verification jobs.")

    results_payload: list[dict[str, Any]] = []
    for jid in job_ids:
        res_resp = requests.get(f"{EBI_BLAST_BASE}/result/{jid}/json", timeout=30)
        res_resp.raise_for_status()
        payload = res_resp.json()
        payload["ebi_job_id"] = jid
        results_payload.append(payload)
    return results_payload


def run_ncbi_remote_blastn(
    records: list[tuple[SpeciesTarget, SeqRecord]],
    database: str = "em_rrna_pro",
    hitlist_size: int = 5,
    force_run: bool = False,
) -> pd.DataFrame:
    """Verify sequences via BLASTn (cached EBI JSON / NCBI XML, or live BLASTn submission)."""
    ensure_project_dirs()
    ebi_json_path = BLAST_DIR / "ebi_ncbiblast_results.json"
    batch_xml_path = BLAST_DIR / "ncbi_blastn_batch.xml"

    if not force_run and ebi_json_path.exists():
        payload = json.loads(ebi_json_path.read_text(encoding="utf-8"))
        hits_df = parse_ebi_blast_json(payload, records=records, hitlist_size=hitlist_size)
    elif not force_run and batch_xml_path.exists():
        hits_df = parse_blast_xml(batch_xml_path, records=records, hitlist_size=hitlist_size)
    else:
        if database == "em_rrna_pro":
            payload = _submit_ebi_blast_batch(records=records, database=database, hitlist_size=hitlist_size)
            ebi_json_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
            hits_df = parse_ebi_blast_json(payload, records=records, hitlist_size=hitlist_size)
        else:
            multi_fasta = "\n".join(
                f">{target.taxon_id}|{target.accession} {target.species}\n{str(rec.seq).upper()}"
                for target, rec in records
            )
            xml_text = _submit_ncbi_blast_batch(
                multi_fasta=multi_fasta,
                database=database,
                hitlist_size=hitlist_size,
            )
            batch_xml_path.write_text(xml_text, encoding="utf-8")
            hits_df = parse_blast_xml(batch_xml_path, records=records, hitlist_size=hitlist_size)

    hits_df.to_csv(BLAST_DIR / "ncbi_blastn_top_hits.csv", index=False)
    hits_df.to_csv(TABLES_DIR / "ncbi_blastn_top_hits.csv", index=False)
    return hits_df
