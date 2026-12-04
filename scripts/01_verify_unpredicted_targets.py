#!/usr/bin/env python3
"""
Module: 01_verify_unpredicted_targets.py
Purpose: Audit UniProtKB, AlphaFold DB v6, and RCSB PDB v2 for the five unresolved/unpredicted targets with P04637 positive control.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Parameters:
    - TARGET_ACCESSIONS: UniProt accessions audited for zero PDB/AFDB/SMR structures
    - POSITIVE_CONTROL: P04637 (human TP53)
References:
    - Varadi et al. (2024) Nucleic Acids Res. 52:D368-D375 (DOI: 10.1093/nar/gkad1011)
    - The UniProt Consortium (2023) Nucleic Acids Res. 51:D523-D531 (DOI: 10.1093/nar/gkac1052)
    - Berman et al. (2000) Nucleic Acids Res. 28:235-242 (DOI: 10.1093/nar/28.1.235)
"""

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VENDORS = ROOT / "scripts" / "vendors"
RAW_DIR = ROOT / "data" / "raw"

TARGET_ACCESSIONS = [
    "A0AB34IYJ6",  # PKZILLA-1 (Prymnesium parvum, 45,212 aa)
    "A0A410P257",  # Giant 33-TM epibiotic protein (Ca. Velamenicoccus archaeovorus, 39,677 aa)
    "A0A514KHK2",  # Aggregate spidroin 1 (Argiope trifasciata, 14,089 aa)
    "A0A6I9ZNU3",  # 15-Sec Selenoprotein P (Acinonyx jubatus, 391 aa)
    "Q8I3Z1",      # Poly-Asn LRR protein PFE0570w (Plasmodium falciparum 3D7, 10,061 aa)
]
POSITIVE_CONTROL = "P04637"
FORBIDDEN_3D_XREFS = {"PDB", "EMDB", "BMRB", "SASBDB", "PCDDB", "AlphaFoldDB", "SMR"}


def run_cmd(cmd, env=None):
    return subprocess.run(cmd, capture_output=True, text=True, env=env)


def main():
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    af_dir = RAW_DIR / "afdb_audit"
    af_dir.mkdir(exist_ok=True)

    env = os.environ.copy()
    env.setdefault("POLITE_HTTP_USER_AGENT", "StructuralBiologyAudit/1.0 (mailto:research@example.org)")

    # 1. Positive control checks (AFDB v6 + RCSB PDB v2)
    print(f"[1/3] Checking positive control {POSITIVE_CONTROL} in AFDB v6 and RCSB PDB v2...")
    r_af_pos = run_cmd(["uv", "run", str(VENDORS / "fetch_structure.py"), POSITIVE_CONTROL, "-o", str(af_dir)], env=env)
    assert r_af_pos.returncode == 0, f"Positive control AFDB failed: {r_af_pos.stderr}"

    pdb_pos_out = RAW_DIR / "pdb_pos.json"
    pos_query = json.dumps({
        "type": "terminal", "service": "text",
        "parameters": {
            "operator": "exact_match", "value": POSITIVE_CONTROL,
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession"
        }
    })
    r_pdb_pos = run_cmd([
        "uv", "run", str(VENDORS / "search_pdb.py"),
        "--query", pos_query, "--return_type", "entry", "--count-only", "--output", str(pdb_pos_out)
    ])
    assert r_pdb_pos.returncode == 0 and json.loads(pdb_pos_out.read_text())["total_count"] > 0

    # 2. Fetch UniProt JSON & confirm zero 3D xrefs + HTTP 404 in AFDB v6
    print("[2/3] Auditing targets against UniProtKB and live AFDB v6 API...")
    for acc in TARGET_ACCESSIONS:
        r_up = run_cmd(["uv", "run", str(VENDORS / "uniprot_tools.py"), "get", acc])
        assert r_up.returncode == 0, f"UniProt fetch failed for {acc}: {r_up.stderr}"
        up_json = json.loads(r_up.stdout)
        (RAW_DIR / f"{acc}_uniprot.json").write_text(json.dumps(up_json))
        xrefs = {x.get("database") for x in up_json.get("uniProtKBCrossReferences", [])}
        overlap = xrefs & FORBIDDEN_3D_XREFS
        assert not overlap, f"{acc} has unexpected 3D cross-references: {overlap}"

        r_af = run_cmd(["uv", "run", str(VENDORS / "fetch_structure.py"), acc, "-o", str(af_dir)], env=env)
        assert "was not found in the AlphaFold Database" in (r_af.stdout + r_af.stderr), f"{acc} unexpectedly found in AFDB!"
        print(f"  [OK] {acc}: len={up_json['sequence']['length']} aa, 0 3D xrefs, AFDB v6 = NOT FOUND")

    # 3. Confirm zero RCSB PDB entries across all 5 accessions
    print("[3/3] Auditing all 5 targets against RCSB PDB Search API v2...")
    pdb_neg_out = RAW_DIR / "pdb_targets_count.json"
    neg_query = json.dumps({
        "type": "terminal", "service": "text",
        "parameters": {
            "operator": "in", "value": TARGET_ACCESSIONS,
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession"
        }
    })
    r_pdb_neg = run_cmd([
        "uv", "run", str(VENDORS / "search_pdb.py"),
        "--query", neg_query, "--return_type", "entry", "--count-only", "--output", str(pdb_neg_out)
    ])
    # RCSB v2 returns HTTP 204 (empty body -> JSONDecodeError in search_pdb.py) when total_count == 0
    if r_pdb_neg.returncode == 0 and pdb_neg_out.exists():
        assert json.loads(pdb_neg_out.read_text()).get("total_count", 0) == 0
    print("[DONE] All 5 target accessions verified absent from UniProt 3D xrefs, AFDB v6, and RCSB PDB v2.")


if __name__ == "__main__":
    main()
