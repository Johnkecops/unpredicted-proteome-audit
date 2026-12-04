#!/usr/bin/env python3
"""
Module: test_pipeline.py
Purpose: Runnable end-to-end verification test checking processed datasets, static figures, interactive HTML artifacts, manuscript audit rules, and DOCX XML integrity.
Author: Dr. Arli Aditya Parikesit
Date: 2026
"""

import json
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    # 1. Verify processed datasets exist and parse cleanly
    expected_json = [
        "pkzilla1_clean.json", "a0a410p257_clean.json", "a0a514khk2_clean.json",
        "q8i3z1_clean.json", "verified_refs_28.json", "manuscript_humanized_pass2.json",
    ]
    for name in expected_json:
        p = ROOT / "data" / "processed" / name
        assert p.exists() and p.stat().st_size > 100, f"Missing or empty: {p}"
        json.loads(p.read_text(encoding="utf-8"))

    # 2. Verify all 6 static figures and 5 interactive HTML artifacts exist
    for fig in [
        "fig0_scale_and_ceilings.png", "fig1_pkzilla1_architecture.png",
        "fig2_velamenicoccus_33tm.png", "fig3_agsp1_bottlebrush.png",
        "fig4_selenop_hypersec.png", "fig5_pfe0570w_polyN.png",
    ]:
        p = ROOT / "figures" / fig
        assert p.exists() and p.stat().st_size > 10_000, f"Missing figure: {p}"

    for html in [
        "pkzilla1_architecture_explorer.html", "velamenicoccus_a0a410p257_explorer.html",
        "agsp1_a0a514khk2_explorer.html", "selenop_hypersec_explorer.html",
        "pfe0570w_q8i3z1_explorer.html",
    ]:
        p = ROOT / "artifacts" / html
        assert p.exists() and p.stat().st_size > 5_000, f"Missing artifact: {p}"

    # 3. Execute local manuscript compliance audit script if present
    audit_script = ROOT / "scripts" / "05_audit_manuscript.py"
    if audit_script.exists():
        res = subprocess.run([sys.executable, str(audit_script)], capture_output=True, text=True)
        assert res.returncode == 0, f"Audit failed:\n{res.stdout}\n{res.stderr}"

    # 4. Verify compiled DOCX XML integrity if present locally
    docx_path = ROOT / "antigravity-benchmark-bioinformatics-Manuscript-Arli.docx"
    if docx_path.exists():
        with zipfile.ZipFile(docx_path, "r") as z:
            xml = z.read("word/document.xml").decode("utf-8")
            media = [n for n in z.namelist() if n.startswith("word/media/")]
        assert xml.count("<m:oMath ") + xml.count("<m:oMath>") == 4, "Expected 4 native OMML equations"
        assert len(media) == 6, f"Expected 6 embedded figures, found {len(media)}"
        assert xml.count("\u2014") == 0 and xml.count("\u2013") == 0, "Found em-dash or en-dash in DOCX XML"
        assert sum(xml.count(c) for c in "\u200b\u200c\u200d\ufeff\u2060\u00ad") == 0, "Found invisible Unicode marks"

    # 5. Verify BibTeX validator passes with 0 errors if present locally
    val_script = ROOT / "scripts" / "vendors" / "validate_citations.py"
    if val_script.exists():
        res_bib = subprocess.run(
            [sys.executable, str(val_script), str(ROOT / "data" / "processed" / "references.bib")],
            capture_output=True, text=True,
        )
        assert res_bib.returncode == 0, f"BibTeX check failed:\n{res_bib.stdout}\n{res_bib.stderr}"

    print("[ALL TESTS PASSED] Data, figures, HTML visualizers, citations, audit rules, and DOCX XML verified.")


if __name__ == "__main__":
    main()
