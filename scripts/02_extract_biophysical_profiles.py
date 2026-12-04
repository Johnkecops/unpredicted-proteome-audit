#!/usr/bin/env python3
"""
Module: 02_extract_biophysical_profiles.py
Purpose: Fetch InterPro/Pfam coordinates and compute sequence-derived biophysical profiles for all five unpredicted proteins.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Parameters:
    - KD_WINDOW: 19-residue sliding window for Kyte-Doolittle hydropathy (threshold >= 1.6)
    - MOTIF_AGSP1: Regular expression anchoring AgSp1 tandem repeats (GAFTTPGS[IVL]P)
    - MOTIF_POLYN: Regular expression extracting P. falciparum homopolymeric poly-Asn tracts (N{6,})
References:
    - Kyte & Doolittle (1982) J. Mol. Biol. 157:105-132 (DOI: 10.1016/0022-2836(82)90515-0)
    - Paysan-Lafosse et al. (2023) Nucleic Acids Res. 51:D418-D427 (DOI: 10.1093/nar/gkac993)
"""

import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VENDORS = ROOT / "scripts" / "vendors"
RAW_DIR = ROOT / "data" / "raw"
PROC_DIR = ROOT / "data" / "processed"

KD = {
    'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5, 'M': 1.9, 'A': 1.8,
    'G': -0.4, 'T': -0.7, 'S': -0.8, 'W': -0.9, 'Y': -1.3, 'P': -1.6,
    'H': -3.2, 'E': -3.5, 'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5,
}


def fetch_interpro(acc: str, source_db: str, out_path: Path):
    cmd = [
        "uv", "run", str(VENDORS / "interpro_client.py"),
        "fetch", "entry", "--source_db", source_db,
        "--linked_endpoint", "protein", "--linked_source_db", "uniprot",
        "--linked_accession", acc, "--limit", "100", "--output", str(out_path)
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, f"InterPro fetch failed ({acc}/{source_db}): {res.stderr}"


def sliding_max_kd(seq: str, bins: int = 400, window: int = 19):
    step = len(seq) / bins
    out = []
    for i in range(bins):
        sub = seq[int(i * step):min(len(seq), int((i + 1) * step))]
        if len(sub) >= window:
            s = sum(KD.get(c, 0.0) for c in sub[:window])
            best = s / window
            for j in range(window, len(sub)):
                s += KD.get(sub[j], 0.0) - KD.get(sub[j - window], 0.0)
                v = s / window
                if v > best:
                    best = v
        else:
            best = sum(KD.get(c, 0.0) for c in sub) / max(1, len(sub))
        out.append(round(best, 2))
    return out


def binned_density(seq: str, target_chars: set, bins: int):
    step = len(seq) / bins
    out = []
    for i in range(bins):
        sub = seq[int(i * step):int((i + 1) * step)]
        L = max(1, len(sub))
        out.append(round(100.0 * sum(1 for c in sub if c in target_chars) / L, 1))
    return out


def build_pkzilla1():
    u = json.loads((RAW_DIR / "A0AB34IYJ6_uniprot.json").read_text())
    seq = u["sequence"]["value"]
    ipr_path = RAW_DIR / "pkzilla1_interpro.jsonl"
    fetch_interpro("A0AB34IYJ6", "interpro", ipr_path)
    ipr = {e["metadata"]["accession"]: e for e in map(json.loads, ipr_path.read_text().splitlines()) if e}

    def frags(acc):
        return sorted(
            (fr["start"], fr["end"])
            for ep in (ipr[acc]["proteins"][0].get("entry_protein_locations") or [])
            for fr in ep.get("fragments", [])
        )

    spec = [
        ("IPR000873", "CAL", "AMP-dependent acyl-CoA synthetase/ligase", False),
        ("IPR025110", "CAL_C", "AMP-binding enzyme C-terminal", False),
        ("IPR020841", "KS", "Ketosynthase KS", True),
        ("IPR049900", "DH", "PKS Dehydratase DH", True),
        ("IPR020843", "ER", "Enoylreductase ER", True),
        ("IPR057326", "KR", "Ketoreductase KR", True),
        ("IPR055123", "SpnB", "SpnB-like Rossmann domain ", True),
        ("IPR036188", "FMO", "FAD/NAD(P)-binding oxidoreductase ", True),
        ("IPR013217", "cMT", "SAM-dependent C-methyltransferase", False),
        ("IPR009081", "ACP", "Acyl carrier protein ACP", True),
    ]
    domains = []
    for acc, code, label, numbered in spec:
        for i, (s, e) in enumerate(frags(acc), 1):
            name = f"{label}{i}" if numbered else label
            if code == "DH":
                name = f"PKS Dehydratase DH{i} (double-hotdog)"
            domains.append({"s": s, "e": e, "t": code, "ipr": acc, "n": name})
    domains.sort(key=lambda x: x["s"])

    sites = []
    for f in u.get("features", []):
        if f["type"] == "Active site":
            p = f["location"]["start"]["value"]
            sites.append({"p": p, "aa": seq[p - 1], "k": "AS", "d": f.get("description") or "Ketosynthase catalytic nucleophile"})
        elif f["type"] == "Modified residue":
            p = f["location"]["start"]["value"]
            sites.append({"p": p, "aa": seq[p - 1], "k": "PP", "d": "O-(pantetheine 4'-phosphoryl)serine"})
    sites.sort(key=lambda x: x["p"])
    (PROC_DIR / "pkzilla1_clean.json").write_text(json.dumps({"domains": domains, "sites": sites}))


def build_velamenicoccus():
    u = json.loads((RAW_DIR / "A0A410P257_uniprot.json").read_text())
    seq = u["sequence"]["value"]
    pfam_path = RAW_DIR / "a0a410p257_pfam.jsonl"
    fetch_interpro("A0A410P257", "pfam", pfam_path)

    pfam_domains = []
    for line in pfam_path.read_text().splitlines():
        e = json.loads(line)
        meta = e["metadata"]
        for ep in (e["proteins"][0].get("entry_protein_locations") or []):
            for fr in ep.get("fragments", []):
                pfam_domains.append({
                    "s": fr["start"], "e": fr["end"],
                    "acc": meta["accession"], "ipr": meta.get("integrated") or meta["accession"],
                    "n": meta["name"],
                })

    def cat(name):
        nl = name.lower()
        if any(k in nl for k in ["glyco", "amylase", "starch", "transglycosylase", "lysozyme", "muramidase", "tse3", "peptidase"]):
            return "CARB_LYT"
        if any(k in nl for k in ["seca", "helicase", "aaa", "dnaj", "tpr", "atp-grasp", "yhec"]):
            return "TRANSLOC"
        if any(k in nl for k in ["kinase", "ggdef", "response", "hd", "phosphatase", "had", "signal", "aph", "guanylate", "acetyl", "methyl"]):
            return "SIGNAL"
        return "OTHER"

    tms, coils, disorders, sites, uniprot_doms = [], [], [], [], []
    for f in u.get("features", []):
        t, s, e, desc = f["type"], f["location"]["start"]["value"], f["location"]["end"]["value"], f.get("description", "")
        if t == "Transmembrane":
            tms.append({"s": s, "e": e, "i": len(tms) + 1})
        elif t == "Coiled coil":
            coils.append({"s": s, "e": e})
        elif t == "Region" and desc == "Disordered":
            disorders.append({"s": s, "e": e})
        elif t == "Binding site":
            sites.append({"p": s, "e": e, "aa": seq[s - 1], "k": "BS", "d": "Nucleotide/ligand binding site (UniProt)"})
        elif t == "Modified residue":
            sites.append({"p": s, "e": e, "aa": seq[s - 1], "k": "PTM", "d": desc})
        elif t in ("Domain", "Repeat"):
            uniprot_doms.append({"s": s, "e": e, "n": desc})

    curated = [{**d, "c": cat(d["n"])} for d in pfam_domains]
    for ud in uniprot_doms:
        if not any(not (ud["e"] < c["s"] or ud["s"] > c["e"]) for c in curated):
            curated.append({"s": ud["s"], "e": ud["e"], "acc": "UniProt", "ipr": "UniProt", "n": ud["n"], "c": cat(ud["n"])})
    curated.sort(key=lambda x: x["s"])

    out = {
        "len": len(seq), "mw": u["sequence"]["molWeight"], "signal": [1, 20],
        "tms": tms, "domains": curated, "coils": coils, "disorders": disorders,
        "sites": sites, "kd": sliding_max_kd(seq, bins=400, window=19),
    }
    (PROC_DIR / "a0a410p257_clean.json").write_text(json.dumps(out))


def build_agsp1():
    u = json.loads((RAW_DIR / "A0A514KHK2_uniprot.json").read_text())
    seq = u["sequence"]["value"]
    anchors = [m.start() + 1 for m in re.finditer(r"GAFTTPGS[IVL]P", seq)]
    repeats = []
    for i, pos in enumerate(anchors):
        end = anchors[i + 1] - 1 if i + 1 < len(anchors) and (anchors[i + 1] - pos) <= 180 else min(len(seq), pos + 128)
        sub = seq[pos - 1:end]
        repeats.append({"i": i + 1, "s": pos, "e": end, "ts": sub.count("T") + sub.count("S"), "pg": sub.count("P") + sub.count("G")})

    domains, disorders, biases = [], [], []
    for f in u.get("features", []):
        t, s, e, desc = f["type"], f["location"]["start"]["value"], f["location"]["end"]["value"], f.get("description", "")
        if t == "Domain":
            domains.append({"s": s, "e": e, "n": desc})
        elif t == "Region" and desc == "Disordered":
            disorders.append({"s": s, "e": e})
        elif t == "Compositional bias":
            biases.append({"s": s, "e": e, "d": desc})

    out = {
        "len": len(seq), "mw": u["sequence"]["molWeight"], "signal": [1, 21],
        "domains": domains, "repeats": repeats, "disorders": disorders, "biases": biases,
        "ts_bins": binned_density(seq, {"T", "S"}, 280),
        "pg_bins": binned_density(seq, {"P", "G"}, 280),
    }
    (PROC_DIR / "a0a514khk2_clean.json").write_text(json.dumps(out))


def build_pfe0570w():
    u = json.loads((RAW_DIR / "Q8I3Z1_uniprot.json").read_text())
    seq = u["sequence"]["value"]
    polyN = [{"i": idx + 1, "s": m.start() + 1, "e": m.end(), "l": m.end() - m.start()} for idx, m in enumerate(re.finditer(r"N{6,}", seq))]
    domains = [
        {"s": 1328, "e": 1458, "ipr": "IPR002083", "n": "MATH/TRAF domain", "lbl": "MATH", "c": "#3b82f6"},
        {"s": 3398, "e": 3418, "ipr": "UniProt TM", "n": "Transmembrane helix", "lbl": "TM", "c": "#f59e0b"},
        {"s": 6944, "e": 7174, "ipr": "IPR020103", "n": "Pseudouridine synthase-like fold (N-half)", "lbl": "PUS-N", "c": "#10b981"},
        {"s": 7379, "e": 7465, "ipr": "IPR020103", "n": "Pseudouridine synthase-like fold (C-half)", "lbl": "PUS-C", "c": "#10b981"},
        {"s": 8001, "e": 8369, "ipr": "IPR016024", "n": "Armadillo-type helical repeat superfamily", "lbl": "ARM/LRR", "c": "#8b5cf6"},
    ]
    coils, disorders = [], []
    for f in u.get("features", []):
        t, s, e = f["type"], f["location"]["start"]["value"], f["location"]["end"]["value"]
        if t == "Coiled coil":
            coils.append({"s": s, "e": e, "i": len(coils) + 1})
        elif t == "Region" and f.get("description") == "Disordered":
            disorders.append({"s": s, "e": e, "i": len(disorders) + 1})

    out = {
        "len": len(seq), "mw": u["sequence"]["molWeight"], "domains": domains,
        "polyN": polyN, "coils": coils, "disorders": disorders,
        "n_bins": binned_density(seq, {"N"}, 200),
        "chg_bins": binned_density(seq, {"K", "D", "E"}, 200),
    }
    (PROC_DIR / "q8i3z1_clean.json").write_text(json.dumps(out))


def main():
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    build_pkzilla1()
    build_velamenicoccus()
    build_agsp1()
    build_pfe0570w()
    print("[DONE] Extracted clean biophysical profile JSON files into data/processed/.")


if __name__ == "__main__":
    main()
