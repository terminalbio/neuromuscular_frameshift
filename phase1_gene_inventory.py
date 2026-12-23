#!/usr/bin/env python3
"""
Phase 1 - Comprehensive neuromuscular disease gene inventory
=============================================================
Retrieves curated panels from PanelApp England and PanelApp Australia,
deduplicates by HGNC ID (with symbol-alias tracking), and assigns groups:
  A = PanelApp confidence >= 3 (Green / definitive)
  B = PanelApp confidence 1-2 (Amber / Red / emerging)
  C = PanelApp confidence 0 / grey / unrated panel entry

Manual mechanism tags (LoF-established / LoF-compatible / LoF-not-mechanism)
are pre-filled for the 13 priority genes in PRIORITY_GENES and flagged
NEEDS-CURATION elsewhere.

Usage:
    python phase1_gene_inventory.py
    python phase1_gene_inventory.py --offline
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path

try:
    import requests
    from requests.adapters import HTTPAdapter, Retry
except ImportError:
    sys.exit("The 'requests' package is required: pip install requests")

PANELAPP_EN = "https://panelapp.genomicsengland.co.uk/api/v1"
PANELAPP_AU = "https://panelapp.agha.umccr.org/api/v1"

NM_PANEL_KEYWORDS = [
    "neuromuscular",
    "muscular dystroph",
    "myopath",
    "neuropath",
    "motor neuron",
    "motor neurone",
    "spinal muscular atrophy",
    "myasthen",
    "myotoni",
    "spastic parapleg",
    "hereditary spastic",
    "channelopath",
    "mitochondrial",
    "sensory autonomic",
    "sensory and autonomic",
    "distal arthrogryposis",
    "rhabdomyolysis",
    "charcot-marie-tooth",
    "limb-girdle",
    "limb girdle",
]

# Exclude pure cardiac arrhythmia / channelopathy panels while keeping cardiomyopathies.
EXCLUDE_PANEL_PATTERNS = [
    r"\bcardiac\b.*\b(arrhythmias?|channelopath(?:y|ies))\b",
]

HTTP_HEADERS = {"Accept": "application/json", "User-Agent": "nm-frameshift-phase1/2.0"}
PAGE_WAIT_SECONDS = 0.4
REQUEST_TIMEOUT = 60

PRIORITY_GENES = {
    "DMD": "LoF-established",
    "NTRK1": "LoF-established",
    "NEB": "LoF-established",
    "TTN": "LoF-compatible",
    "SELENON": "LoF-established",
    "CAPN3": "LoF-established",
    "DYSF": "LoF-established",
    "FKRP": "LoF-compatible",
    "COL6A1": "LoF-established",
    "COL6A2": "LoF-established",
    "COL6A3": "LoF-established",
    "LMNA": "LoF-compatible",
    "RYR1": "LoF-compatible",
}

INV_FIELDS = [
    "gene_symbol",
    "hgnc_id",
    "symbol_aliases",
    "group",
    "panelapp_confidence_max",
    "num_nm_panels",
    "panels",
    "panel_versions",
    "sources",
    "evidence_summary",
    "phenotypes_sample",
    "is_protocol_priority",
    "mechanism_tag_manual",
    "mechanism_tag_status",
    "disease_category_manual",
    "inheritance_manual",
]

OUT_DIR = Path(__file__).resolve().parent / "phase1_output"


def make_session() -> requests.Session:
    s = requests.Session()
    s.headers.update(HTTP_HEADERS)
    s.mount(
        "https://",
        HTTPAdapter(
            max_retries=Retry(
                total=3,
                backoff_factor=1.5,
                status_forcelist=[429, 500, 502, 503, 504],
                allowed_methods=["GET"],
            )
        ),
    )
    return s


def write_json_atomic(path: Path, data) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, path)


def write_csv_atomic(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def get_all_pages(session: requests.Session, url: str, params: dict | None = None) -> list[dict]:
    results: list[dict] = []
    page_url: str | None = url
    seen: set[str] = set()
    while page_url:
        if page_url in seen:
            print(f"    ! pagination cycle detected at {page_url}; stopping", file=sys.stderr)
            break
        seen.add(page_url)
        resp = session.get(page_url, params=params, timeout=REQUEST_TIMEOUT)
        resp.raise_for_status()
        data = resp.json()
        if not isinstance(data, dict):
            break
        results.extend(data.get("results") or [])
        page_url = data.get("next")
        params = None
        if page_url:
            time.sleep(PAGE_WAIT_SECONDS)
    return results


def panel_is_neuromuscular(panel_name: str) -> bool:
    lowered = panel_name.lower()
    if "cardiomyopath" not in lowered and any(re.search(p, lowered) for p in EXCLUDE_PANEL_PATTERNS):
        return False
    return any(kw in lowered for kw in NM_PANEL_KEYWORDS)


def fetch_panelapp(base_url: str, label: str) -> tuple[list[dict], list[dict]]:
    session = make_session()
    panels = get_all_pages(session, f"{base_url}/panels/")
    nm_panels = [p for p in panels if panel_is_neuromuscular(p.get("name", ""))]
    print(f"[{label}] {len(panels)} panels total; {len(nm_panels)} matched neuromuscular keywords")
    for p in nm_panels:
        print(f"    - {p.get('id')} (v{p.get('version', '?')}): {p.get('name', '')}")

    gene_records: list[dict] = []
    for panel in nm_panels:
        pid = panel["id"]
        try:
            genes = get_all_pages(session, f"{base_url}/panels/{pid}/genes/")
        except requests.RequestException as exc:
            print(f"    ! panel {pid} genes failed ({exc.__class__.__name__}: {exc}); skipping", file=sys.stderr)
            continue
        for g in genes:
            gene = g.get("gene_data") or {}
            ph = g.get("phenotypes") or []
            ev = g.get("evidence") or []
            gene_records.append({
                "source": label,
                "panel_id": str(pid),
                "panel_name": (panel.get("name") or "").strip(),
                "panel_version": str(panel.get("version") or ""),
                "hgnc_id": (gene.get("hgnc_id") or "").strip().upper(),
                "gene_symbol": (gene.get("gene_symbol") or "").strip(),
                "confidence": g.get("confidence_level", ""),
                "phenotypes": ph if isinstance(ph, list) else [str(ph)],
                "evidence": ev if isinstance(ev, list) else [str(ev)],
            })
        print(f"    - panel {pid}: {len(genes)} genes retrieved")
        time.sleep(PAGE_WAIT_SECONDS)
    return nm_panels, gene_records


def _phenotypes_list(raw) -> list[str]:
    if isinstance(raw, list):
        return [str(x).strip() for x in raw if str(x).strip()]
    if isinstance(raw, str):
        return [x.strip() for x in raw.split("; ") if x.strip()]
    return []


def _format_phenotypes(items: set[str], max_chars: int = 500) -> str:
    ordered = sorted(items)
    out: list[str] = []
    total = 0
    for p in ordered:
        add = len(p) + (2 if out else 0)
        if out and total + add > max_chars:
            break
        out.append(p)
        total += add
    return "; ".join(out)


def _parse_conf(val) -> int:
    try:
        return int(val)
    except (TypeError, ValueError):
        return 0


def assemble_inventory(en_genes: list[dict], au_genes: list[dict]) -> list[dict]:
    # Process records with HGNC IDs first so HGNC-less rows attach to an existing entry.
    all_recs = sorted(
        en_genes + au_genes,
        key=lambda r: (0 if (r.get("hgnc_id") or "").strip() else 1, r.get("source") != "England"),
    )
    by_key: dict[str, dict] = {}
    sym_to_key: dict[str, str] = {}

    for rec in all_recs:
        symbol = (rec.get("gene_symbol") or "").strip()
        hgnc_id = (rec.get("hgnc_id") or "").strip().upper()
        if not symbol and not hgnc_id:
            continue
        if hgnc_id:
            key = f"HGNC:{hgnc_id.removeprefix('HGNC:')}"
            hgnc_norm = key
        elif symbol.upper() in sym_to_key:
            key = sym_to_key[symbol.upper()]
            hgnc_norm = by_key[key]["hgnc_id"]
        else:
            key = f"SYM:{symbol.upper()}"
            hgnc_norm = ""

        entry = by_key.setdefault(
            key,
            {
                "hgnc_id": hgnc_norm,
                "symbols": Counter(),
                "en_symbols": set(),
                "sources": set(),
                "panels": {},          # (source, panel_id) -> (panel_name, panel_version)
                "max_confidence": 0,
                "phenotypes": set(),
                "evidence": set(),
            },
        )
        if symbol:
            entry["symbols"][symbol] += 1
            if rec.get("source") == "England":
                entry["en_symbols"].add(symbol)
            sym_to_key.setdefault(symbol.upper(), key)
        entry["sources"].add(rec.get("source", ""))
        panel_uid = (rec.get("source", ""), str(rec.get("panel_id", "")))
        entry["panels"][panel_uid] = (
            rec.get("panel_name", ""),
            str(rec.get("panel_version", "")),
        )
        entry["max_confidence"] = max(entry["max_confidence"], _parse_conf(rec.get("confidence")))
        for ph in _phenotypes_list(rec.get("phenotypes")):
            entry["phenotypes"].add(ph)
        for ev in _phenotypes_list(rec.get("evidence")):
            entry["evidence"].add(ev)

    rows: list[dict] = []
    for e in by_key.values():
        syms = list(e["symbols"])
        priority_hits = [s for s in syms if s in PRIORITY_GENES]
        if priority_hits:
            preferred = sorted(priority_hits)[0]
        elif e["en_symbols"]:
            preferred = sorted(e["en_symbols"], key=lambda s: (-e["symbols"][s], s))[0]
        else:
            preferred = sorted(syms, key=lambda s: (-e["symbols"][s], s))[0]
        aliases = sorted(s for s in syms if s != preferred)

        mc = e["max_confidence"]
        group = "A" if mc >= 3 else ("B" if mc > 0 else "C")

        panel_labels = [
            f"[{src} #{pid}] {name}"
            for (src, pid), (name, _) in sorted(e["panels"].items())
        ]
        version_labels = [
            f"{src}#{pid}:v{ver or '?'}"
            for (src, pid), (_, ver) in sorted(e["panels"].items())
        ]

        rows.append({
            "gene_symbol": preferred,
            "hgnc_id": e["hgnc_id"],
            "symbol_aliases": "; ".join(aliases),
            "group": group,
            "panelapp_confidence_max": mc,
            "num_nm_panels": len(e["panels"]),
            "panels": "; ".join(panel_labels),
            "panel_versions": "; ".join(version_labels),
            "sources": "; ".join(sorted(s for s in e["sources"] if s)),
            "evidence_summary": "; ".join(sorted(e["evidence"])),
            "phenotypes_sample": _format_phenotypes(e["phenotypes"]),
            "is_protocol_priority": "Y" if preferred in PRIORITY_GENES else "",
            "mechanism_tag_manual": PRIORITY_GENES.get(preferred, ""),
            "mechanism_tag_status": (
                "prefilled-priority" if preferred in PRIORITY_GENES else "NEEDS-CURATION"
            ),
            "disease_category_manual": "",
            "inheritance_manual": "",
        })

    rows.sort(key=lambda r: (r["group"], r["is_protocol_priority"] != "Y", r["gene_symbol"]))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Phase 1 neuromuscular gene inventory")
    ap.add_argument("--offline", action="store_true", help="parse cached JSON only (no network)")
    args = ap.parse_args()

    OUT_DIR.mkdir(exist_ok=True)
    panels_cache = OUT_DIR / "panelapp_panels.json"
    genes_cache = OUT_DIR / "panelapp_genes_raw.json"

    if args.offline:
        if not (panels_cache.exists() and genes_cache.exists()):
            sys.exit(f"--offline requested but cache files not found in {OUT_DIR}")
        en_panels, au_panels = json.loads(panels_cache.read_text(encoding="utf-8"))
        en_genes, au_genes = json.loads(genes_cache.read_text(encoding="utf-8"))
        print("Loaded cached PanelApp data (--offline).")
    else:
        if panels_cache.exists() and genes_cache.exists():
            en_panels, au_panels = json.loads(panels_cache.read_text(encoding="utf-8"))
            en_genes, au_genes = json.loads(genes_cache.read_text(encoding="utf-8"))
        else:
            en_panels, au_panels = [], []
            en_genes, au_genes = [], []

        for base_url, label in [(PANELAPP_EN, "England"), (PANELAPP_AU, "Australia")]:
            print(f"Retrieving PanelApp {label} panels...")
            try:
                panels, genes = fetch_panelapp(base_url, label)
            except requests.RequestException as exc:
                print(
                    f"  ! PanelApp {label} unreachable ({exc.__class__.__name__}: {exc}); "
                    "keeping any previously cached data for this source.",
                    file=sys.stderr,
                )
                continue
            if genes:
                if label == "England":
                    en_panels, en_genes = panels, genes
                else:
                    au_panels, au_genes = panels, genes
                write_json_atomic(panels_cache, [en_panels, au_panels])
                write_json_atomic(genes_cache, [en_genes, au_genes])

        if not en_genes and not au_genes:
            sys.exit("No PanelApp data retrieved from either source; nothing to process.")

    rows = assemble_inventory(en_genes, au_genes)
    write_csv_atomic(OUT_DIR / "gene_inventory.csv", rows, INV_FIELDS)
    todo = [r for r in rows if r["mechanism_tag_status"] == "NEEDS-CURATION"]
    write_csv_atomic(OUT_DIR / "curation_todo.csv", todo, INV_FIELDS)

    counts = {g: sum(1 for r in rows if r["group"] == g) for g in "ABC"}
    present_syms = {r["gene_symbol"] for r in rows}
    missing_priority = sorted(set(PRIORITY_GENES) - present_syms)
    dup_syms = [s for s, n in Counter(r["gene_symbol"] for r in rows).items() if n > 1]

    print(f"\nDone. {len(rows)} unique genes: Group A={counts['A']}, B={counts['B']}, C={counts['C']}")
    print(f"  master inventory : {OUT_DIR / 'gene_inventory.csv'}")
    print(f"  curation to-do   : {OUT_DIR / 'curation_todo.csv'} ({len(todo)} genes)")
    if missing_priority:
        print(f"  ! Priority genes absent from inventory: {', '.join(missing_priority)}", file=sys.stderr)
    if dup_syms:
        print(f"  ! Duplicate gene symbols (different HGNC IDs): {', '.join(dup_syms)}", file=sys.stderr)


if __name__ == "__main__":
    main()