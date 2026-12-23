#!/usr/bin/env python3
"""
Phase 2 - Transcript reference database
=======================================
Retrieves GRCh38 protein-coding transcripts on primary chromosomes (1-22, X, Y)
from Ensembl REST for genes in phase1_output/gene_inventory.csv, with:
  - Ensembl HTTP 400 "No valid lookup" handling for retired HGNC symbols
  - /xrefs/symbol fallback (safely skipping stale candidate ENSG IDs)
  - HGNC REST API fallback via hgnc_id (and current-symbol re-lookup if needed)
  - Persistent symbol_map (PanelApp symbol -> Ensembl display_name) in progress JSON
  - Incomplete-CDS flags (cds_start_NF / cds_end_NF)
  - Safe cumulative CSV updates, bisected /sequence/id batches, atomic checkpoints

Transcript clinical_priority:
  1 = MANE Select
  2 = MANE Plus Clinical
  3 = APPRIS principal
  5 = other Ensembl protein-coding (4 reserved for external RefSeq NM_ curation)

Usage:
    python phase2_transcript_db.py                     # Group A genes (cumulative)
    python phase2_transcript_db.py --resume            # skip genes already in cache + CSV
    python phase2_transcript_db.py --group B --resume  # add Group B safely
    python phase2_transcript_db.py --genes DMD,NEB,TTN # update subset only
    python phase2_transcript_db.py --fresh             # start a clean CSV (reuses cache)
    python phase2_transcript_db.py --retry-missing     # retry prior unmapped/skipped symbols
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote

try:
    import requests
    from requests.adapters import HTTPAdapter, Retry
except ImportError:
    sys.exit("The 'requests' package is required: pip install requests")

ENSEMBL_REST = "https://rest.ensembl.org"
HGNC_REST = "https://rest.genenames.org/fetch/hgnc_id"
ENSEMBL_HEADERS = {
    "Accept": "application/json",
    "User-Agent": "nm-frameshift-phase2/2.1",
}

ENSEMBL_PAUSE = 0.14
HGNC_PAUSE = 0.15
REQUEST_TIMEOUT = 120
HGNC_TIMEOUT = 30
SEQ_BATCH_SIZE = 50
BISECT_HTTP_CODES = {400, 404, 422}
PRIMARY_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}

PROJECT = Path(__file__).resolve().parent
INVENTORY_CSV = PROJECT / "phase1_output" / "gene_inventory.csv"
OUT_DIR = PROJECT / "phase2_output"
CACHE_DIR = OUT_DIR / "cache"
PROGRESS_FILE = OUT_DIR / "phase2_progress.json"
CSV_PATH = OUT_DIR / "transcript_reference.csv"

FIELDS = [
    "gene_symbol", "ncbi_gene_id", "ensembl_gene_id", "hgnc_id", "group",
    "transcript_id", "protein_accession", "is_canonical",
    "biotype", "cds_length", "protein_length", "exon_count",
    "mane_status", "refseq_match", "appris_tag", "clinical_priority",
    "cds_start_nf", "cds_end_nf", "cds_incomplete", "cds_length_note",
    "tags", "genome_assembly", "retrieved_from",
]


def raise_csv_field_limit() -> None:
    lim = sys.maxsize
    while True:
        try:
            csv.field_size_limit(lim)
            return
        except OverflowError:
            lim //= 10


def format_http_error(exc: requests.RequestException) -> str:
    resp = getattr(exc, "response", None)
    if resp is not None:
        snippet = (resp.text or "").replace("\n", " ")[:300]
        return f"HTTP {resp.status_code} | {resp.url} | {snippet!r}"
    return f"{exc.__class__.__name__}: {exc}"


def http_status(exc: requests.RequestException) -> int | None:
    resp = getattr(exc, "response", None)
    return resp.status_code if resp is not None else None


def _is_ensembl_missing_error(exc: requests.HTTPError) -> bool:
    resp = getattr(exc, "response", None)
    if resp is None:
        return False
    if resp.status_code == 404:
        return True
    if resp.status_code == 400:
        body = (resp.text or "").lower()
        return "no valid lookup" in body or "not found" in body
    return False


def write_json_atomic(path: Path, data) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, path)


def load_existing_csv(path: Path) -> dict[str, list[dict]]:
    rows_by_gene: dict[str, list[dict]] = defaultdict(list)
    if not path.exists():
        return rows_by_gene
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            sym = (row.get("gene_symbol") or "").strip()
            if sym:
                rows_by_gene[sym].append(row)
    return rows_by_gene


def write_csv_atomic(path: Path, rows_by_gene: dict[str, list[dict]]) -> int:
    tmp = path.with_suffix(path.suffix + ".tmp")
    count = 0
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        for sym in sorted(rows_by_gene):
            for r in rows_by_gene[sym]:
                w.writerow(r)
                count += 1
    os.replace(tmp, path)
    return count


def make_session(retries_total: int = 4) -> requests.Session:
    s = requests.Session()
    s.headers.update(ENSEMBL_HEADERS)
    s.mount(
        "https://",
        HTTPAdapter(
            max_retries=Retry(
                total=retries_total,
                backoff_factor=2,
                status_forcelist=[429, 500, 502, 503, 504],
                allowed_methods=["GET", "POST"],
            )
        ),
    )
    return s


def ensembl_get(session: requests.Session, path: str, params: dict | None = None):
    resp = session.get(f"{ENSEMBL_REST}{path}", params=params or {}, timeout=REQUEST_TIMEOUT)
    time.sleep(ENSEMBL_PAUSE)
    if resp.status_code == 404:
        return None
    resp.raise_for_status()
    return resp.json()


def _ensembl_symbol_lookup(session: requests.Session, symbol: str) -> str | None:
    enc = quote(symbol, safe="")
    try:
        lookup = ensembl_get(session, f"/lookup/symbol/homo_sapiens/{enc}", {"expand": 0})
    except requests.HTTPError as exc:
        if _is_ensembl_missing_error(exc):
            return None
        raise
    if isinstance(lookup, dict) and str(lookup.get("id", "")).startswith("ENSG"):
        return str(lookup["id"])
    return None


def _hgnc_lookup(session: requests.Session, hgnc_id: str) -> tuple[str | None, str]:
    """Return (ensembl_gene_id_or_None, current_symbol_or_empty) from HGNC REST."""
    raw_id = hgnc_id.strip().upper().removeprefix("HGNC:")
    if not raw_id.isdigit():
        return None, ""
    hid = f"HGNC:{raw_id}"
    resp = session.get(
        f"{HGNC_REST}/{quote(hid, safe=':')}",
        headers={"Accept": "application/json"},
        timeout=HGNC_TIMEOUT,
    )
    time.sleep(HGNC_PAUSE)
    if resp.status_code == 404:
        return None, ""
    resp.raise_for_status()
    docs = ((resp.json().get("response") or {}).get("docs")) or []
    if not docs:
        return None, ""
    doc = docs[0]
    ens = str(doc.get("ensembl_gene_id") or "").strip()
    cur_sym = str(doc.get("symbol") or "").strip()
    return (ens if ens.startswith("ENSG") else None), cur_sym


def lookup_gene_data(
    session: requests.Session, symbol: str, hgnc_id: str = ""
) -> tuple[dict | None, str, str]:
    """Return (ensembl_gene_json_or_None, error_reason, resolution_method)."""
    method = "symbol"
    ambig_err = ""

    # 1. Direct Ensembl symbol lookup (handles HTTP 400 "No valid lookup" gracefully).
    gene_id = _ensembl_symbol_lookup(session, symbol)

    # 2. Ensembl /xrefs/symbol fallback (previous symbols / aliases).
    if not gene_id:
        enc = quote(symbol, safe="")
        try:
            xrefs = ensembl_get(session, f"/xrefs/symbol/homo_sapiens/{enc}")
        except requests.HTTPError as exc:
            if _is_ensembl_missing_error(exc):
                xrefs = []
            else:
                raise
        candidates = list(
            dict.fromkeys(
                str(x["id"])
                for x in (xrefs if isinstance(xrefs, list) else [])
                if isinstance(x, dict)
                and x.get("type") == "gene"
                and str(x.get("id", "")).startswith("ENSG")
            )
        )
        if len(candidates) == 1:
            gene_id = candidates[0]
            method = "xref"
        elif len(candidates) > 1:
            prim: list[dict] = []
            for cid in candidates:
                try:
                    info = ensembl_get(session, f"/lookup/id/{cid}", {"expand": 0})
                except requests.HTTPError as exc:
                    if _is_ensembl_missing_error(exc):
                        continue
                    raise
                if isinstance(info, dict) and str(info.get("seq_region_name", "")) in PRIMARY_CHROMS:
                    prim.append(info)
            exact = [i for i in prim if (i.get("display_name") or "").upper() == symbol.upper()]
            if len(exact) == 1:
                gene_id = str(exact[0]["id"])
                method = "xref"
            elif len(prim) == 1:
                gene_id = str(prim[0]["id"])
                method = "xref"
            else:
                ambig_err = f"ambiguous_symbol_xref:{len(candidates)}"

    # 3. Authoritative HGNC ID fallback (overrides unresolved or ambiguous xref).
    hgnc_exc: Exception | None = None
    if not gene_id and hgnc_id:
        try:
            ens_id, cur_sym = _hgnc_lookup(session, hgnc_id)
            if ens_id:
                gene_id = ens_id
                method = "hgnc"
            elif cur_sym and cur_sym.upper() != symbol.upper():
                alt_id = _ensembl_symbol_lookup(session, cur_sym)
                if alt_id:
                    gene_id = alt_id
                    method = "hgnc_symbol"
        except (requests.RequestException, ValueError) as exc:
            hgnc_exc = exc

    if not gene_id:
        if hgnc_exc is not None:
            raise hgnc_exc
        return None, ambig_err or "not_found", ""

    # 4. Expanded gene + transcript + exon + MANE fetch.
    try:
        data = ensembl_get(session, f"/lookup/id/{gene_id}", {"expand": 1, "utr": 0, "mane": 1})
    except requests.HTTPError as exc:
        if _is_ensembl_missing_error(exc):
            return None, f"lookup_id_missing:{gene_id}", method
        raise
    if not isinstance(data, dict):
        return None, f"lookup_id_404:{gene_id}", method

    chrom = str(data.get("seq_region_name", ""))
    if chrom not in PRIMARY_CHROMS:
        return None, f"non_primary_chrom:{chrom}", method

    return data, "", method


def _extract_mane(tx: dict) -> tuple[str, str]:
    mane_field = tx.get("MANE")
    items = mane_field if isinstance(mane_field, list) else ([mane_field] if mane_field else [])
    found: set[str] = set()
    refseq_match = ""
    for item in items:
        if isinstance(item, dict):
            mtype = item.get("type", "")
            if mtype:
                found.add(mtype)
            if not refseq_match and item.get("refseq_match"):
                refseq_match = str(item["refseq_match"])
        elif isinstance(item, str):
            found.add(item)

    tags = tx.get("tags") or []
    if "MANE_Select" in found or "MANE_Select" in tags or tx.get("MANE_Select_Canonical"):
        return "MANE_Select", refseq_match
    if "MANE_Plus_Clinical" in found or "MANE_Plus_Clinical" in tags:
        return "MANE_Plus_Clinical", refseq_match
    return "", refseq_match


def parse_transcripts(gene_symbol: str, gene_meta: dict, data: dict) -> tuple[list[dict], int]:
    rows: list[dict] = []
    skipped_no_struct = 0
    for tx in data.get("Transcript") or []:
        if tx.get("biotype") != "protein_coding":
            continue
        translation = tx.get("Translation") or tx.get("translation") or {}
        exons = tx.get("Exon") or []
        if not exons or translation.get("start") is None or translation.get("end") is None:
            skipped_no_struct += 1
            continue

        raw_prot_len = translation.get("length")
        prot_len = int(raw_prot_len) if raw_prot_len else 0
        tags = list(tx.get("tags") or [])
        tag_set = set(tags)

        mane, refseq_match = _extract_mane(tx)
        appris = next((t for t in tags if t.startswith("appris")), "")
        canonical = 1 if (
            tx.get("is_canonical") or "Ensembl_canonical" in tag_set or "canonical" in tag_set
        ) else 0

        cds_start_nf = 1 if ({"cds_start_NF", "mRNA_start_NF"} & tag_set) else 0
        cds_end_nf = 1 if ({"cds_end_NF", "mRNA_end_NF"} & tag_set) else 0
        cds_incomplete = 1 if (cds_start_nf or cds_end_nf) else 0

        if mane == "MANE_Select":
            priority = 1
        elif mane == "MANE_Plus_Clinical":
            priority = 2
        elif appris.startswith("appris_principal"):
            priority = 3
        else:
            priority = 5

        rows.append({
            "gene_symbol": gene_symbol,
            "ncbi_gene_id": gene_meta.get("ncbi_gene_id", ""),
            "ensembl_gene_id": data.get("id", ""),
            "hgnc_id": gene_meta.get("hgnc_id", ""),
            "group": gene_meta.get("group", ""),
            "transcript_id": tx.get("id", ""),
            "protein_accession": translation.get("id", ""),
            "is_canonical": canonical,
            "biotype": "protein_coding",
            "cds_length": "",
            "protein_length": prot_len if prot_len else "",
            "exon_count": len(exons),
            "mane_status": mane,
            "refseq_match": refseq_match,
            "appris_tag": appris,
            "clinical_priority": priority,
            "cds_start_nf": cds_start_nf,
            "cds_end_nf": cds_end_nf,
            "cds_incomplete": cds_incomplete,
            "cds_length_note": "",
            "tags": ";".join(tags),
            "genome_assembly": "GRCh38",
            "retrieved_from": "ensembl_rest_lookup_expand",
        })
    return rows, skipped_no_struct


def fill_protein_and_cds_lengths(session: requests.Session, rows: list[dict]) -> None:
    missing_ids = list(
        dict.fromkeys(
            r["protein_accession"]
            for r in rows
            if r["protein_accession"] and not r["protein_length"]
        )
    )
    lengths: dict[str, int] = {}

    def run_batch(batch: list[str]) -> None:
        try:
            resp = session.post(
                f"{ENSEMBL_REST}/sequence/id",
                json={"ids": batch, "type": "protein"},
                timeout=REQUEST_TIMEOUT,
            )
            time.sleep(ENSEMBL_PAUSE)
            resp.raise_for_status()
            for entry in resp.json():
                if entry.get("id") and entry.get("seq"):
                    lengths[entry["id"]] = len(entry["seq"])
        except requests.RequestException as exc:
            if len(batch) > 1 and http_status(exc) in BISECT_HTTP_CODES:
                mid = len(batch) // 2
                run_batch(batch[:mid])
                run_batch(batch[mid:])
            else:
                print(f"    ! /sequence/id failed ({format_http_error(exc)})", file=sys.stderr)

    for start in range(0, len(missing_ids), SEQ_BATCH_SIZE):
        run_batch(missing_ids[start: start + SEQ_BATCH_SIZE])

    for r in rows:
        pid = r["protein_accession"]
        if pid in lengths and not r["protein_length"]:
            r["protein_length"] = lengths[pid]
        if r["protein_length"] and not r["cds_length"]:
            r["cds_length"] = int(r["protein_length"]) * 3
            note = "derived_from_protein_length_no_stop"
            if r["cds_incomplete"]:
                note += "_incomplete_cds"
            r["cds_length_note"] = note
            existing_tags = [t for t in r["tags"].split(";") if t]
            if "cds_length_derived_no_stop" not in existing_tags:
                existing_tags.append("cds_length_derived_no_stop")
            r["tags"] = ";".join(existing_tags)


def load_progress() -> dict:
    if PROGRESS_FILE.exists():
        raw = json.loads(PROGRESS_FILE.read_text(encoding="utf-8"))
        return {
            "done_genes": list(dict.fromkeys(raw.get("done_genes") or [])),
            "not_found": dict(raw.get("not_found") or {}),
            "symbol_map": dict(raw.get("symbol_map") or {}),
        }
    return {"done_genes": [], "not_found": {}, "symbol_map": {}}


def select_genes(group_filter: str | None, gene_filter: list[str] | None) -> list[dict]:
    if not INVENTORY_CSV.exists():
        sys.exit(f"Phase 1 inventory not found at {INVENTORY_CSV}. Run phase1 first.")
    with INVENTORY_CSV.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if gene_filter:
        wanted = {g.strip().upper() for g in gene_filter if g.strip()}
        return [r for r in rows if (r.get("gene_symbol") or "").strip().upper() in wanted]
    target = group_filter or "A"
    return [r for r in rows if (r.get("group") or "").strip() == target]


def main() -> None:
    raise_csv_field_limit()
    ap = argparse.ArgumentParser(description="Phase 2 transcript reference database")
    ap.add_argument("--group", choices=["A", "B", "C"], help="inventory group (default A)")
    ap.add_argument("--genes", help="comma-separated gene symbols (overrides --group)")
    ap.add_argument("--resume", action="store_true", help="skip genes already in cache + CSV")
    ap.add_argument("--fresh", action="store_true", help="discard existing CSV and progress (reuses cache)")
    ap.add_argument("--retry-missing", action="store_true", help="retry previously unmapped/skipped genes")
    args = ap.parse_args()

    OUT_DIR.mkdir(exist_ok=True)
    CACHE_DIR.mkdir(exist_ok=True)

    genes = select_genes(args.group, args.genes.split(",") if args.genes else None)
    print(f"{len(genes)} genes selected for Phase 2.")

    if args.fresh:
        progress = {"done_genes": [], "not_found": {}, "symbol_map": {}}
        rows_by_gene: dict[str, list[dict]] = {}
    else:
        progress = load_progress()
        rows_by_gene = load_existing_csv(CSV_PATH)

    done = set(progress["done_genes"])
    not_found: dict[str, str] = progress["not_found"]
    symbol_map: dict[str, str] = progress["symbol_map"]
    session = make_session()

    n_tx_new = 0
    n_skipped_no_struct = 0
    n_errors = 0
    dirty = 0

    try:
        for i, g in enumerate(genes, 1):
            symbol = (g.get("gene_symbol") or "").strip()
            if not symbol:
                continue
            cache_file = CACHE_DIR / f"{symbol}.json"

            if args.resume and not args.fresh:
                if symbol in done and cache_file.exists() and symbol in rows_by_gene:
                    continue
                if symbol in not_found and not args.retry_missing:
                    continue

            meta = {
                "ncbi_gene_id": "",
                "hgnc_id": (g.get("hgnc_id") or "").strip(),
                "group": (g.get("group") or "").strip(),
            }

            data = None
            if cache_file.exists():
                cached = json.loads(cache_file.read_text(encoding="utf-8"))
                chrom = str(cached.get("seq_region_name", ""))
                if chrom in PRIMARY_CHROMS:
                    data = cached
                    disp = (data.get("display_name") or "").strip()
                    if disp and disp.upper() != symbol.upper():
                        symbol_map[symbol] = disp
                else:
                    not_found[symbol] = f"non_primary_chrom:{chrom}"
                    done.discard(symbol)
                    rows_by_gene.pop(symbol, None)
                    progress["done_genes"] = sorted(done)
                    progress["not_found"] = not_found
                    progress["symbol_map"] = symbol_map
                    write_json_atomic(PROGRESS_FILE, progress)
                    continue
            else:
                try:
                    data, err, method = lookup_gene_data(session, symbol, meta["hgnc_id"])
                except (requests.RequestException, ValueError) as exc:
                    n_errors += 1
                    print(
                        f"  [{i}/{len(genes)}] {symbol}: retrieval error "
                        f"({format_http_error(exc) if isinstance(exc, requests.RequestException) else exc}); "
                        "will retry next run",
                        file=sys.stderr,
                    )
                    continue
                if data is None:
                    print(f"  [{i}/{len(genes)}] {symbol}: skipped ({err})")
                    not_found[symbol] = err
                    done.discard(symbol)
                    progress["done_genes"] = sorted(done)
                    progress["not_found"] = not_found
                    progress["symbol_map"] = symbol_map
                    write_json_atomic(PROGRESS_FILE, progress)
                    continue
                write_json_atomic(cache_file, data)
                disp = (data.get("display_name") or "").strip()
                if disp and disp.upper() != symbol.upper():
                    symbol_map[symbol] = disp
                    print(
                        f"  [{i}/{len(genes)}] {symbol}: resolved via {method} to "
                        f"{disp} ({data.get('id')})"
                    )

            rows, n_skip = parse_transcripts(symbol, meta, data)
            n_skipped_no_struct += n_skip
            fill_protein_and_cds_lengths(session, rows)
            rows_by_gene[symbol] = rows
            n_tx_new += len(rows)
            not_found.pop(symbol, None)
            done.add(symbol)
            dirty += 1

            progress["done_genes"] = sorted(done)
            progress["not_found"] = not_found
            progress["symbol_map"] = symbol_map
            write_json_atomic(PROGRESS_FILE, progress)

            if dirty >= 25 or i == len(genes):
                write_csv_atomic(CSV_PATH, rows_by_gene)
                dirty = 0
            if i % 25 == 0 or i == len(genes):
                print(f"  [{i}/{len(genes)}] processed; {n_tx_new} transcripts parsed this run")
    finally:
        total_rows = write_csv_atomic(CSV_PATH, rows_by_gene)
        progress["done_genes"] = sorted(done)
        progress["not_found"] = not_found
        progress["symbol_map"] = symbol_map
        write_json_atomic(PROGRESS_FILE, progress)

    n_incomplete = sum(
        int(r.get("cds_incomplete") or 0)
        for rs in rows_by_gene.values()
        for r in rs
    )
    print(f"\nDone. {len(rows_by_gene)} genes, {total_rows} transcripts in {CSV_PATH}")
    print(f"  incomplete CDS transcripts flagged : {n_incomplete}")
    print(f"  no-structure transcripts omitted   : {n_skipped_no_struct}")
    print(f"  transient retrieval errors         : {n_errors}")
    print(f"  renamed symbols mapped (see JSON)  : {len(symbol_map)}")
    if symbol_map:
        for old_sym, new_sym in sorted(symbol_map.items())[:20]:
            print(f"    - {old_sym} -> {new_sym}")
    print(f"  unmapped / non-primary genes       : {len(not_found)}")
    if not_found:
        for sym, reason in sorted(not_found.items())[:20]:
            print(f"    - {sym}: {reason}")


if __name__ == "__main__":
    main()