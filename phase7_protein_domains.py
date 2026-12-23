#!/usr/bin/env python3
"""
Stage 7 - Protein-level domain impact of Level 2 rescue candidates
==================================================================
Fixes vs original:
  - Reads exact '; removed LO-HI' from Stage 6 event strings + strand from
    phase2_output/cache/<GENE>.json (no missing 'strand' CSV column).
  - Replaces broken /map/cds/homo_sapiens/... call with exact local genomic->CDS
    coordinate projection verified against Ensembl /sequence/id?type=cds.
  - Fetches ENSP & Translation boundaries once per transcript (disk-cached).
  - Uses external_db=Uniprot/SWISSPROT (fallback Uniprot/SPTREMBL) in /xrefs/id.
  - Parses InterPro API results[] pagination properly, separates functional
    domains/sites from broad whole-protein family entries, and deduplicates.
  - Accounts for split codons across the junction and rejects de novo PTCs.
  - Joins GTEx evidence on (gene_symbol, variant_key, event), never variant_key alone.
  - Requires confirmed UniProt + InterPro fetch before calling domains_intact.
"""

from __future__ import annotations

import argparse
import csv
import json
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

ENSEMBL = "https://rest.ensembl.org"
INTERPRO = "https://www.ebi.ac.uk/interpro/api"

PROJECT = Path(__file__).resolve().parent
P2_CACHE = PROJECT / "phase2_output" / "cache"
P2_TX = PROJECT / "phase2_output" / "transcript_reference.csv"
P4_TX = PROJECT / "phase4_output" / "transcript_consequences.csv"
P6 = PROJECT / "phase6_output"
P6B = PROJECT / "phase6b_output"
OUT_DIR = PROJECT / "phase7_output"
API_CACHE = OUT_DIR / "api_cache"

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
FUNC_TYPES = {
    "domain", "repeat", "homologous_superfamily",
    "active_site", "binding_site", "conserved_site",
}
R2_EVENT_RE = re.compile(
    r"^alt\s+(donor|acceptor)\s+at\s+(\d+);\s*exon\s+(\d+)-(\d+);\s*removed\s+(\d+)-(\d+)$"
)


def make_session(ua: str) -> requests.Session:
    s = requests.Session()
    s.mount(
        "https://",
        HTTPAdapter(
            max_retries=Retry(
                total=4,
                backoff_factor=2,
                status_forcelist=[429, 500, 502, 503, 504],
                allowed_methods=["GET"],
            )
        ),
    )
    s.headers.update({"User-Agent": ua, "Accept": "application/json"})
    return s


def cached_json_get(
    session: requests.Session,
    cache_file: Path,
    url: str,
    params: dict | None = None,
    sleep_s: float = 0.15,
) -> dict | list | None:
    if cache_file.exists():
        raw = cache_file.read_text(encoding="utf-8")
        return None if raw == "null" else json.loads(raw)
    resp = session.get(url, params=params, timeout=60)
    time.sleep(sleep_s)
    if resp.status_code in (404, 204):
        cache_file.write_text("null", encoding="utf-8")
        return None
    resp.raise_for_status()
    data = resp.json()
    cache_file.write_text(json.dumps(data), encoding="utf-8")
    return data


def translate(nt: str) -> str:
    nt = nt.upper()
    aa = []
    for i in range(0, len(nt) - 2, 3):
        c = CODON_TABLE.get(nt[i : i + 3], "X")
        aa.append(c)
        if c == "*":
            break
    return "".join(aa)


def get_tx_bundle(session: requests.Session, tx_id: str) -> dict | None:
    """Fetch & cache transcript Exon/Translation metadata + CDS sequence."""
    meta = cached_json_get(
        session,
        API_CACHE / f"ens_tx_{tx_id}.json",
        f"{ENSEMBL}/lookup/id/{tx_id}",
        params={"expand": 1},
    )
    seq_obj = cached_json_get(
        session,
        API_CACHE / f"ens_cds_{tx_id}.json",
        f"{ENSEMBL}/sequence/id/{tx_id}",
        params={"type": "cds"},
    )
    if not isinstance(meta, dict) or not isinstance(seq_obj, dict):
        return None
    cds_seq = (seq_obj.get("seq") or "").upper()
    tr = meta.get("Translation") or {}
    t_start = tr.get("start")
    t_end = tr.get("end")
    exons = meta.get("Exon") or []
    if not cds_seq or not t_start or not t_end or not exons:
        return None
    strand = int(meta.get("strand", 1))
    # Build clipped coding exons in 5'->3' transcript sense order.
    sorted_ex = sorted(
        ((int(e["start"]), int(e["end"])) for e in exons),
        reverse=(strand == -1),
    )
    cds_exons: list[tuple[int, int]] = []
    for es, ee in sorted_ex:
        cs = max(es, int(t_start))
        ce = min(ee, int(t_end))
        if cs <= ce:
            cds_exons.append((cs, ce))
    total_len = sum(ce - cs + 1 for cs, ce in cds_exons)
    if total_len != len(cds_seq):
        return {
            "ok": False,
            "reason": f"cds_len_mismatch({total_len}vs{len(cds_seq)})",
        }
    return {
        "ok": True,
        "strand": strand,
        "ensp": str(tr.get("id") or ""),
        "cds_exons": cds_exons,
        "cds_seq": cds_seq,
    }


def map_interval_to_cds(
    cds_exons: list[tuple[int, int]], strand: int, lo: int, hi: int
) -> tuple[int, int] | None:
    """Map genomic inclusive [lo, hi] inside one coding exon to 1-based CDS [j1, j2]."""
    offset = 0
    for cs, ce in cds_exons:
        if cs <= lo and hi <= ce:
            if strand == 1:
                j1 = offset + (lo - cs) + 1
                j2 = offset + (hi - cs) + 1
            else:
                j1 = offset + (ce - hi) + 1
                j2 = offset + (ce - lo) + 1
            return (j1, j2)
        offset += ce - cs + 1
    return None


def get_uniprot_acc(session: requests.Session, ensp: str) -> str | None:
    if not ensp:
        return None
    for db in ("Uniprot/SWISSPROT", "Uniprot/SPTREMBL"):
        tag = db.replace("/", "_")
        data = cached_json_get(
            session,
            API_CACHE / f"xref_{ensp}_{tag}.json",
            f"{ENSEMBL}/xrefs/id/{ensp}",
            params={"external_db": db},
        )
        if not isinstance(data, list):
            continue
        for x in data:
            if x.get("dbname") == db:
                acc = str(x.get("primary_id") or "").strip()
                if acc and not acc.startswith("UPI"):
                    return acc
    return None


def get_interpro_entries(session: requests.Session, uniprot_acc: str) -> tuple[bool, list[dict]]:
    """Fetch all paginated InterPro entries for one UniProt accession."""
    cache_file = API_CACHE / f"ipr_{uniprot_acc}.json"
    if cache_file.exists():
        raw = json.loads(cache_file.read_text(encoding="utf-8"))
        return bool(raw.get("ok")), raw.get("entries", [])

    entries: dict[tuple, dict] = {}
    url: str | None = f"{INTERPRO}/entry/interpro/protein/uniprot/{uniprot_acc}"
    params: dict | None = {"page_size": 200}
    try:
        while url:
            resp = session.get(url, params=params, timeout=90)
            params = None  # pagination 'next' URL already contains query params
            time.sleep(1.0)
            if resp.status_code in (404, 204):
                break
            resp.raise_for_status()
            payload = resp.json()
            for item in payload.get("results") or []:
                meta = item.get("metadata") or {}
                acc = str(meta.get("accession") or "")
                nm = meta.get("name")
                name = str(nm.get("name") if isinstance(nm, dict) else (nm or ""))
                etype = str(meta.get("type") or "").lower()
                for prot in item.get("proteins") or []:
                    pacc = str(prot.get("accession") or "").upper()
                    if pacc and pacc != uniprot_acc.upper():
                        continue
                    for loc in prot.get("entry_protein_locations") or []:
                        for frag in loc.get("fragments") or []:
                            st, en = frag.get("start"), frag.get("end")
                            if isinstance(st, int) and isinstance(en, int):
                                key = (acc, etype, st, en)
                                entries[key] = {
                                    "accession": acc,
                                    "name": name,
                                    "type": etype,
                                    "start": st,
                                    "end": en,
                                }
            url = payload.get("next")
    except requests.RequestException:
        return False, []

    out = list(entries.values())
    cache_file.write_text(json.dumps({"ok": True, "entries": out}), encoding="utf-8")
    return True, out


def load_gtex_evidence() -> dict[tuple[str, str, str], str]:
    """Load Stage 6b status keyed by (gene_symbol, variant_key, event)."""
    ev: dict[tuple[str, str, str], str] = {}
    api_jv = P6B / "junction_validation.csv"
    if api_jv.exists():
        with api_jv.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                ev[(r.get("gene_symbol", ""), r.get("variant_key", ""), r.get("event", ""))] = (
                    r.get("observed_in_target_tissue", "")
                )
    gct_jv = P6B / "gtex_variant_validation.csv"
    if not ev and gct_jv.exists():
        # Offline Stage 6b stores event_id rather than raw event text; also allow variant-level fallback flag separately.
        with gct_jv.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                st = r.get("best_muscle_heart_status", "")
                val = "Y" if st == "observed_supported" else ("low" if st == "observed_low" else "N")
                ev[(r.get("gene_symbol", ""), r.get("variant_key", ""), r.get("event_id", ""))] = val
    return ev


def load_mane_fs() -> set[tuple[str, str]]:
    if not P4_TX.exists():
        return set()
    out: set[tuple[str, str]] = set()
    with P4_TX.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("mane_status") == "MANE_Select" and r.get("consequence_class") == "frameshift":
                out.add((r["variant_key"], r["gene_symbol"]))
    return out


def is_compact_l2(row: dict) -> bool:
    if row.get("near_alt_splice") != "N":
        return False
    if row.get("any_wt_ok") == "N":
        return False
    pct = row.get("removed_pct_ref_cds")
    if pct is not None and pct != "":
        return float(pct) <= 10.0
    return True


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, help="default: rescue_candidates_enriched.csv if present")
    ap.add_argument("--genes", help="comma-separated gene symbols")
    ap.add_argument("--tier", choices=["all", "mane_fs", "compact", "primary"], default="primary")
    ap.add_argument("--max-events", type=int, default=0)
    args = ap.parse_args()

    OUT_DIR.mkdir(exist_ok=True)
    API_CACHE.mkdir(exist_ok=True)

    src = args.input or (
        P6 / "rescue_candidates_enriched.csv"
        if (P6 / "rescue_candidates_enriched.csv").exists()
        else P6 / "rescue_candidates.csv"
    )
    if not src.exists():
        sys.exit(f"Stage 6 candidates not found: {src}")

    gene_filter = ({g.strip().upper() for g in args.genes.split(",") if g.strip()}
                   if args.genes else None)
    mane_fs = load_mane_fs() if args.tier in ("mane_fs", "primary") else set()

    # Reference transcript per gene (MANE_Select > MANE_Plus_Clinical > lowest clinical_priority).
    gene_ref_tx: dict[str, str] = {}
    gene_ref_rank: dict[str, int] = {}
    with P2_TX.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            sym = r.get("gene_symbol", "")
            if not sym:
                continue
            ms = r.get("mane_status", "")
            rank = 0 if ms == "MANE_Select" else (1 if ms == "MANE_Plus_Clinical" else int(r.get("clinical_priority") or 9) + 1)
            if sym not in gene_ref_rank or rank < gene_ref_rank[sym]:
                gene_ref_rank[sym] = rank
                gene_ref_tx[sym] = r.get("transcript_id", "")

    gtex_map = load_gtex_evidence()

    rows_in: list[dict] = []
    with src.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("level") != "2" or row.get("route") not in ("alt_donor", "alt_acceptor"):
                continue
            gene = row.get("gene_symbol", "").strip()
            if gene_filter and gene.upper() not in gene_filter:
                continue
            vk = row.get("variant_key", "").strip()
            is_mfs = (vk, gene) in mane_fs if mane_fs else False
            is_comp = is_compact_l2(row)
            is_prim = (row.get("any_mane") == "Y" or row.get("any_gencode_primary") == "Y")
            if args.tier == "mane_fs" and not is_mfs:
                continue
            if args.tier == "compact" and not is_comp:
                continue
            if args.tier == "primary" and not (is_mfs and is_comp and is_prim):
                continue
            rows_in.append(row)
    if args.max_events:
        rows_in = rows_in[: args.max_events]
    if not rows_in:
        sys.exit(f"No Level 2 rows selected from {src} (tier={args.tier}).")

    session = make_session("nm-frameshift-stage7/2.0")
    tx_mem: dict[str, dict | None] = {}
    up_mem: dict[str, str | None] = {}
    ipr_mem: dict[str, tuple[bool, list[dict]]] = {}
    event_cache: dict[tuple[str, int, int], dict] = {}
    stats: Counter[str] = Counter()
    out_rows: list[dict] = []
    l3_rows: list[dict] = []

    for i, ev in enumerate(rows_in, 1):
        gene = ev["gene_symbol"].strip()
        vk = ev["variant_key"].strip()
        ev_str = (ev.get("event") or "").strip()
        m = R2_EVENT_RE.match(ev_str)
        if not m:
            stats["event_unparseable"] += 1
            continue
        site, s, e, lo, hi = (int(m.group(k)) for k in range(2, 7))
        removed = int(ev.get("removed_nt") or (hi - lo + 1))
        if hi - lo + 1 != removed or removed % 3 != 0:
            stats["invalid_removed_nt_or_non_mod3"] += 1
            continue

        tx_id = gene_ref_tx.get(gene, "")
        if not tx_id:
            stats["no_ref_tx"] += 1
            continue

        ekey = (tx_id, lo, hi)
        if ekey not in event_cache:
            if tx_id not in tx_mem:
                tx_mem[tx_id] = get_tx_bundle(session, tx_id)
            bundle = tx_mem[tx_id]
            if bundle is None or not bundle.get("ok"):
                reason = bundle["reason"] if bundle else "tx_fetch_failed"
                stats[reason] += 1
                event_cache[ekey] = {"ok": False, "reason": reason}
            else:
                cds_span = map_interval_to_cds(bundle["cds_exons"], bundle["strand"], lo, hi)
                if cds_span is None:
                    stats["not_entirely_in_ref_cds"] += 1
                    event_cache[ekey] = {"ok": False, "reason": "not_entirely_in_ref_cds"}
                else:
                    j1, j2 = cds_span
                    cds_seq = bundle["cds_seq"]
                    wt_prot = translate(cds_seq)
                    if len(cds_seq) % 3 != 0 or not wt_prot.endswith("*"):
                        stats["wt_cds_invalid_or_internal_stop"] += 1
                        event_cache[ekey] = {"ok": False, "reason": "wt_cds_invalid"}
                    else:
                        alt_nt = cds_seq[: j1 - 1] + cds_seq[j2:]
                        alt_prot = translate(alt_nt)
                        wt_len = len(wt_prot) - 1
                        alt_len = alt_prot.index("*") if "*" in alt_prot else len(alt_prot)
                        n_del_res = removed // 3
                        has_ptc = (alt_len != wt_len - n_del_res) or ("*" not in alt_prot)
                        split_codon = ((j1 - 1) % 3) != 0
                        # All WT residues touched by deleted CDS bases [j1, j2]
                        del_first = ((j1 - 1) // 3) + 1
                        del_last = ((j2 - 1) // 3) + 1

                        ensp = bundle["ensp"]
                        if ensp not in up_mem:
                            up_mem[ensp] = get_uniprot_acc(session, ensp)
                        up_acc = up_mem[ensp]
                        if up_acc:
                            if up_acc not in ipr_mem:
                                ipr_mem[up_acc] = get_interpro_entries(session, up_acc)
                            ipr_ok, entries = ipr_mem[up_acc]
                        else:
                            ipr_ok, entries = False, []

                        whole_del, part_del, fam_ov = [], [], []
                        for d in entries:
                            if d["start"] <= del_last and d["end"] >= del_first:
                                if d["type"] in FUNC_TYPES:
                                    if d["start"] >= del_first and d["end"] <= del_last:
                                        whole_del.append(d)
                                    else:
                                        part_del.append(d)
                                else:
                                    fam_ov.append(d)

                        if not up_acc:
                            dom_status = "no_uniprot_xref"
                        elif not ipr_ok:
                            dom_status = "interpro_error"
                        elif whole_del or part_del:
                            dom_status = "disrupted"
                        else:
                            dom_status = "intact"

                        event_cache[ekey] = {
                            "ok": True,
                            "ref_tx": tx_id,
                            "ensp": ensp,
                            "wt_protein_length": wt_len,
                            "alt_protein_length": alt_len,
                            "residues_deleted": n_del_res,
                            "wt_residues_affected": f"{del_first}-{del_last}",
                            "split_codon_junction": "Y" if split_codon else "N",
                            "denovo_ptc_or_stop_loss": "Y" if has_ptc else "N",
                            "uniprot_accession": up_acc or "",
                            "interpro_func_entries": sum(1 for d in entries if d["type"] in FUNC_TYPES),
                            "domain_status": dom_status,
                            "domains_deleted_whole": ";".join(f"{d['accession']}:{d['type']}({d['start']}-{d['end']})" for d in whole_del),
                            "domains_partially_truncated": ";".join(f"{d['accession']}:{d['type']}({d['start']}-{d['end']})" for d in part_del),
                            "family_entries_overlapped": ";".join(f"{d['accession']}({d['start']}-{d['end']})" for d in fam_ov),
                        }

        res = event_cache[ekey]
        if not res["ok"]:
            continue

        # Support both API (gene, vk, event) and offline .gct.gz (gene, vk, event_id) keys.
        side = "right" if lo == site + 1 else "left"
        eid = f"{gene}|{ev['route']}|{s}-{e}|{side}:{site}"
        observed = gtex_map.get((gene, vk, ev_str)) or gtex_map.get((gene, vk, eid)) or "not_assessed"
        intact = (res["domain_status"] == "intact") and (res["denovo_ptc_or_stop_loss"] == "N")
        level3 = "Y" if (intact and observed == "Y") else "N"

        row_out = {
            "gene_symbol": gene,
            "variant_key": vk,
            "route": ev["route"],
            "event": ev_str,
            "removed_nt": removed,
            "del_genomic": f"{lo}-{hi}",
            **{k: v for k, v in res.items() if k != "ok"},
            "gtex_observed": observed,
            "level3_candidate": level3,
        }
        out_rows.append(row_out)
        if level3 == "Y":
            l3_rows.append(row_out)
        stats["rows_processed"] += 1
        if i % 20 == 0 or i == len(rows_in):
            print(f"  [{i}/{len(rows_in)}] rows evaluated (unique events cached={len(event_cache)})")

    def write_csv(path: Path, rows: list[dict]) -> None:
        if not rows:
            path.write_text("", encoding="utf-8")
            return
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(OUT_DIR / "protein_domain_impact.csv", out_rows)
    write_csv(OUT_DIR / "stage7_candidates.csv", l3_rows)

    n = len(out_rows)
    n_dis = sum(1 for r in out_rows if r["domain_status"] == "disrupted")
    n_int = sum(1 for r in out_rows if r["domain_status"] == "intact" and r["denovo_ptc_or_stop_loss"] == "N")
    n_ptc = sum(1 for r in out_rows if r["denovo_ptc_or_stop_loss"] == "Y")
    n_unk = sum(1 for r in out_rows if r["domain_status"] in ("no_uniprot_xref", "interpro_error"))
    lines = [
        "Stage 7 summary - protein domain impact of Level 2 candidates",
        "=============================================================",
        f"Source CSV / tier                               : {src} / {args.tier}",
        f"Variant-event rows analysed                     : {n}",
        f"  functional domain/site disrupted (whole+part) : {n_dis} ({100*n_dis/max(n,1):.1f}%)",
        f"  de novo PTC / stop-loss at junction           : {n_ptc}",
        f"  no UniProt xref or InterPro fetch error       : {n_unk}",
        f"  confirmed intact (no PTC, UniProt verified)   : {n_int} ({100*n_int/max(n,1):.1f}%)",
        f"Level 3 candidates (intact + GTEx observed='Y') : {len(l3_rows)}",
        f"Diagnostics                                     : {dict(stats)}",
        "",
        "Caveats:",
        "  - Broad 'family' entries are logged separately so whole-protein spans",
        "    do not falsely flag compact deletions as domain loss.",
        "  - 'intact' means no annotated InterPro domain/repeat/site overlaps",
        "    the affected residues; unannotated disordered regions may still be functional.",
    ]
    (OUT_DIR / "stage7_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()