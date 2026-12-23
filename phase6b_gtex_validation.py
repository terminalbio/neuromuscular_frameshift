#!/usr/bin/env python3
"""
Stage 6b (API v2) - GTEx median junction-read validation of Stage 6 events
==========================================================================
Fixes vs original:
  - Derives exact bypass & competing intron coordinates from
    phase2_output/cache/<GENE>.json + '; removed LO-HI' (handles + and - strand).
  - Matches intron ends symmetrically with |delta| <= tol (default 0 nt exact,
    configurable via --tol), never containment (<= / >=).
  - Deduplicates queries/counts to unique splice events; supports --tier.
  - Paginates GTEx API v2 responses defensively and preserves float medians.
  - Tracks per-gene fetch errors separately from empty junction responses.
  - Note: Bulk medians miss isoforms expressed in <50% of samples; prefer
    phase6b_gtex_junctions.py on local GTEx .gct.gz downloads for PSI/read depth.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

try:
    import requests
    from requests.adapters import HTTPAdapter, Retry
except ImportError:
    sys.exit("The 'requests' package is required: pip install requests")

GTEX = "https://gtexportal.org/api/v2"
DEFAULT_DATASET = "gtex_v8"  # verify active datasetId on gtexportal.org/api/v2
TISSUES = [
    "Muscle_Skeletal",
    "Heart_Left_Ventricle",
    "Heart_Atrial_Appendage",
]

PROJECT = Path(__file__).resolve().parent
P2_CACHE = PROJECT / "phase2_output" / "cache"
P4_TX = PROJECT / "phase4_output" / "transcript_consequences.csv"
P6 = PROJECT / "phase6_output"
OUT_DIR = PROJECT / "phase6b_output"

R2_EVENT_RE = re.compile(
    r"^alt\s+(donor|acceptor)\s+at\s+(\d+);\s*exon\s+(\d+)-(\d+);\s*removed\s+(\d+)-(\d+)$"
)
JXN_ID_RE = re.compile(
    r"^(?:chr)?([0-9]+|[XYM]|MT)[_:]([0-9]+)[_\-:]+([0-9]+)",
    re.IGNORECASE,
)


def make_session() -> requests.Session:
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
    s.headers.update({"User-Agent": "nm-frameshift-stage6b/2.0"})
    return s


def gtex_get_all_pages(
    session: requests.Session,
    path: str,
    params: dict,
    max_pages: int = 100,
    dump_file: Path | None = None,
) -> list[dict]:
    """Fetch all pages from a GTEx API v2 endpoint defensively."""
    out: list[dict] = []
    page = 0
    items_per_page = int(params.get("itemsPerPage", 1000))
    while page < max_pages:
        q = {**params, "page": page}
        resp = session.get(f"{GTEX}{path}", params=q, timeout=60)
        time.sleep(0.5)
        if resp.status_code == 404:
            return []
        resp.raise_for_status()
        payload = resp.json()
        if dump_file is not None and page == 0 and not dump_file.exists():
            dump_file.write_text(
                json.dumps(payload, indent=2)[:20000], encoding="utf-8"
            )
        data = payload.get("data") or []
        out.extend(data)
        pinfo = payload.get("paging_info") or {}
        n_pages = pinfo.get("numberOfPages")
        if isinstance(n_pages, int):
            if page + 1 >= n_pages:
                break
        elif len(data) < items_per_page:
            break
        if not data:
            break
        page += 1
    return out


def parse_junction_coords(junction: dict) -> tuple[str, int, int] | None:
    """Parse (chrom, start, end) from a GTEx junction record."""
    jid = str(junction.get("junctionId") or "")
    chrom = ""
    m = JXN_ID_RE.match(jid.strip())
    if m:
        chrom = m.group(1).upper()
        if chrom == "MT":
            chrom = "M"
        id_s, id_e = int(m.group(2)), int(m.group(3))
    else:
        id_s = id_e = 0

    start = junction.get("start")
    end = junction.get("end")
    if isinstance(start, int) and isinstance(end, int) and start > 0 and end > 0:
        if not chrom:
            raw_c = str(junction.get("chromosome") or "").upper().removeprefix("CHR")
            chrom = "M" if raw_c == "MT" else raw_c
        return (chrom, min(start, end), max(start, end)) if chrom else None
    if chrom and id_s > 0 and id_e > 0:
        return (chrom, min(id_s, id_e), max(id_s, id_e))
    return None


def load_gene_cache(gene: str) -> dict | None:
    gf = P2_CACHE / f"{gene}.json"
    if not gf.exists():
        return None
    data = json.loads(gf.read_text(encoding="utf-8"))
    chrom = str(data.get("seq_region_name") or "").upper().removeprefix("CHR")
    tx_exons: dict[str, list[tuple[int, int]]] = {}
    tx_rank: dict[str, int] = {}
    by_exon: dict[tuple[int, int], list[tuple[str, int]]] = defaultdict(list)
    ensg = str(data.get("id") or "")
    for tx in data.get("Transcript") or []:
        if tx.get("biotype") != "protein_coding":
            continue
        tid = str(tx.get("id") or "")
        if not ensg and tx.get("Parent"):
            ensg = str(tx["Parent"])
        raw_exons = tx.get("Exon") or []
        if not tid or not raw_exons:
            continue
        exs = sorted((int(e["start"]), int(e["end"])) for e in raw_exons)
        tx_exons[tid] = exs
        mane = tx.get("MANE")
        items = mane if isinstance(mane, list) else ([mane] if mane else [])
        mtypes = {x.get("type", "") if isinstance(x, dict) else str(x) for x in items}
        if "MANE_Select" in mtypes:
            rank = 0
        elif "MANE_Plus_Clinical" in mtypes:
            rank = 1
        elif tx.get("gencode_primary"):
            rank = 2
        elif tx.get("is_canonical"):
            rank = 3
        else:
            rank = 4
        tx_rank[tid] = rank
        for idx, ex in enumerate(exs):
            by_exon[ex].append((tid, idx))
    return {
        "chrom": chrom,
        "ensg": ensg,
        "tx_exons": tx_exons,
        "tx_rank": tx_rank,
        "by_exon": by_exon,
    }


def derive_r2_introns(
    ev_info: dict, model: dict
) -> tuple[tuple[str, int, int], tuple[str, int, int] | None] | None:
    """Return (bypass_intron, competing_intron) in 1-based inclusive coords."""
    chrom = model["chrom"]
    tx_exons = model["tx_exons"]
    tx_rank = model["tx_rank"]
    s, e = ev_info["exon_s"], ev_info["exon_e"]
    side, site = ev_info["side"], ev_info["site"]
    retained = (s, site) if side == "right" else (site, e)
    comp_candidates = model["by_exon"].get((s, e), [])

    best = None
    best_score = None
    for tid in sorted(ev_info["supporting_tx"]):
        exs = tx_exons.get(tid)
        if not exs:
            continue
        try:
            ridx = exs.index(retained)
        except ValueError:
            continue
        if side == "right":
            if ridx >= len(exs) - 1:
                continue
            next_s = exs[ridx + 1][0]
            bypass = (chrom, site + 1, next_s - 1)
            if bypass[1] > bypass[2]:
                continue
            comp = None
            comp_score = None
            for ctid, cidx in comp_candidates:
                cexs = tx_exons[ctid]
                if cidx >= len(cexs) - 1:
                    continue
                cn_s = cexs[cidx + 1][0]
                if e + 1 <= cn_s - 1:
                    sc = (-int(cn_s == next_s), tx_rank[ctid], -len(cexs), ctid)
                    if comp_score is None or sc < comp_score:
                        comp_score = sc
                        comp = (chrom, e + 1, cn_s - 1)
            flank_ok = int(comp is not None and comp[2] == bypass[2])
        else:
            if ridx == 0:
                continue
            prev_e = exs[ridx - 1][1]
            bypass = (chrom, prev_e + 1, site - 1)
            if bypass[1] > bypass[2]:
                continue
            comp = None
            comp_score = None
            for ctid, cidx in comp_candidates:
                cexs = tx_exons[ctid]
                if cidx == 0:
                    continue
                cp_e = cexs[cidx - 1][1]
                if cp_e + 1 <= s - 1:
                    sc = (-int(cp_e == prev_e), tx_rank[ctid], -len(cexs), ctid)
                    if comp_score is None or sc < comp_score:
                        comp_score = sc
                        comp = (chrom, cp_e + 1, s - 1)
            flank_ok = int(comp is not None and comp[1] == bypass[1])
        score = (flank_ok, -tx_rank[tid], -len(exs))
        if best_score is None or score > best_score:
            best_score = score
            best = (bypass, comp)
    return best


def is_compact_l2(row: dict) -> bool:
    if row.get("near_alt_splice") != "N":
        return False
    if row.get("any_wt_ok") == "N":
        return False
    pct = row.get("removed_pct_ref_cds")
    if pct is not None and pct != "":
        return float(pct) <= 10.0
    return True


def load_mane_fs() -> set[tuple[str, str]]:
    if not P4_TX.exists():
        return set()
    out: set[tuple[str, str]] = set()
    with P4_TX.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("mane_status") == "MANE_Select" and r.get("consequence_class") == "frameshift":
                out.add((r["variant_key"], r["gene_symbol"]))
    return out


def match_records(
    jrecords: list[dict], intron: tuple[str, int, int], tol: int
) -> tuple[dict[str, float], int, str]:
    """Match junction records symmetrically within ±tol nt of (chrom, start, end)."""
    chrom, is1, ie1 = intron
    per_tissue: dict[str, float] = {}
    n_matched = 0
    best_delta = ""
    for j in jrecords:
        jc = parse_junction_coords(j)
        if not jc or jc[0] != chrom:
            continue
        ds, de = jc[1] - is1, jc[2] - ie1
        if abs(ds) <= tol and abs(de) <= tol:
            n_matched += 1
            if not best_delta:
                best_delta = f"{ds:+d},{de:+d}"
            tid = str(j.get("tissueSiteDetailId") or "")
            if not tid:
                continue
            raw_med = j.get("medianReadCount", j.get("median"))
            try:
                med = float(raw_med) if raw_med not in (None, "") else 0.0
            except (TypeError, ValueError):
                med = 0.0
            per_tissue[tid] = max(per_tissue.get(tid, 0.0), med)
    return per_tissue, n_matched, best_delta


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, help="default: rescue_candidates_enriched.csv if present")
    ap.add_argument("--dataset-id", default=DEFAULT_DATASET)
    ap.add_argument("--genes", help="comma-separated gene symbols")
    ap.add_argument("--tier", choices=["all", "mane_fs", "compact", "primary"], default="primary")
    ap.add_argument("--tol", type=int, default=2, help="max symmetric coordinate offset (nt)")
    ap.add_argument("--max-events", type=int, default=0)
    ap.add_argument("--dump-sample", action="store_true", help="save first raw API JSON payload")
    args = ap.parse_args()
    OUT_DIR.mkdir(exist_ok=True)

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

    events: dict[str, dict] = {}
    var_rows: list[dict] = []
    parse_errors = 0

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

            m = R2_EVENT_RE.match((row.get("event") or "").strip())
            if not m:
                parse_errors += 1
                continue
            kind, site, s, e, lo, hi = (
                m.group(1), int(m.group(2)), int(m.group(3)),
                int(m.group(4)), int(m.group(5)), int(m.group(6)),
            )
            if lo == site + 1 and hi == e:
                side = "right"
            elif lo == s and hi == site - 1:
                side = "left"
            else:
                parse_errors += 1
                continue

            eid = f"{gene}|{row['route']}|{s}-{e}|{side}:{site}"
            tids = {t for t in (row.get("supporting_tx") or "").split(";") if t}
            ed = events.setdefault(eid, {
                "event_id": eid, "gene_symbol": gene, "route": row["route"],
                "event": row["event"], "kind": kind, "site": site,
                "exon_s": s, "exon_e": e, "side": side,
                "removed_nt": row.get("removed_nt", ""),
                "supporting_tx": set(), "variants": set(),
            })
            ed["supporting_tx"].update(tids)
            ed["variants"].add(vk)
            var_rows.append({"event_id": eid, **row})

    event_list = list(events.values())
    if args.max_events:
        event_list = event_list[: args.max_events]
        keep_ids = {ed["event_id"] for ed in event_list}
        var_rows = [vr for vr in var_rows if vr["event_id"] in keep_ids]
    if not event_list:
        sys.exit(f"No Level 2 events selected from {src} (tier={args.tier}).")

    session = make_session()
    gene_models: dict[str, dict | None] = {}
    gene_jxn_cache: dict[str, list[dict] | None] = {}  # None = network error
    gene_errors: Counter[str] = Counter()
    event_errors: Counter[str] = Counter()
    dump_path = (OUT_DIR / "api_sample_payload.json") if args.dump_sample else None

    ev_results: dict[str, dict] = {}
    for idx, ed in enumerate(event_list, 1):
        gene = ed["gene_symbol"]
        if gene not in gene_models:
            gene_models[gene] = load_gene_cache(gene)
        model = gene_models[gene]
        if model is None or not model["ensg"]:
            event_errors["gene_cache_missing"] += 1
            continue
        derived = derive_r2_introns(ed, model)
        if derived is None:
            event_errors["intron_derivation_failed"] += 1
            continue
        bypass, comp = derived

        if gene not in gene_jxn_cache:
            try:
                gene_jxn_cache[gene] = gtex_get_all_pages(
                    session,
                    "/expression/medianJunctionExpression",
                    {
                        "gencodeId": model["ensg"],
                        "datasetId": args.dataset_id,
                        "itemsPerPage": 1000,
                    },
                    dump_file=dump_path,
                )
                if not gene_jxn_cache[gene]:
                    gene_errors["no_junctions_for_gene"] += 1
            except requests.RequestException as exc:
                gene_errors[f"api_{exc.__class__.__name__}"] += 1
                gene_jxn_cache[gene] = None

        jrecords = gene_jxn_cache[gene]
        if jrecords is None:
            status_tag = "api_error"
            b_tissues: dict[str, float] = {}
            c_tissues: dict[str, float] = {}
            n_match = 0
            delta = ""
        else:
            b_tissues, n_match, delta = match_records(jrecords, bypass, args.tol)
            c_tissues = match_records(jrecords, comp, args.tol)[0] if comp else {}
            skm = b_tissues.get("Muscle_Skeletal", 0.0)
            hlv = b_tissues.get("Heart_Left_Ventricle", 0.0)
            haa = b_tissues.get("Heart_Atrial_Appendage", 0.0)
            status_tag = "Y" if (skm > 0 or hlv > 0 or haa > 0) else "N"

        def med_psi(tname: str) -> str:
            bv = b_tissues.get(tname, 0.0)
            cv = c_tissues.get(tname, 0.0)
            return f"{bv / (bv + cv):.4f}" if (comp and (bv + cv) > 0) else ""

        ev_results[ed["event_id"]] = {
            "event_id": ed["event_id"],
            "gene_symbol": gene,
            "route": ed["route"],
            "event": ed["event"],
            "removed_nt": ed["removed_nt"],
            "n_variants": len(ed["variants"]),
            "expected_bypass_intron": f"{bypass[0]}:{bypass[1]}-{bypass[2]}",
            "expected_competing_intron": f"{comp[0]}:{comp[1]}-{comp[2]}" if comp else "",
            "coord_delta_start_end": delta,
            "gtex_junctions_matched": n_match,
            "observed_in_target_tissue": status_tag,
            "median_reads_muscle_skeletal": b_tissues.get("Muscle_Skeletal", 0.0),
            "median_reads_heart_lv": b_tissues.get("Heart_Left_Ventricle", 0.0),
            "median_reads_heart_aa": b_tissues.get("Heart_Atrial_Appendage", 0.0),
            "median_psi_muscle_skeletal": med_psi("Muscle_Skeletal"),
            "median_psi_heart_lv": med_psi("Heart_Left_Ventricle"),
            "median_psi_heart_aa": med_psi("Heart_Atrial_Appendage"),
            "level_after_gtex": (
                "3-pending-domains" if status_tag == "Y"
                else ("api_error" if status_tag == "api_error" else "2-unobserved")
            ),
        }
        if idx % 20 == 0 or idx == len(event_list):
            print(f"  [{idx}/{len(event_list)}] unique events checked")

    ev_rows = list(ev_results.values())
    var_out: list[dict] = []
    for vr in var_rows:
        er = ev_results.get(vr["event_id"])
        if er is None:
            continue
        var_out.append({
            "gene_symbol": vr["gene_symbol"],
            "variant_key": vr["variant_key"],
            "route": vr["route"],
            "event": vr["event"],
            **{k: v for k, v in er.items() if k not in ("gene_symbol", "route", "event", "n_variants")},
        })

    def write_csv(path: Path, rows: list[dict]) -> None:
        if not rows:
            path.write_text("", encoding="utf-8")
            return
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(OUT_DIR / "junction_event_validation.csv", ev_rows)
    write_csv(OUT_DIR / "junction_validation.csv", var_out)

    ne = len(ev_rows)
    n_obs = sum(1 for r in ev_rows if r["observed_in_target_tissue"] == "Y")
    n_skm = sum(1 for r in ev_rows if r["median_reads_muscle_skeletal"] > 0)
    n_hlv = sum(1 for r in ev_rows if r["median_reads_heart_lv"] > 0)
    n_haa = sum(1 for r in ev_rows if r["median_reads_heart_aa"] > 0)
    lines = [
        "Stage 6b summary - GTEx API v2 median junction validation",
        "=========================================================",
        f"Source CSV                              : {src}",
        f"Tier / dataset / tol                    : {args.tier} / {args.dataset_id} / ±{args.tol} nt",
        f"Unique events checked                   : {ne} (parse_errors={parse_errors})",
        f"  observed (>0 median in muscle/heart)  : {n_obs} ({100*n_obs/max(ne,1):.1f}%)",
        f"  skeletal muscle > 0                   : {n_skm}",
        f"  heart left ventricle > 0              : {n_hlv}",
        f"  heart atrial appendage > 0            : {n_haa}",
        f"Variant-event rows written              : {len(var_out)}",
        f"Per-gene notes                          : {dict(gene_errors) or 'none'}",
        f"Per-event notes                         : {dict(event_errors) or 'none'}",
        "",
        "Caveats:",
        "  - Bulk median reads = 0 whenever usage occurs in <50% of samples.",
        "  - Confirm unversioned gencodeId handling & active datasetId with --dump-sample.",
        "  - For full sample-level read counts and PSI, use phase6b_gtex_junctions.py.",
    ]
    (OUT_DIR / "stage6b_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()