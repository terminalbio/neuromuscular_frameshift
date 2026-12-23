#!/usr/bin/env python3
"""
Stage 6b - GTEx junction-read validation of Stage 6 rescue candidates
=====================================================================
Offline, standard-library-only validator reading local GTEx-format junction
read-count matrices (.gct / .gct.gz v1.2 or v1.3, or TSV) and the matching
sample-attributes table (.txt / .tsv / .csv).

Evaluates both:
  - Route 2 (alt_donor / alt_acceptor): rescue intron R vs competing intron C
      bypass_fraction = R / (R + C)
  - Route 1 (exon_skip): skip intron S vs inclusion introns I1, I2
      bypass_fraction = S / (0.5 * (I1 + I2) + S)

Outputs (./phase6b_output/):
  gtex_event_validation.csv     one row per unique (gene, route, exon, event)
  gtex_variant_validation.csv   one row per variant x gene x event
  gtex_junction_details.csv     all individual intron pairs evaluated
  stage6b_summary.txt           tier-stratified counts and top events

Quick checks (no GTEx download required):
  python phase6b_gtex_junctions.py --self-test
  python phase6b_gtex_junctions.py --dry-run

Inspect sample attributes before running:
  python phase6b_gtex_junctions.py --list-tissues --sample-attrs <SAMPLE_ATTRS.txt>

Full run:
  python phase6b_gtex_junctions.py ^
    --junction-file <GTEX_JUNCTIONS.gct.gz> ^
    --sample-attrs  <GTEX_SAMPLE_ATTRS.txt>
"""

from __future__ import annotations

import argparse
import array
import csv
import gzip
import json
import math
import re
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Callable, TextIO

PROJECT = Path(__file__).resolve().parent
P2_CACHE = PROJECT / "phase2_output" / "cache"
P2_TX = PROJECT / "phase2_output" / "transcript_reference.csv"
P4_TX = PROJECT / "phase4_output" / "transcript_consequences.csv"
P6_DIR = PROJECT / "phase6_output"
P6_RCE = P6_DIR / "rescue_candidates_enriched.csv"
OUT_DIR = PROJECT / "phase6b_output"

PRIMARY_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}
DEFAULT_TISSUE_GROUPS = (
    "skeletal_muscle=muscle.*skeletal,"
    "heart_lv=heart.*left ventricle,"
    "heart_aa=heart.*atrial appendage"
)

SKIP_EVENT_RE = re.compile(r"^exon\s+(\d+)-(\d+)\s+absent")
R2_EVENT_RE = re.compile(
    r"^alt\s+(?:donor|acceptor)\s+at\s+(\d+);\s*exon\s+(\d+)-(\d+);\s*removed\s+(\d+)-(\d+)$"
)
JXN_ID_RE = re.compile(
    r"^(?:chr)?([0-9]+|[XYM]|MT)[_:]([0-9]+)[_\-:]+([0-9]+)(?:[_:]([+\-12]))?$",
    re.IGNORECASE,
)

STATUS_RANK = {
    "not_in_matrix": 0,
    "trace": 1,
    "observed_low": 2,
    "observed_supported": 3,
}
CAL_MODES = ("intron_1based", "intron_0based_halfopen", "exon_edge")
PLP_CLASSES = {"pathogenic", "likely_pathogenic", "pathogenic_likely_pathogenic"}


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def quantile(sorted_vals: list[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return float("nan")
    if n == 1:
        return sorted_vals[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    return sorted_vals[lo] + (pos - lo) * (sorted_vals[hi] - sorted_vals[lo])


def parse_group_spec(spec: str) -> list[tuple[str, re.Pattern[str]]]:
    out: list[tuple[str, re.Pattern[str]]] = []
    for chunk in spec.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "=" not in chunk:
            sys.exit(f"Invalid tissue group spec {chunk!r}; expected name=regex.")
        name, pat = chunk.split("=", 1)
        name = name.strip()
        if not name or not pat.strip():
            sys.exit(f"Empty group name or regex in {chunk!r}.")
        out.append((name, re.compile(pat.strip(), re.IGNORECASE)))
    return out


def parse_junction_id(raw: str) -> tuple[str, int, int, int | None] | None:
    s = raw.strip().strip('"').strip("'")
    m = JXN_ID_RE.match(s)
    if not m:
        return None
    chrom = m.group(1).upper()
    if chrom == "MT":
        chrom = "M"
    if chrom not in PRIMARY_CHROMS:
        return None
    a = int(m.group(2))
    b = int(m.group(3))
    if a <= 0 or b <= 0 or b < a:
        return None
    st_raw = m.group(4)
    strand: int | None = None
    if st_raw in ("+", "1"):
        strand = 1
    elif st_raw in ("-", "2"):
        strand = -1
    return chrom, a, b, strand


def to_file_coords(is1: int, ie1: int, mode: str) -> tuple[int, int]:
    """Convert 1-based inclusive intron (is1, ie1) to matrix coordinate mode."""
    if mode == "intron_1based":
        return is1, ie1
    if mode == "intron_0based_halfopen":
        return is1 - 1, ie1
    if mode == "exon_edge":
        return is1 - 1, ie1 + 1
    raise ValueError(f"Unknown coord mode: {mode}")


def fmt_num(val: float | None, digits: int = 4) -> str:
    if val is None or math.isnan(val):
        return ""
    return f"{val:.{digits}f}"


def is_compact_l2_row(r: dict) -> bool:
    if int(r.get("level") or 0) != 2:
        return False
    if r.get("near_alt_splice") != "N" or r.get("any_wt_ok") != "Y":
        return False
    pct = r.get("removed_pct_ref_cds") or ""
    if not pct:
        return False
    return float(pct) <= 10.0


# --------------------------------------------------------------------------
# Sample attributes loading
# --------------------------------------------------------------------------

def load_sample_groups(
    attrs_path: Path,
    groups: list[tuple[str, re.Pattern[str]]],
    id_col_override: str | None = None,
    tissue_col_override: str | None = None,
    list_only: bool = False,
) -> tuple[dict[str, set[str]], Counter[str]]:
    if not attrs_path.exists():
        sys.exit(f"Sample attributes file not found: {attrs_path}")
    delim = "," if attrs_path.suffix.lower() == ".csv" else "\t"
    tissue_counts: Counter[str] = Counter()
    group_samples: dict[str, set[str]] = {name: set() for name, _ in groups}
    group_tissues: dict[str, Counter[str]] = {name: Counter() for name, _ in groups}

    with open_text(attrs_path) as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        fields = list(reader.fieldnames or [])
        if not fields:
            sys.exit(f"Sample attributes file has no header: {attrs_path}")

        if id_col_override:
            if id_col_override not in fields:
                sys.exit(f"--sample-id-col {id_col_override!r} not in {fields[:15]}")
            id_col = id_col_override
        else:
            id_col = next(
                (c for c in ("SAMPID", "sample_id", "SampleID", "sampid") if c in fields),
                fields[0],
            )

        if tissue_col_override:
            if tissue_col_override not in fields:
                sys.exit(f"--tissue-col {tissue_col_override!r} not in {fields[:15]}")
            t_col = tissue_col_override
        else:
            t_col = next(
                (c for c in ("SMTSD", "tissue", "tissue_detail", "SMTS") if c in fields),
                "",
            )
            if not t_col:
                sys.exit(
                    f"Could not detect tissue column in {attrs_path}. "
                    f"Pass --tissue-col explicitly. Columns: {fields[:20]}"
                )

        for row in reader:
            sid = (row.get(id_col) or "").strip()
            tname = (row.get(t_col) or "").strip()
            if not sid or not tname:
                continue
            tissue_counts[tname] += 1
            for name, pat in groups:
                if pat.search(tname):
                    group_samples[name].add(sid)
                    group_tissues[name][tname] += 1

    if list_only:
        print(f"Tissues in {attrs_path} (id_col={id_col!r}, tissue_col={t_col!r}):")
        for tname, cnt in sorted(tissue_counts.items()):
            matched = [name for name, pat in groups if pat.search(tname)]
            tag = f"  <-- matches: {','.join(matched)}" if matched else ""
            print(f"  {cnt:5d}  {tname}{tag}")
        return group_samples, tissue_counts

    print(f"Sample attributes loaded (id_col={id_col!r}, tissue_col={t_col!r}):")
    for name, _ in groups:
        tinfo = ", ".join(f"{k}={v}" for k, v in sorted(group_tissues[name].items()))
        print(f"  {name:<16s}: {len(group_samples[name]):5d} samples ({tinfo or 'NO MATCH'})")
    return group_samples, tissue_counts


# --------------------------------------------------------------------------
# Gene cache & Stage 6 event -> intron pair derivation
# --------------------------------------------------------------------------

def load_gene_models(cache_dir: Path, genes_needed: set[str]) -> tuple[dict[str, dict], set[tuple[str, int, int]]]:
    """Load transcript exon structures for needed genes and build calibration introns."""
    models: dict[str, dict] = {}
    cal_introns: set[tuple[str, int, int]] = set()

    for gene in sorted(genes_needed):
        gf = cache_dir / f"{gene}.json"
        if not gf.exists():
            continue
        data = json.loads(gf.read_text(encoding="utf-8"))
        chrom = str(data.get("seq_region_name", "")).upper().removeprefix("CHR")
        if chrom not in PRIMARY_CHROMS:
            continue

        tx_exons: dict[str, list[tuple[int, int]]] = {}
        tx_strand: dict[str, int] = {}
        tx_rank: dict[str, int] = {}
        for tx in data.get("Transcript") or []:
            if tx.get("biotype") != "protein_coding":
                continue
            tid = str(tx.get("id") or "")
            raw_exons = tx.get("Exon") or []
            if not tid or not raw_exons:
                continue
            exons = sorted((int(e["start"]), int(e["end"])) for e in raw_exons)
            tx_exons[tid] = exons
            tx_strand[tid] = int(tx.get("strand", 1))

            mane = tx.get("MANE")
            items = mane if isinstance(mane, list) else ([mane] if mane else [])
            mtypes = {
                x.get("type", "") if isinstance(x, dict) else str(x)
                for x in items
            }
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

            if rank <= 3:
                for i in range(len(exons) - 1):
                    is1 = exons[i][1] + 1
                    ie1 = exons[i + 1][0] - 1
                    if is1 <= ie1:
                        cal_introns.add((chrom, is1, ie1))

        if tx_exons:
            # Index exons to transcripts carrying them for fast competing-junction lookup.
            by_exon: dict[tuple[int, int], list[tuple[str, int]]] = defaultdict(list)
            for tid, exs in tx_exons.items():
                for idx, ex in enumerate(exs):
                    by_exon[ex].append((tid, idx))
            models[gene] = {
                "chrom": chrom,
                "tx_exons": tx_exons,
                "tx_strand": tx_strand,
                "tx_rank": tx_rank,
                "by_exon": by_exon,
            }
    return models, cal_introns


def load_mane_fs_set(p4_path: Path) -> set[tuple[str, str]]:
    if not p4_path.exists():
        print(f"  ! Phase 4 file not found ({p4_path}); is_mane_fs set to 'unknown'.", file=sys.stderr)
        return set()
    out: set[tuple[str, str]] = set()
    with p4_path.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("mane_status") == "MANE_Select" and r.get("consequence_class") == "frameshift":
                out.add((r["variant_key"], r["gene_symbol"]))
    return out


def derive_pairs_for_event(event_def: dict, model: dict) -> list[dict]:
    """Return unique (rescue_intron, competing_introns) pairs for one Stage 6 event."""
    chrom = model["chrom"]
    tx_exons = model["tx_exons"]
    tx_strand = model["tx_strand"]
    tx_rank = model["tx_rank"]
    by_exon = model["by_exon"]

    route = event_def["route"]
    s, e = event_def["exon_s"], event_def["exon_e"]
    sup_tids = sorted(event_def["supporting_tx"])
    comp_candidates = by_exon.get((s, e), [])

    pairs: dict[tuple, dict] = {}

    if route == "exon_skip":
        # Rescue intron S = (prev_e + 1, next_s - 1) bracketing exon [s, e] with zero overlap.
        for tid in sup_tids:
            exs = tx_exons.get(tid)
            if not exs:
                continue
            st = tx_strand[tid]
            for i in range(len(exs) - 1):
                a_e = exs[i][1]
                b_s = exs[i + 1][0]
                if a_e < s and b_s > e:
                    is1, ie1 = a_e + 1, b_s - 1
                    if is1 > ie1:
                        break
                    # Pick best inclusion transcript having [s, e] as an internal exon.
                    best_comp = None
                    best_score = None
                    for ctid, cidx in comp_candidates:
                        cexs = tx_exons[ctid]
                        if cidx == 0 or cidx >= len(cexs) - 1:
                            continue
                        cp_e = cexs[cidx - 1][1]
                        cn_s = cexs[cidx + 1][0]
                        if cp_e + 1 > s - 1 or e + 1 > cn_s - 1:
                            continue
                        n_match = int(cp_e == a_e) + int(cn_s == b_s)
                        score = (-n_match, tx_rank[ctid], -len(cexs), ctid)
                        if best_score is None or score < best_score:
                            best_score = score
                            best_comp = ((chrom, cp_e + 1, s - 1), (chrom, e + 1, cn_s - 1), n_match)

                    if best_comp is not None:
                        inc1, inc2, n_match = best_comp
                        pkey = ((chrom, is1, ie1), inc1, inc2)
                        rec = pairs.setdefault(pkey, {
                            "rescue": (chrom, is1, ie1),
                            "competing": [inc1, inc2],
                            "strand": st,
                            "flank_matched": n_match == 2,
                            "n_flank_matched": n_match,
                            "sup_txs": set(),
                        })
                    else:
                        pkey = ((chrom, is1, ie1), None, None)
                        rec = pairs.setdefault(pkey, {
                            "rescue": (chrom, is1, ie1),
                            "competing": [],
                            "strand": st,
                            "flank_matched": False,
                            "n_flank_matched": 0,
                            "sup_txs": set(),
                        })
                    rec["sup_txs"].add(tid)
                    break

    else:
        side = event_def["side"]
        site = event_def["site"]
        retained = (s, site) if side == "right" else (site, e)
        for tid in sup_tids:
            exs = tx_exons.get(tid)
            if not exs:
                continue
            st = tx_strand[tid]
            try:
                ridx = exs.index(retained)
            except ValueError:
                continue

            if side == "right":
                if ridx >= len(exs) - 1:
                    continue
                next_s = exs[ridx + 1][0]
                is1, ie1 = site + 1, next_s - 1
                if is1 > ie1:
                    continue
                best_comp = None
                best_score = None
                for ctid, cidx in comp_candidates:
                    cexs = tx_exons[ctid]
                    if cidx >= len(cexs) - 1:
                        continue
                    cn_s = cexs[cidx + 1][0]
                    if e + 1 > cn_s - 1:
                        continue
                    matched = int(cn_s == next_s)
                    score = (-matched, tx_rank[ctid], -len(cexs), ctid)
                    if best_score is None or score < best_score:
                        best_score = score
                        best_comp = ((chrom, e + 1, cn_s - 1), bool(matched))
            else:
                if ridx == 0:
                    continue
                prev_e = exs[ridx - 1][1]
                is1, ie1 = prev_e + 1, site - 1
                if is1 > ie1:
                    continue
                best_comp = None
                best_score = None
                for ctid, cidx in comp_candidates:
                    cexs = tx_exons[ctid]
                    if cidx == 0:
                        continue
                    cp_e = cexs[cidx - 1][1]
                    if cp_e + 1 > s - 1:
                        continue
                    matched = int(cp_e == prev_e)
                    score = (-matched, tx_rank[ctid], -len(cexs), ctid)
                    if best_score is None or score < best_score:
                        best_score = score
                        best_comp = ((chrom, cp_e + 1, s - 1), bool(matched))

            if best_comp is not None:
                c_intron, matched = best_comp
                pkey = ((chrom, is1, ie1), c_intron)
                rec = pairs.setdefault(pkey, {
                    "rescue": (chrom, is1, ie1),
                    "competing": [c_intron],
                    "strand": st,
                    "flank_matched": matched,
                    "n_flank_matched": int(matched),
                    "sup_txs": set(),
                })
            else:
                pkey = ((chrom, is1, ie1), None)
                rec = pairs.setdefault(pkey, {
                    "rescue": (chrom, is1, ie1),
                    "competing": [],
                    "strand": st,
                    "flank_matched": False,
                    "n_flank_matched": 0,
                    "sup_txs": set(),
                })
            rec["sup_txs"].add(tid)

    return sorted(pairs.values(), key=lambda p: (p["rescue"], tuple(p["competing"])))


def load_stage6_events(
    rce_path: Path,
    cache_dir: Path,
    p4_path: Path,
    routes_filter: str,
    tier_filter: str,
    genes_filter: set[str] | None,
) -> tuple[dict[str, dict], list[dict], set[tuple[str, int, int]], dict]:
    """Load and deduplicate Stage 6 candidate events and resolve introns."""
    if not rce_path.exists():
        sys.exit(f"Stage 6 enriched CSV not found: {rce_path}. Run phase6_enrich_audit.py first.")

    mane_fs_set = load_mane_fs_set(p4_path) if p4_path else set()
    variant_rows: list[dict] = []
    events: dict[str, dict] = {}
    genes_needed: set[str] = set()
    parse_errors = 0

    with rce_path.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            gene = r["gene_symbol"].strip()
            if genes_filter and gene.upper() not in genes_filter:
                continue
            route = r["route"].strip()
            lvl = int(r["level"])
            if routes_filter == "level2" and lvl != 2:
                continue
            if routes_filter == "exon_skip" and route != "exon_skip":
                continue

            vk = r["variant_key"].strip()
            is_mfs = (vk, gene) in mane_fs_set
            is_compact = is_compact_l2_row(r)
            is_primary_tx = r.get("any_mane") == "Y" or r.get("any_gencode_primary") == "Y"
            is_l2_primary = is_compact and is_primary_tx
            is_skip_gp = (route == "exon_skip" and r.get("any_primary_wt_ok") == "Y")

            if tier_filter == "mane_fs" and not is_mfs:
                continue
            if tier_filter == "primary" and not (is_mfs and (is_l2_primary or is_skip_gp)):
                continue

            ev_str = (r.get("event") or "").strip()
            if route == "exon_skip":
                m = SKIP_EVENT_RE.match(ev_str)
                if not m:
                    parse_errors += 1
                    continue
                s, e = int(m.group(1)), int(m.group(2))
                side, site = "skip", -1
                eid = f"{gene}|exon_skip|{s}-{e}"
            else:
                m = R2_EVENT_RE.match(ev_str)
                if not m:
                    parse_errors += 1
                    continue
                site, s, e, lo, hi = (int(m.group(i)) for i in range(1, 6))
                if not (s <= site <= e and s <= lo <= hi <= e):
                    parse_errors += 1
                    continue
                if lo == site + 1 and hi == e:
                    side = "right"
                elif lo == s and hi == site - 1:
                    side = "left"
                else:
                    parse_errors += 1
                    continue
                eid = f"{gene}|{route}|{s}-{e}|{side}:{site}"

            tids = {t for t in (r.get("supporting_tx") or "").split(";") if t}
            if not tids:
                continue
            genes_needed.add(gene)

            ed = events.setdefault(eid, {
                "event_id": eid,
                "gene_symbol": gene,
                "route": route,
                "exon_s": s,
                "exon_e": e,
                "side": side,
                "site": site,
                "removed_nt": int(r["removed_nt"]),
                "removed_pct_ref_cds": r.get("removed_pct_ref_cds", ""),
                "level": lvl,
                "supporting_tx": set(),
                "variants": set(),
                "mfs_variants": set(),
                "compact_l2_variants": set(),
                "l2_primary_variants": set(),
                "l2_mane_variants": set(),
                "skip_gp_wt_ok_variants": set(),
                "skip_ge50_wt_ok_variants": set(),
                "skip_mane_wt_ok_variants": set(),
                "pairs": [],
            })
            ed["level"] = max(ed["level"], lvl)
            ed["supporting_tx"].update(tids)
            ed["variants"].add(vk)
            if is_mfs:
                ed["mfs_variants"].add(vk)
            if is_compact:
                ed["compact_l2_variants"].add(vk)
            if is_l2_primary:
                ed["l2_primary_variants"].add(vk)
            if is_compact and r.get("any_mane") == "Y":
                ed["l2_mane_variants"].add(vk)
            if is_skip_gp:
                ed["skip_gp_wt_ok_variants"].add(vk)
            if route == "exon_skip" and r.get("any_ge50_wt_ok") == "Y":
                ed["skip_ge50_wt_ok_variants"].add(vk)
            if route == "exon_skip" and r.get("any_mane") == "Y" and r.get("any_wt_ok") == "Y":
                ed["skip_mane_wt_ok_variants"].add(vk)

            variant_rows.append({
                "event_id": eid,
                "gene_symbol": gene,
                "variant_key": vk,
                "route": route,
                "level": lvl,
                "sources": r.get("sources", ""),
                "is_mane_fs": "Y" if is_mfs else "N",
                "is_compact_l2": "Y" if is_compact else "N",
                "is_l2_primary": "Y" if is_l2_primary else "N",
                "is_l2_mane": "Y" if (is_compact and r.get("any_mane") == "Y") else "N",
                "is_skip_gp_wt_ok": "Y" if is_skip_gp else "N",
                "is_skip_ge50_wt_ok": "Y" if (route == "exon_skip" and r.get("any_ge50_wt_ok") == "Y") else "N",
                "is_skip_mane_wt_ok": "Y" if (route == "exon_skip" and r.get("any_mane") == "Y" and r.get("any_wt_ok") == "Y") else "N",
                "removed_nt": r["removed_nt"],
                "removed_pct_ref_cds": r.get("removed_pct_ref_cds", ""),
                "n_supporting_tx": r.get("n_supporting_tx", ""),
            })

    models, cal_introns = load_gene_models(cache_dir, genes_needed)
    no_pair_events = 0
    unique_rescue: set[tuple[str, int, int]] = set()
    unique_comp: set[tuple[str, int, int]] = set()
    kept_events: dict[str, dict] = {}
    for eid, ed in events.items():
        model = models.get(ed["gene_symbol"])
        if model is None:
            no_pair_events += 1
            continue
        pairs = derive_pairs_for_event(ed, model)
        if not pairs:
            no_pair_events += 1
            continue
        ed["pairs"] = pairs
        kept_events[eid] = ed
        for p in pairs:
            unique_rescue.add(p["rescue"])
            unique_comp.update(p["competing"])

    kept_var_rows = [vr for vr in variant_rows if vr["event_id"] in kept_events]
    diag = {
        "parse_errors": parse_errors,
        "no_pair_events": no_pair_events,
        "unique_events": len(kept_events),
        "unique_variant_event_rows": len(kept_var_rows),
        "unique_variants": len({vr["variant_key"] for vr in kept_var_rows}),
        "unique_rescue_introns": len(unique_rescue),
        "unique_competing_introns": len(unique_comp),
        "unique_total_introns": len(unique_rescue | unique_comp),
        "calibration_introns": len(cal_introns),
    }
    return kept_events, kept_var_rows, cal_introns, diag


# --------------------------------------------------------------------------
# GCT / TSV header parsing, coordinate calibration, and streaming load
# --------------------------------------------------------------------------

def open_matrix_header(
    path: Path, all_known_samples: set[str]
) -> tuple[TextIO, list[str], int, str]:
    """Open GCT (#1.2/#1.3) or plain TSV; return (handle, header_cols, data_rows_skip_done, fmt)."""
    fh = open_text(path)
    first = fh.readline()
    if not first:
        fh.close()
        sys.exit(f"Empty junction file: {path}")
    first_s = first.strip()

    if first_s.startswith("#1.3"):
        dims = fh.readline().strip().split("\t")
        if len(dims) < 4:
            fh.close()
            sys.exit(f"Malformed GCT #1.3 dimensions line: {dims}")
        n_col_meta = int(dims[3])
        header = fh.readline().rstrip("\r\n").split("\t")
        for _ in range(n_col_meta):
            fh.readline()
        fmt = "gct_1.3"
    elif first_s.startswith("#1.2"):
        _ = fh.readline()  # n_rows, n_cols
        header = fh.readline().rstrip("\r\n").split("\t")
        fmt = "gct_1.2"
    else:
        header = first.rstrip("\r\n").split("\t")
        fmt = "tsv"

    # Confirm overlap with sample attributes before streaming.
    n_overlap = sum(1 for col in header if col.strip() in all_known_samples)
    if n_overlap == 0:
        fh.close()
        sys.exit(
            f"Zero header columns in {path} matched sample IDs from --sample-attrs.\n"
            f"  Matrix header preview: {header[:8]}\n"
            f"  Sample attr preview  : {sorted(all_known_samples)[:5]}"
        )
    return fh, header, n_overlap, fmt


def calibrate_coord_mode(
    jxn_path: Path,
    all_known_samples: set[str],
    cal_introns: set[tuple[str, int, int]],
    min_hits: int = 20,
    max_lines: int = 300_000,
) -> tuple[str, dict[str, int]]:
    if not cal_introns:
        sys.exit("No canonical introns available for coordinate calibration; pass --coord-mode explicitly.")
    mode_sets = {
        mode: {(c, *to_file_coords(s, e, mode)) for (c, s, e) in cal_introns}
        for mode in CAL_MODES
    }
    hits = {mode: 0 for mode in CAL_MODES}

    fh, _, _, _ = open_matrix_header(jxn_path, all_known_samples)
    scanned = 0
    try:
        for line in fh:
            scanned += 1
            tab = line.find("\t")
            raw_id = line[:tab] if tab != -1 else line.strip()
            parsed = parse_junction_id(raw_id)
            if parsed is not None:
                c, a, b, _ = parsed
                key = (c, a, b)
                for mode in CAL_MODES:
                    if key in mode_sets[mode]:
                        hits[mode] += 1
            if scanned >= 20_000 and scanned % 20_000 == 0:
                ranked = sorted(hits.values(), reverse=True)
                if ranked[0] >= max(min_hits, 200) and ranked[0] >= 20 * max(ranked[1], 1):
                    break
            if scanned >= max_lines:
                break
    finally:
        fh.close()

    ranked_modes = sorted(hits.items(), key=lambda kv: -kv[1])
    best_mode, best_hits = ranked_modes[0]
    second_hits = ranked_modes[1][1]
    if best_hits < min_hits or best_hits < 10 * max(second_hits, 1):
        sys.exit(
            f"Ambiguous or insufficient coordinate calibration ({hits}, scanned={scanned} lines). "
            f"Inspect junction IDs in {jxn_path} and pass --coord-mode explicitly."
        )
    return best_mode, hits


def stream_target_counts(
    jxn_path: Path,
    group_samples: dict[str, set[str]],
    all_target_introns: dict[tuple[str, int, int], set[int]],
    coord_mode: str,
) -> tuple[dict[tuple[str, int, int], array.array], dict[str, list[int]], int, int]:
    """Stream matrix once, storing float32 read counts only for target introns & target samples."""
    all_known = set().union(*group_samples.values()) if group_samples else set()
    fh, header, _, fmt = open_matrix_header(jxn_path, all_known)

    # Deduplicated ordered list of target sample columns across all groups.
    col_map: dict[str, int] = {}
    target_col_indices: list[int] = []
    group_local_idx: dict[str, list[int]] = {g: [] for g in group_samples}

    for col_idx, col_name in enumerate(header):
        sid = col_name.strip()
        if sid not in all_known:
            continue
        if sid not in col_map:
            col_map[sid] = len(target_col_indices)
            target_col_indices.append(col_idx)
        li = col_map[sid]
        for gname, sset in group_samples.items():
            if sid in sset:
                group_local_idx[gname].append(li)

    n_tsamp = len(target_col_indices)
    est_mb = (len(all_target_introns) * n_tsamp * 4) / (1024 * 1024)
    print(
        f"Streaming {jxn_path.name} ({fmt}, mode={coord_mode}, "
        f"{len(all_target_introns)} target introns x {n_tsamp} samples, max ~{est_mb:.1f} MB RAM)..."
    )
    if est_mb > 4096:
        fh.close()
        sys.exit(
            f"Estimated RAM ({est_mb:.0f} MB) exceeds 4 GB safety cap. "
            "Re-run with --routes level2 or --tier primary."
        )

    # Map matrix coordinates -> canonical 1-based inclusive intron key.
    file_to_canon: dict[tuple[str, int, int], tuple[str, int, int]] = {}
    for canon in all_target_introns:
        c, is1, ie1 = canon
        fs, fe = to_file_coords(is1, ie1, coord_mode)
        file_to_canon[(c, fs, fe)] = canon

    counts: dict[tuple[str, int, int], array.array] = {}
    scanned = 0
    matched_rows = 0
    max_col = max(target_col_indices)
    zero_template = array.array("f", [0.0]) * n_tsamp

    try:
        for line in fh:
            scanned += 1
            tab = line.find("\t")
            if tab == -1:
                continue
            parsed = parse_junction_id(line[:tab])
            if parsed is None:
                continue
            c, fa, fb, st = parsed
            canon = file_to_canon.get((c, fa, fb))
            if canon is None:
                continue
            if st is not None and st not in all_target_introns[canon]:
                continue

            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max_col:
                continue
            matched_rows += 1
            arr = counts.get(canon)
            if arr is None:
                arr = array.array("f", zero_template)
                counts[canon] = arr
            for li, ci in enumerate(target_col_indices):
                raw = parts[ci]
                if raw and raw != "0" and raw != "NA":
                    arr[li] += float(raw)

            if scanned % 100_000 == 0:
                print(f"  ...scanned {scanned:,} rows; matched {matched_rows:,} target rows")
    finally:
        fh.close()

    print(f"Finished scanning {scanned:,} rows; {len(counts):,}/{len(all_target_introns):,} target introns present.")
    return counts, group_local_idx, scanned, matched_rows


# --------------------------------------------------------------------------
# Per-tissue quantification
# --------------------------------------------------------------------------

def compute_pair_tissue_metrics(
    pair: dict,
    counts: dict[tuple[str, int, int], array.array],
    sample_indices: list[int],
    min_reads: float,
    min_samples: int,
    min_cov: float,
    min_psi: float,
) -> dict:
    r_arr = counts.get(pair["rescue"])
    n_samp = len(sample_indices)
    if n_samp == 0:
        return {
            "status": "no_samples",
            "total_r": 0.0, "total_c": 0.0,
            "n_ge1": 0, "n_ge_min": 0, "frac_ge_min": float("nan"),
            "median_r": 0.0, "max_r": 0.0,
            "pooled_psi": float("nan"), "median_psi": float("nan"),
            "n_cov": 0, "n_samp_psi_ge_min": 0,
            "comp_present": False,
        }

    comp_keys = pair["competing"]
    comp_arrs = [counts.get(ck) for ck in comp_keys]
    n_comp = len(comp_keys)  # 1 for Route 2, 2 for Route 1 exon_skip, 0 if unmatched
    comp_present = any(ca is not None for ca in comp_arrs)

    if r_arr is None:
        total_c = 0.0
        if n_comp > 0:
            for ca in comp_arrs:
                if ca is not None:
                    total_c += sum(ca[i] for i in sample_indices)
            total_c /= n_comp
        return {
            "status": "not_in_matrix",
            "total_r": 0.0, "total_c": total_c,
            "n_ge1": 0, "n_ge_min": 0, "frac_ge_min": 0.0,
            "median_r": 0.0, "max_r": 0.0,
            "pooled_psi": 0.0 if total_c > 0 else float("nan"),
            "median_psi": 0.0 if total_c >= min_cov else float("nan"),
            "n_cov": sum(
                1 for i in sample_indices
                if (sum(ca[i] for ca in comp_arrs if ca is not None) / n_comp) >= min_cov
            ) if n_comp > 0 else 0,
            "n_samp_psi_ge_min": 0,
            "comp_present": comp_present,
        }

    r_vals: list[float] = []
    psi_vals: list[float] = []
    total_r = 0.0
    total_c = 0.0
    n_ge1 = 0
    n_ge_min = 0
    n_samp_psi = 0
    max_r = 0.0

    for idx in sample_indices:
        rv = r_arr[idx]
        r_vals.append(rv)
        total_r += rv
        if rv >= 1.0:
            n_ge1 += 1
        if rv >= min_reads:
            n_ge_min += 1
        if rv > max_r:
            max_r = rv

        if n_comp > 0:
            cv_sum = 0.0
            for ca in comp_arrs:
                if ca is not None:
                    cv_sum += ca[idx]
            cv = cv_sum / n_comp
            total_c += cv
            denom = rv + cv
            if denom >= min_cov:
                psi = rv / denom
                psi_vals.append(psi)
                if rv >= min_reads and psi >= min_psi:
                    n_samp_psi += 1

    r_vals.sort()
    psi_vals.sort()
    pooled_psi = (total_r / (total_r + total_c)) if (n_comp > 0 and (total_r + total_c) > 0) else float("nan")
    med_psi = quantile(psi_vals, 0.5) if psi_vals else float("nan")

    if total_r <= 0.0:
        status = "not_in_matrix"
    elif n_ge_min < min_samples:
        status = "trace"
    elif not math.isnan(pooled_psi) and pooled_psi >= min_psi:
        status = "observed_supported"
    else:
        status = "observed_low"

    return {
        "status": status,
        "total_r": total_r,
        "total_c": total_c,
        "n_ge1": n_ge1,
        "n_ge_min": n_ge_min,
        "frac_ge_min": n_ge_min / n_samp,
        "median_r": quantile(r_vals, 0.5),
        "max_r": max_r,
        "pooled_psi": pooled_psi,
        "median_psi": med_psi,
        "n_cov": len(psi_vals),
        "n_samp_psi_ge_min": n_samp_psi,
        "comp_present": comp_present,
    }


def evaluate_events(
    events: dict[str, dict],
    counts: dict[tuple[str, int, int], array.array],
    group_local_idx: dict[str, list[int]],
    primary_groups: list[str],
    extra_groups: list[str],
    min_reads: float,
    min_samples: int,
    min_cov: float,
    min_psi: float,
) -> tuple[list[dict], list[dict], dict[str, dict]]:
    """Evaluate all intron pairs per event; pick one consistent best pair across muscle+heart."""
    all_groups = list(primary_groups)
    # Add deduplicated combined heart view when LV + AA are both present.
    heart_union: list[int] = []
    if "heart_lv" in group_local_idx and "heart_aa" in group_local_idx:
        heart_union = sorted(set(group_local_idx["heart_lv"]) | set(group_local_idx["heart_aa"]))
    mh_union = sorted(set().union(*(group_local_idx[g] for g in primary_groups if g in group_local_idx)))

    eval_groups = list(all_groups)
    if heart_union:
        eval_groups.append("heart_combined")
    eval_groups.extend(extra_groups)

    def idx_for(g: str) -> list[int]:
        if g == "heart_combined":
            return heart_union
        return group_local_idx.get(g, [])

    detail_rows: list[dict] = []
    event_rows: list[dict] = []
    event_lookup: dict[str, dict] = {}

    for eid in sorted(events):
        ed = events[eid]
        best_pair = None
        best_key = None
        best_metrics: dict[str, dict] = {}

        for p in ed["pairs"]:
            pm: dict[str, dict] = {}
            for g in eval_groups:
                pm[g] = compute_pair_tissue_metrics(
                    p, counts, idx_for(g), min_reads, min_samples, min_cov, min_psi
                )
            mh_m = compute_pair_tissue_metrics(
                p, counts, mh_union, min_reads, min_samples, min_cov, min_psi
            )
            best_prim_rank = max((STATUS_RANK.get(pm[g]["status"], 0) for g in primary_groups), default=0)
            score = (
                int(p["flank_matched"]),
                best_prim_rank,
                mh_m["n_ge_min"],
                mh_m["total_r"],
                -p["rescue"][1],
                -p["rescue"][2],
            )
            if best_key is None or score > best_key:
                best_key = score
                best_pair = p
                best_metrics = pm

            rc, rs, re_ = p["rescue"]
            comp_str = ";".join(f"{cc}:{cs}-{ce}" for cc, cs, ce in p["competing"])
            drow = {
                "event_id": eid,
                "gene_symbol": ed["gene_symbol"],
                "route": ed["route"],
                "level": ed["level"],
                "rescue_intron": f"{rc}:{rs}-{re_}",
                "competing_introns": comp_str,
                "flank_matched": "Y" if p["flank_matched"] else "N",
                "n_sup_tx_pair": len(p["sup_txs"]),
                "mh_status": mh_m["status"],
                "mh_total_r": f"{mh_m['total_r']:.0f}",
                "mh_n_ge_min": mh_m["n_ge_min"],
                "mh_pooled_psi": fmt_num(mh_m["pooled_psi"]),
            }
            for g in eval_groups:
                gm = pm[g]
                drow[f"{g}_status"] = gm["status"]
                drow[f"{g}_total_r"] = f"{gm['total_r']:.0f}"
                drow[f"{g}_n_ge_min"] = gm["n_ge_min"]
                drow[f"{g}_pooled_psi"] = fmt_num(gm["pooled_psi"])
            detail_rows.append(drow)

        assert best_pair is not None
        rc, rs, re_ = best_pair["rescue"]
        comp_str = ";".join(f"{cc}:{cs}-{ce}" for cc, cs, ce in best_pair["competing"])
        best_prim_status = max(
            (best_metrics[g]["status"] for g in primary_groups),
            key=lambda s: STATUS_RANK.get(s, 0),
        )
        best_extra_status = (
            max(
                (best_metrics[g]["status"] for g in extra_groups),
                key=lambda s: STATUS_RANK.get(s, 0),
            )
            if extra_groups else ""
        )
        erow = {
            "event_id": eid,
            "gene_symbol": ed["gene_symbol"],
            "route": ed["route"],
            "level": ed["level"],
            "removed_nt": ed["removed_nt"],
            "removed_pct_ref_cds": ed["removed_pct_ref_cds"],
            "n_variants": len(ed["variants"]),
            "n_mfs_variants": len(ed["mfs_variants"]),
            "n_compact_l2_variants": len(ed["compact_l2_variants"]),
            "n_l2_primary_variants": len(ed["l2_primary_variants"]),
            "n_l2_mane_variants": len(ed["l2_mane_variants"]),
            "n_skip_gp_wt_ok_variants": len(ed["skip_gp_wt_ok_variants"]),
            "n_skip_ge50_wt_ok_variants": len(ed["skip_ge50_wt_ok_variants"]),
            "n_skip_mane_wt_ok_variants": len(ed["skip_mane_wt_ok_variants"]),
            "best_rescue_intron": f"{rc}:{rs}-{re_}",
            "best_competing_introns": comp_str,
            "flank_matched": "Y" if best_pair["flank_matched"] else "N",
            "n_intron_pairs_checked": len(ed["pairs"]),
            "sample_variants": ";".join(sorted(ed["variants"])[:8]),
            "best_muscle_heart_status": best_prim_status,
        }
        if extra_groups:
            erow["best_extra_status"] = best_extra_status
        for g in eval_groups:
            gm = best_metrics[g]
            erow[f"{g}_status"] = gm["status"]
            erow[f"{g}_total_r"] = f"{gm['total_r']:.0f}"
            erow[f"{g}_total_c_norm"] = f"{gm['total_c']:.1f}"
            erow[f"{g}_n_ge1"] = gm["n_ge1"]
            erow[f"{g}_n_ge_min"] = gm["n_ge_min"]
            erow[f"{g}_frac_ge_min"] = fmt_num(gm["frac_ge_min"])
            erow[f"{g}_median_r"] = fmt_num(gm["median_r"], 1)
            erow[f"{g}_max_r"] = f"{gm['max_r']:.0f}"
            erow[f"{g}_pooled_psi"] = fmt_num(gm["pooled_psi"])
            erow[f"{g}_median_psi"] = fmt_num(gm["median_psi"])
            erow[f"{g}_n_cov"] = gm["n_cov"]
            erow[f"{g}_n_samp_psi_ge_min"] = gm["n_samp_psi_ge_min"]
            erow[f"{g}_comp_present"] = "Y" if gm["comp_present"] else "N"

        event_rows.append(erow)
        event_lookup[eid] = erow

    return event_rows, detail_rows, event_lookup


def write_csv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    cols = fields or list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def build_summary(
    args: argparse.Namespace,
    diag: dict,
    coord_mode: str,
    cal_hits: dict[str, int] | None,
    group_counts: dict[str, int],
    var_out: list[dict],
    event_rows: list[dict],
) -> str:
    # Collapse to unique variants within each tier, taking best_muscle_heart_status.
    def tier_breakdown(label: str, pred: Callable[[dict], bool]) -> str:
        best: dict[str, str] = {}
        for r in var_out:
            if not pred(r):
                continue
            vk = r["variant_key"]
            st = r["best_muscle_heart_status"]
            if vk not in best or STATUS_RANK[st] > STATUS_RANK[best[vk]]:
                best[vk] = st
        n = len(best)
        if n == 0:
            return f"  {label:<38s}: 0 variants"
        c = Counter(best.values())
        return (
            f"  {label:<38s}: {n:6d}  "
            f"supp={c['observed_supported']} ({100*c['observed_supported']/n:4.1f}%)  "
            f"low={c['observed_low']} ({100*c['observed_low']/n:4.1f}%)  "
            f"trace={c['trace']} ({100*c['trace']/n:4.1f}%)  "
            f"absent={c['not_in_matrix']} ({100*c['not_in_matrix']/n:4.1f}%)"
        )

    lines = [
        "Stage 6b summary - GTEx junction-read validation",
        "================================================",
        f"Junction matrix             : {args.junction_file}",
        f"Sample attributes           : {args.sample_attrs}",
        f"Coordinate mode             : {coord_mode} (cal_hits={cal_hits})",
        f"Routes / Tier filters       : routes={args.routes}, tier={args.tier}",
        f"Thresholds                  : min_reads={args.min_reads}, min_samples={args.min_samples}, "
        f"min_cov={args.min_cov}, min_psi={args.min_psi}",
        "Sample counts per group     : " + ", ".join(f"{k}={v}" for k, v in group_counts.items()),
        "",
        f"Unique events validated     : {diag['unique_events']}",
        f"Unique variants evaluated   : {diag['unique_variants']}",
        f"Event parse errors          : {diag['parse_errors']}",
        f"Events lacking valid intron : {diag['no_pair_events']}",
        f"Target introns queried      : {diag['unique_total_introns']} "
        f"(rescue={diag['unique_rescue_introns']}, competing={diag['unique_competing_introns']})",
        "",
        "Unique-variant muscle/heart status by Stage 6 tier:",
        "  (supp = >=min_samples with >=min_reads AND pooled bypass_fraction >= min_psi)",
        tier_breakdown("MFS L2 MANE_Plus_Clinical", lambda r: r["is_mane_fs"] == "Y" and r["is_l2_mane"] == "Y"),
        tier_breakdown("MFS L2 compact + Primary/MANE", lambda r: r["is_mane_fs"] == "Y" and r["is_l2_primary"] == "Y"),
        tier_breakdown("MFS L2 compact (all)", lambda r: r["is_mane_fs"] == "Y" and r["is_compact_l2"] == "Y"),
        tier_breakdown("MFS L2 raw", lambda r: r["is_mane_fs"] == "Y" and int(r["level"]) == 2),
        tier_breakdown("MFS exon_skip MANE + wt_ok", lambda r: r["is_mane_fs"] == "Y" and r["is_skip_mane_wt_ok"] == "Y"),
        tier_breakdown("MFS exon_skip Primary/MANE + wt_ok", lambda r: r["is_mane_fs"] == "Y" and r["is_skip_gp_wt_ok"] == "Y"),
        tier_breakdown("MFS exon_skip >=50% + wt_ok", lambda r: r["is_mane_fs"] == "Y" and r["is_skip_ge50_wt_ok"] == "Y"),
        tier_breakdown("non-MFS L2 compact + Primary/MANE", lambda r: r["is_mane_fs"] == "N" and r["is_l2_primary"] == "Y"),
        tier_breakdown("non-MFS exon_skip Primary/MANE+wt_ok", lambda r: r["is_mane_fs"] == "N" and r["is_skip_gp_wt_ok"] == "Y"),
        "",
        "Supported MFS L2 compact + Primary/MANE events (observed_supported or observed_low):",
    ]

    prim_evs = [
        e for e in event_rows
        if int(e["n_l2_primary_variants"]) > 0
        and int(e["n_mfs_variants"]) > 0
        and e["best_muscle_heart_status"] in ("observed_supported", "observed_low")
    ]
    prim_evs.sort(key=lambda e: (-STATUS_RANK[e["best_muscle_heart_status"]], -int(e["n_l2_primary_variants"]), e["gene_symbol"]))
    if prim_evs:
        for e in prim_evs[:25]:
            sm = e.get("skeletal_muscle_pooled_psi", "")
            hl = e.get("heart_lv_pooled_psi", "")
            ha = e.get("heart_aa_pooled_psi", "")
            lines.append(
                f"  {e['gene_symbol']:<9s} {e['route']:<12s} rm={e['removed_nt']}nt  "
                f"vars={e['n_l2_primary_variants']:<3} status={e['best_muscle_heart_status']:<18s} "
                f"skm_psi={sm or 'NA':<6s} lv_psi={hl or 'NA':<6s} aa_psi={ha or 'NA':<6s} "
                f"jxn={e['best_rescue_intron']}"
            )
    else:
        lines.append("  (none met observed_low/observed_supported in skeletal muscle or heart)")

    lines.extend([
        "",
        "Caveats:",
        "  - GTEx bulk RNA-seq reflects wild-type steady-state junction usage; absence",
        "    in muscle/heart does not rule out tissue-restricted isoforms (e.g. OTOF in",
        "    inner ear, CNS-only transcripts) or mutant-activated cryptic splicing.",
        "  - Junction counts do not prove that the rescued protein retains essential",
        "    domains; combine supported events with Stage 7 domain retention before",
        "    promoting any candidate to Level 3.",
    ])
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# Built-in self-test (synthetic data, no downloads needed)
# --------------------------------------------------------------------------

def run_self_test() -> None:
    print("Running Stage 6b synthetic self-test...")
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        cache_dir = tmp / "cache"
        cache_dir.mkdir()

        # Plus-strand gene: canonical exons (100-150), (200-290), (400-450)
        # tx_ad shifts donor 290->260 (removed 261-290, 30 nt)
        # tx_sk skips exon 200-290
        (cache_dir / "GPLUS.json").write_text(json.dumps({
            "seq_region_name": "1",
            "Transcript": [
                {"id": "ENST_GP_M", "biotype": "protein_coding", "strand": 1, "MANE": [{"type": "MANE_Select"}],
                 "Exon": [{"start": 100, "end": 150}, {"start": 200, "end": 290}, {"start": 400, "end": 450}]},
                {"id": "ENST_GP_AD", "biotype": "protein_coding", "strand": 1, "gencode_primary": 1,
                 "Exon": [{"start": 100, "end": 150}, {"start": 200, "end": 260}, {"start": 400, "end": 450}]},
                {"id": "ENST_GP_SK", "biotype": "protein_coding", "strand": 1, "gencode_primary": 1,
                 "Exon": [{"start": 100, "end": 150}, {"start": 400, "end": 450}]},
            ],
        }), encoding="utf-8")

        # Minus-strand gene: canonical exons (1000-1050), (1200-1290), (1500-1550)
        # tx_aa shifts right boundary (acceptor on -) 1290->1230 (removed 1231-1290, 60 nt)
        # tx_ad shifts left boundary (donor on -) 1200->1230 (removed 1200-1229, 30 nt)
        (cache_dir / "GMINUS.json").write_text(json.dumps({
            "seq_region_name": "2",
            "Transcript": [
                {"id": "ENST_GM_M", "biotype": "protein_coding", "strand": -1, "MANE": [{"type": "MANE_Select"}],
                 "Exon": [{"start": 1000, "end": 1050}, {"start": 1200, "end": 1290}, {"start": 1500, "end": 1550}]},
                {"id": "ENST_GM_AA", "biotype": "protein_coding", "strand": -1, "gencode_primary": 1,
                 "Exon": [{"start": 1000, "end": 1050}, {"start": 1200, "end": 1230}, {"start": 1500, "end": 1550}]},
                {"id": "ENST_GM_AD", "biotype": "protein_coding", "strand": -1, "gencode_primary": 1,
                 "Exon": [{"start": 1000, "end": 1050}, {"start": 1230, "end": 1290}, {"start": 1500, "end": 1550}]},
            ],
        }), encoding="utf-8")

        rce_path = tmp / "rce.csv"
        with rce_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=[
                "gene_symbol", "variant_key", "route", "event", "supporting_tx",
                "n_supporting_tx", "removed_nt", "removed_pct_ref_cds",
                "near_alt_splice", "level", "sources",
                "any_mane", "any_gencode_primary", "any_wt_ok", "any_ge50_wt_ok", "any_primary_wt_ok",
            ])
            w.writeheader()
            w.writerow({
                "gene_symbol": "GPLUS", "variant_key": "1:270:AG:A", "route": "alt_donor",
                "event": "alt donor at 260; exon 200-290; removed 261-290",
                "supporting_tx": "ENST_GP_AD", "n_supporting_tx": "1", "removed_nt": "30",
                "removed_pct_ref_cds": "5.0", "near_alt_splice": "N", "level": "2", "sources": "gnomad",
                "any_mane": "N", "any_gencode_primary": "Y", "any_wt_ok": "Y", "any_ge50_wt_ok": "Y", "any_primary_wt_ok": "Y",
            })
            w.writerow({
                "gene_symbol": "GPLUS", "variant_key": "1:220:CT:C", "route": "exon_skip",
                "event": "exon 200-290 absent (zero overlap) in 1 spanning tx",
                "supporting_tx": "ENST_GP_SK", "n_supporting_tx": "1", "removed_nt": "91",
                "removed_pct_ref_cds": "15.0", "near_alt_splice": "N", "level": "1", "sources": "clinvar",
                "any_mane": "N", "any_gencode_primary": "Y", "any_wt_ok": "Y", "any_ge50_wt_ok": "Y", "any_primary_wt_ok": "Y",
            })
            w.writerow({
                "gene_symbol": "GMINUS", "variant_key": "2:1250:GA:G", "route": "alt_acceptor",
                "event": "alt acceptor at 1230; exon 1200-1290; removed 1231-1290",
                "supporting_tx": "ENST_GM_AA", "n_supporting_tx": "1", "removed_nt": "60",
                "removed_pct_ref_cds": "8.0", "near_alt_splice": "N", "level": "2", "sources": "clinvar",
                "any_mane": "N", "any_gencode_primary": "Y", "any_wt_ok": "Y", "any_ge50_wt_ok": "Y", "any_primary_wt_ok": "Y",
            })
            w.writerow({
                "gene_symbol": "GMINUS", "variant_key": "2:1210:TC:T", "route": "alt_donor",
                "event": "alt donor at 1230; exon 1200-1290; removed 1200-1229",
                "supporting_tx": "ENST_GM_AD", "n_supporting_tx": "1", "removed_nt": "30",
                "removed_pct_ref_cds": "4.0", "near_alt_splice": "N", "level": "2", "sources": "gnomad",
                "any_mane": "N", "any_gencode_primary": "Y", "any_wt_ok": "Y", "any_ge50_wt_ok": "Y", "any_primary_wt_ok": "Y",
            })

        attrs_path = tmp / "attrs.txt"
        samples = ["M1", "M2", "M3", "M4", "HL1", "HL2", "HL3", "HL4", "HA1", "HA2", "L1", "L2"]
        with attrs_path.open("w", encoding="utf-8") as fh:
            fh.write("SAMPID\tSMTSD\n")
            for s in samples[:4]:
                fh.write(f"{s}\tMuscle - Skeletal\n")
            for s in samples[4:8]:
                fh.write(f"{s}\tHeart - Left Ventricle\n")
            for s in samples[8:10]:
                fh.write(f"{s}\tHeart - Atrial Appendage\n")
            for s in samples[10:]:
                fh.write(f"{s}\tLiver\n")

        base_rows = [
            # (chrom, is1, ie1, values)
            ("1", 151, 199, [100, 100, 100, 100, 50, 50, 50, 50, 20, 20, 10, 10]),   # GPLUS I1
            ("1", 291, 399, [90,  80,  100, 90,  50, 50, 50, 50, 20, 20, 10, 10]),   # GPLUS C / I2
            ("1", 261, 399, [10,  20,  0,   10,  0,  0,  0,  0,  0,  0,  0,  0]),    # GPLUS alt_donor R
            ("1", 151, 399, [10,  10,  0,   0,   1,  0,  0,  0,  0,  0,  0,  0]),    # GPLUS exon_skip S
            ("2", 1051, 1199, [994, 994, 994, 994, 100, 100, 100, 100, 10, 10, 5, 5]), # GMINUS C (left)
            ("2", 1291, 1499, [50, 50, 50, 50, 50, 50, 50, 50, 10, 10, 5, 5]),       # GMINUS canonical right
            ("2", 1051, 1229, [6, 6, 6, 6, 0, 0, 0, 0, 0, 0, 0, 0]),                 # GMINUS alt_donor R (left)
        ]

        groups = parse_group_spec(DEFAULT_TISSUE_GROUPS)
        gsamps, _ = load_sample_groups(attrs_path, groups, list_only=True)
        known = set().union(*gsamps.values())

        for test_mode in ("intron_1based", "intron_0based_halfopen"):
            gct_path = tmp / f"jxn_{test_mode}.gct.gz"
            with gzip.open(gct_path, "wt", encoding="utf-8") as fh:
                fh.write("#1.2\n")
                fh.write(f"{len(base_rows)}\t{len(samples)}\n")
                fh.write("Name\tDescription\t" + "\t".join(samples) + "\n")
                for c, is1, ie1, vals in base_rows:
                    fs, fe = to_file_coords(is1, ie1, test_mode)
                    fh.write(f"chr{c}_{fs}_{fe}\tNA\t" + "\t".join(map(str, vals)) + "\n")

            events, _, cal_introns, diag = load_stage6_events(
                rce_path, cache_dir, Path("__nonexistent_p4__"), "all", "all", None
            )
            assert diag["parse_errors"] == 0, diag
            assert diag["unique_events"] == 4, diag
            detected, hits = calibrate_coord_mode(gct_path, known, cal_introns, min_hits=3)
            assert detected == test_mode, (test_mode, detected, hits)

            wanted: dict[tuple[str, int, int], set[int]] = defaultdict(set)
            for ed in events.values():
                for p in ed["pairs"]:
                    wanted[p["rescue"]].add(p["strand"])
                    for ck in p["competing"]:
                        wanted[ck].add(p["strand"])
            counts, g_idx, _, _ = stream_target_counts(gct_path, gsamps, wanted, detected)
            _, _, ev_map = evaluate_events(
                events, counts, g_idx, ["skeletal_muscle", "heart_lv", "heart_aa"], [],
                min_reads=5, min_samples=2, min_cov=10, min_psi=0.05,
            )

            ad_gp = ev_map["GPLUS|alt_donor|200-290|right:260"]
            assert ad_gp["skeletal_muscle_status"] == "observed_supported", ad_gp
            assert abs(float(ad_gp["skeletal_muscle_pooled_psi"]) - 0.1000) < 1e-4, ad_gp
            assert abs(float(ad_gp["skeletal_muscle_median_psi"]) - 0.1000) < 1e-4, ad_gp

            sk_gp = ev_map["GPLUS|exon_skip|200-290"]
            assert sk_gp["skeletal_muscle_status"] == "observed_supported", sk_gp
            assert abs(float(sk_gp["skeletal_muscle_pooled_psi"]) - (20.0 / 380.0)) < 1e-4, sk_gp
            assert sk_gp["heart_lv_status"] == "trace", sk_gp

            aa_gm = ev_map["GMINUS|alt_acceptor|1200-1290|right:1230"]
            assert aa_gm["skeletal_muscle_status"] == "not_in_matrix", aa_gm

            ad_gm = ev_map["GMINUS|alt_donor|1200-1290|left:1230"]
            assert ad_gm["skeletal_muscle_status"] == "observed_low", ad_gm
            assert abs(float(ad_gm["skeletal_muscle_pooled_psi"]) - 0.0060) < 1e-4, ad_gm

    print("ALL SELF-TESTS PASSED (both intron_1based and intron_0based_halfopen).")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description="Stage 6b GTEx junction validation")
    ap.add_argument("--junction-file", type=Path, help="Local GTEx junction counts (.gct/.gct.gz/.tsv)")
    ap.add_argument("--sample-attrs", type=Path, help="Local GTEx sample attributes (.txt/.tsv/.csv)")
    ap.add_argument("--routes", choices=["all", "level2", "exon_skip"], default="all")
    ap.add_argument("--tier", choices=["all", "mane_fs", "primary"], default="all")
    ap.add_argument("--genes", help="comma-separated gene filter")
    ap.add_argument("--coord-mode", choices=["auto", *CAL_MODES], default="auto")
    ap.add_argument("--tissue-groups", default=DEFAULT_TISSUE_GROUPS)
    ap.add_argument("--extra-tissues", default="", help='optional e.g. "nerve=nerve.*tibial,brain=brain"')
    ap.add_argument("--sample-id-col", help="override sample ID column in sample attributes")
    ap.add_argument("--tissue-col", help="override tissue name column in sample attributes")
    ap.add_argument("--min-reads", type=float, default=5.0)
    ap.add_argument("--min-samples", type=int, default=2)
    ap.add_argument("--min-cov", type=float, default=10.0)
    ap.add_argument("--min-psi", type=float, default=0.05)
    ap.add_argument("--list-tissues", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    prim_spec = parse_group_spec(args.tissue_groups)
    extra_spec = parse_group_spec(args.extra_tissues)
    all_spec = prim_spec + extra_spec

    if args.list_tissues:
        if not args.sample_attrs:
            sys.exit("--list-tissues requires --sample-attrs")
        load_sample_groups(args.sample_attrs, all_spec, args.sample_id_col, args.tissue_col, list_only=True)
        return

    genes_filter = {g.strip().upper() for g in args.genes.split(",") if g.strip()} if args.genes else None
    print(f"Loading Stage 6 events (routes={args.routes}, tier={args.tier})...")
    events, var_rows, cal_introns, diag = load_stage6_events(
        P6_RCE, P2_CACHE, P4_TX, args.routes, args.tier, genes_filter
    )
    print(
        f"Resolved {diag['unique_events']:,} unique events "
        f"({diag['unique_variants']:,} unique variants; "
        f"{diag['unique_rescue_introns']:,} rescue introns, "
        f"{diag['unique_competing_introns']:,} competing introns; "
        f"parse_errors={diag['parse_errors']}, no_pair={diag['no_pair_events']})."
    )

    if args.dry_run:
        print("Sample resolved events:")
        for eid in ("INPP4A", "OTOF", "DMD", "MYH7", "ADAR"):
            hits = [ed for ed in events.values() if ed["gene_symbol"] == eid]
            for ed in hits[:2]:
                p0 = ed["pairs"][0]
                print(f"  {ed['event_id']} -> rescue={p0['rescue']} comp={p0['competing']} flank={p0['flank_matched']}")
        return

    if not args.junction_file or not args.sample_attrs:
        sys.exit("Pass --junction-file and --sample-attrs (or use --self-test / --dry-run / --list-tissues).")
    if not args.junction_file.exists():
        sys.exit(f"Junction file not found: {args.junction_file}")

    group_samples, _ = load_sample_groups(
        args.sample_attrs, all_spec, args.sample_id_col, args.tissue_col, list_only=False
    )
    prim_names = [n for n, _ in prim_spec if group_samples.get(n)]
    extra_names = [n for n, _ in extra_spec if group_samples.get(n)]
    if not prim_names:
        sys.exit("Zero primary tissue samples matched. Run --list-tissues to check tissue labels.")
    all_known = set().union(*(group_samples[n] for n in prim_names + extra_names))

    cal_hits = None
    if args.coord_mode == "auto":
        coord_mode, cal_hits = calibrate_coord_mode(args.junction_file, all_known, cal_introns)
        print(f"Auto-calibrated coordinate mode: {coord_mode} (hits={cal_hits})")
    else:
        coord_mode = args.coord_mode
        print(f"Using explicit coordinate mode: {coord_mode}")

    wanted_introns: dict[tuple[str, int, int], set[int]] = defaultdict(set)
    for ed in events.values():
        for p in ed["pairs"]:
            wanted_introns[p["rescue"]].add(p["strand"])
            for ck in p["competing"]:
                wanted_introns[ck].add(p["strand"])

    counts, group_local_idx, _, _ = stream_target_counts(
        args.junction_file, group_samples, wanted_introns, coord_mode
    )
    event_rows, detail_rows, event_lookup = evaluate_events(
        events, counts, group_local_idx, prim_names, extra_names,
        args.min_reads, args.min_samples, args.min_cov, args.min_psi,
    )

    # Attach event-level tissue validation back onto every variant row.
    eval_cols = [
        k for k in (event_rows[0].keys() if event_rows else [])
        if k.startswith("best_") or any(k.startswith(g + "_") for g in prim_names + ["heart_combined"] + extra_names)
    ]
    var_out: list[dict] = []
    for vr in var_rows:
        er = event_lookup[vr["event_id"]]
        merged = {**vr, "best_rescue_intron": er["best_rescue_intron"], "flank_matched": er["flank_matched"]}
        for k in eval_cols:
            merged[k] = er[k]
        var_out.append(merged)

    OUT_DIR.mkdir(exist_ok=True)
    write_csv(OUT_DIR / "gtex_event_validation.csv", event_rows)
    write_csv(OUT_DIR / "gtex_variant_validation.csv", var_out)
    write_csv(OUT_DIR / "gtex_junction_details.csv", detail_rows)

    group_counts = {n: len(group_local_idx[n]) for n in prim_names + extra_names}
    if "heart_lv" in group_local_idx and "heart_aa" in group_local_idx:
        group_counts["heart_combined"] = len(set(group_local_idx["heart_lv"]) | set(group_local_idx["heart_aa"]))
    summary = build_summary(args, diag, coord_mode, cal_hits, group_counts, var_out, event_rows)
    (OUT_DIR / "stage6b_summary.txt").write_text(summary, encoding="utf-8")
    print("\n" + summary)
    print(f"Outputs written to: {OUT_DIR}")


if __name__ == "__main__":
    main()