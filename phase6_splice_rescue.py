#!/usr/bin/env python3
"""
Stage 6 - Alternative splicing and candidate rescue analysis
============================================================
Study: "Beyond Gene-Level Variant Annotation: A Comprehensive Transcript-Resolved
Computational Investigation of Frameshift Consequences Across Neuromuscular
Disease Genes"

Two complementary rescue routes:
  Route 1 (exon_skip): affected exon has zero overlap with any exon of at least
      one annotated protein-coding transcript that strictly spans [s, e].
  Route 2 (alt_donor / alt_acceptor): annotated alternative donor or acceptor
      sharing the opposite exon boundary removes ALL affected variant bases.

RESCUE LEVELS (Levels 0-2 computable here; Level 3 requires Stages 6b/7):
  0  no coding bypass event exists
  1  coding bypass event exists (not frame-verified, non-mod3, mismatched flank,
     or touches start/stop codon / partial UTR)
  2  Route 2 event removes all variant bases, removed_nt % 3 == 0, both exons
     share the exact same flanking partner exon (flank_match=Y), AND removed
     segment lies strictly inside CDS (cds_internal, excluding start/stop codons)

Inputs:
  phase3_output/variant_registry.csv
  phase2_output/cache/<GENE>.json

Usage:
  python phase6_splice_rescue.py
  python phase6_splice_rescue.py --genes DMD,TTN

Outputs (./phase6_output/):
  rescue_candidates.csv      one row per (variant, gene, route, event)
  variant_rescue_levels.csv  one row per coding exon-hit variant (levels 0-2)
  gene_rescue_summary.csv    per-gene counts
  stage6_summary.txt         headline numbers and caveats

Requires: Python 3.9+, standard library only.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
P2_CACHE = PROJECT / "phase2_output" / "cache"
P3_REGISTRY = PROJECT / "phase3_output" / "variant_registry.csv"
OUT_DIR = PROJECT / "phase6_output"
PRIMARY_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}


# --------------------------------------------------------------------------
# VCF interval normalization & registry loading
# --------------------------------------------------------------------------

def variant_interval(pos: int, ref: str, alt: str) -> tuple[int, int, bool]:
    """Return (eff_start, eff_end, is_pure_insertion) for left-aligned VCF.

    Prefix-trim FIRST to preserve the VCF left-anchor base on homopolymers:
      - Deletion 100:ATG:A -> (101, 102, False)
      - Deletion 100:AA:A  -> (101, 101, False)
      - Insertion 100:A:AT -> (100, 101, True)   [junction between 100 and 101]
      - SNV/delins 100:AG:CT -> (100, 101, False)
    """
    p = pos
    r = ref.upper()
    a = alt.upper()
    while r and a and r[0] == a[0]:
        r = r[1:]
        a = a[1:]
        p += 1
    while r and a and r[-1] == a[-1]:
        r = r[:-1]
        a = a[:-1]
    if not r and a:
        # Pure insertion between p-1 and p
        return p - 1, p, True
    if r and not a:
        # Pure deletion covering [p, p + len(r) - 1]
        return p, p + len(r) - 1, False
    if r and a:
        # SNV / MNV / delins replacing [p, p + len(r) - 1]
        return p, p + len(r) - 1, False
    # No-op fallback
    return pos, pos, False


def interval_overlaps(a_lo: int, a_hi: int, b_lo: int, b_hi: int, is_ins: bool) -> bool:
    if is_ins:
        return b_lo <= a_lo and a_hi <= b_hi
    return a_lo <= b_hi and a_hi >= b_lo


def interval_contained(a_lo: int, a_hi: int, b_lo: int, b_hi: int) -> bool:
    """True if affected span (or insertion junction [p-1, p]) sits inside [b_lo, b_hi]."""
    return b_lo <= a_lo and a_hi <= b_hi


def load_registry_by_chrom() -> tuple[dict[str, list[dict]], dict[str, list[int]], dict[str, int], int]:
    """Load GRCh38 registry variants indexed & sorted by eff_start per chrom."""
    if not P3_REGISTRY.exists():
        sys.exit(f"Phase 3 registry not found: {P3_REGISTRY}")
    by_chrom: dict[str, list[dict]] = defaultdict(list)
    total = 0
    with P3_REGISTRY.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            asm = (row.get("assembly") or "").strip()
            if asm and asm != "GRCh38":
                continue
            key = (row.get("variant_key") or "").strip()
            parts = key.split(":")
            if len(parts) != 4:
                continue
            chrom = parts[0].upper().removeprefix("CHR")
            if chrom not in PRIMARY_CHROMS or not parts[1].isdigit():
                continue
            pos = int(parts[1])
            ref, alt = parts[2].upper(), parts[3].upper()
            eff_start, eff_end, is_ins = variant_interval(pos, ref, alt)
            by_chrom[chrom].append({
                "key": key,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "eff_start": eff_start,
                "eff_end": eff_end,
                "is_ins": is_ins,
                "sources": row.get("sources", ""),
            })
            total += 1
    if total == 0:
        sys.exit("Registry parsed to zero GRCh38 variants; check variant_key format.")

    starts: dict[str, list[int]] = {}
    max_span: dict[str, int] = {}
    for chrom, vlist in by_chrom.items():
        vlist.sort(key=lambda v: v["eff_start"])
        starts[chrom] = [v["eff_start"] for v in vlist]
        max_span[chrom] = max(v["eff_end"] - v["eff_start"] for v in vlist)
    return by_chrom, starts, max_span, total


# --------------------------------------------------------------------------
# Segment CDS classification
# --------------------------------------------------------------------------

def classify_segment_cds(
    lo: int, hi: int, exon_txs: list[tuple[str, tuple[int, int] | None]]
) -> str:
    """Classify [lo, hi] relative to CDS bounds of transcripts carrying this exon."""
    saw_partial = False
    for _, cds in exon_txs:
        if cds is None:
            continue
        c_lo, c_hi = cds
        if c_lo + 3 <= lo and hi <= c_hi - 3:
            return "cds_internal"
        if lo <= c_hi and hi >= c_lo:
            saw_partial = True
    return "cds_start_stop_or_partial" if saw_partial else "utr_only"


def variant_hits_cds_in_exon(
    v: dict, exon_txs: list[tuple[str, tuple[int, int] | None]]
) -> bool:
    for _, cds in exon_txs:
        if cds is None:
            continue
        if interval_overlaps(v["eff_start"], v["eff_end"], cds[0], cds[1], v["is_ins"]):
            return True
    return False


# --------------------------------------------------------------------------
# Per-gene analysis
# --------------------------------------------------------------------------

def analyse_gene(
    gene: str,
    data: dict,
    by_chrom: dict[str, list[dict]],
    starts: dict[str, list[int]],
    max_span: dict[str, int],
) -> tuple[list[dict], dict, dict[str, dict]]:
    """Analyse one gene's Ensembl cache against overlapping registry variants."""
    counts = {
        "variants_with_exon_hit": 0,
        "variants_with_coding_exon_hit": 0,
        "events": 0,
        "route_exon_skip": 0,
        "route_alt_donor": 0,
        "route_alt_acceptor": 0,
        "utr_only_events_skipped": 0,
        "level0_variants": 0,
        "level1_only_variants": 0,
        "level2_variants": 0,
    }
    candidates: list[dict] = []
    var_levels_local: dict[str, dict] = {}

    chrom = str(data.get("seq_region_name", "")).upper().removeprefix("CHR")
    if chrom not in PRIMARY_CHROMS or chrom not in by_chrom:
        return candidates, counts, var_levels_local

    # Collect protein-coding transcript exon structures and CDS bounds.
    tx_exons: dict[str, list[tuple[int, int]]] = {}
    tx_cds: dict[str, tuple[int, int] | None] = {}
    tx_strand: dict[str, int] = {}
    for tx in data.get("Transcript") or []:
        if tx.get("biotype") != "protein_coding":
            continue
        raw_exons = tx.get("Exon") or []
        exons = sorted((int(e["start"]), int(e["end"])) for e in raw_exons)
        if not exons:
            continue
        tid = str(tx["id"])
        tx_exons[tid] = exons
        tx_strand[tid] = int(tx.get("strand", 1))
        tr = tx.get("Translation") or tx.get("translation") or {}
        if tr.get("start") is not None and tr.get("end") is not None:
            ts, te = int(tr["start"]), int(tr["end"])
            tx_cds[tid] = (min(ts, te), max(ts, te))
        else:
            tx_cds[tid] = None

    if not tx_exons:
        return candidates, counts, var_levels_local

    # Bisect candidate variants overlapping this gene span.
    g_min = min(ex[0] for exs in tx_exons.values() for ex in exs)
    g_max = max(ex[1] for exs in tx_exons.values() for ex in exs)
    c_starts = starts[chrom]
    c_vars = by_chrom[chrom]
    lo_idx = bisect.bisect_left(c_starts, g_min - max_span[chrom])
    hi_idx = bisect.bisect_right(c_starts, g_max)
    local = [
        v for v in c_vars[lo_idx:hi_idx]
        if v["eff_start"] <= g_max and v["eff_end"] >= g_min
    ]
    if not local:
        return candidates, counts, var_levels_local

    # Index exon usage, splice-site flags, and flanking exon coordinates.
    # For genomic-sorted exons 0..n-1:
    #   + strand: left (s) is acceptor (idx>0), right (e) is donor (idx<n-1)
    #   - strand: left (s) is donor (idx>0),    right (e) is acceptor (idx<n-1)
    exon_txs: dict[tuple[int, int], list[tuple[str, tuple[int, int] | None]]] = defaultdict(list)
    # right_by_left[s][e] = list of (tid, right_is_splice, next_exon_start_or_None)
    right_by_left: dict[int, dict[int, list[tuple[str, bool, int | None]]]] = defaultdict(lambda: defaultdict(list))
    # left_by_right[e][s] = list of (tid, left_is_splice, prev_exon_end_or_None)
    left_by_right: dict[int, dict[int, list[tuple[str, bool, int | None]]]] = defaultdict(lambda: defaultdict(list))
    tx_bounds: dict[str, tuple[int, int]] = {}

    for tid, exs in tx_exons.items():
        n = len(exs)
        tx_bounds[tid] = (exs[0][0], exs[-1][1])
        cds = tx_cds[tid]
        for idx, (s, e) in enumerate(exs):
            exon_txs[(s, e)].append((tid, cds))
            next_start = exs[idx + 1][0] if idx < n - 1 else None
            prev_end = exs[idx - 1][1] if idx > 0 else None
            right_by_left[s][e].append((tid, idx < n - 1, next_start))
            left_by_right[e][s].append((tid, idx > 0, prev_end))

    # Dominant strand for this gene (checked per exon's transcripts below).
    exon_strand: dict[tuple[int, int], int] = {
        ex: tx_strand[tlist[0][0]] for ex, tlist in exon_txs.items()
    }

    # Route 1: TRUE exon skipping = zero exon overlap with [s, e] in strictly spanning tx.
    skip_map: dict[tuple[int, int], list[str]] = {}
    for (s, e) in exon_txs:
        skippers: list[str] = []
        for tid, exs in tx_exons.items():
            t_min, t_max = tx_bounds[tid]
            if not (t_min < s and e < t_max):
                continue
            if all(ue < s or us > e for us, ue in exs):
                skippers.append(tid)
        if skippers:
            skip_map[(s, e)] = sorted(skippers)

    # Index exons by start coordinate for fast variant->exon lookup.
    sorted_exons = sorted(exon_txs.keys())

    for v in local:
        es, ee, is_ins = v["eff_start"], v["eff_end"], v["is_ins"]
        hit_exons = [
            (s, e) for (s, e) in sorted_exons
            if s <= ee and e >= es and interval_overlaps(es, ee, s, e, is_ins)
        ]
        if not hit_exons:
            continue
        counts["variants_with_exon_hit"] += 1

        coding_hit_exons = [
            ex for ex in hit_exons if variant_hits_cds_in_exon(v, exon_txs[ex])
        ]
        if not coding_hit_exons:
            continue
        counts["variants_with_coding_exon_hit"] += 1

        best = 0
        routes_hit: set[str] = set()

        for (s, e) in coding_hit_exons:
            strand = exon_strand[(s, e)]
            tlist = exon_txs[(s, e)]

            # ---- Route 1: true exon skip ----
            skippers = skip_map.get((s, e), [])
            if skippers:
                seg_cds = classify_segment_cds(s, e, tlist)
                counts["events"] += 1
                counts["route_exon_skip"] += 1
                best = max(best, 1)
                routes_hit.add("exon_skip")
                candidates.append({
                    "gene_symbol": gene,
                    "variant_key": v["key"],
                    "route": "exon_skip",
                    "event": f"exon {s}-{e} absent (zero overlap) in {len(skippers)} spanning tx",
                    "supporting_tx": ";".join(skippers),
                    "n_supporting_tx": len(skippers),
                    "removed_nt": e - s + 1,
                    "flank_match": "NA",
                    "seg_cds_status": seg_cds,
                    "near_alt_splice": "N",
                    "frame_preserved": "unassessed_here",
                    "level": 1,
                    "sources": v["sources"],
                })

            # ---- Route 2a: alternative RIGHT boundary (donor on +, acceptor on -) ----
            orig_right = right_by_left[s][e]
            orig_right_splice = [(tid, ns) for (tid, is_sp, ns) in orig_right if is_sp]
            if orig_right_splice:
                orig_next_starts = {ns for _, ns in orig_right_splice if ns is not None}
                for r_alt, alt_entries in sorted(right_by_left[s].items()):
                    if r_alt >= e:
                        continue
                    alt_splice = [(tid, ns) for (tid, is_sp, ns) in alt_entries if is_sp]
                    if not alt_splice:
                        continue
                    lo, hi = r_alt + 1, e
                    if not interval_contained(es, ee, lo, hi):
                        continue
                    seg_cds = classify_segment_cds(lo, hi, tlist)
                    if seg_cds == "utr_only":
                        counts["utr_only_events_skipped"] += 1
                        continue
                    removed = hi - lo + 1  # == e - r_alt
                    matched_txs = sorted(tid for tid, ns in alt_splice if ns in orig_next_starts)
                    flank_match = "Y" if matched_txs else "N"
                    sup_txs = matched_txs if matched_txs else sorted(tid for tid, _ in alt_splice)
                    near_sp = "Y" if (
                        (is_ins and es <= lo) or (not is_ins and es - lo < 2)
                    ) else "N"
                    if removed % 3 != 0:
                        fp, level = "N", 1
                    elif flank_match == "Y" and seg_cds == "cds_internal":
                        fp, level = "Y", 2
                    elif flank_match == "N":
                        fp, level = "mod3_flank_mismatch", 1
                    else:
                        fp, level = "mod3_non_internal_cds", 1
                    route = "alt_donor" if strand == 1 else "alt_acceptor"
                    counts["events"] += 1
                    counts[f"route_{route}"] += 1
                    best = max(best, level)
                    routes_hit.add(route)
                    candidates.append({
                        "gene_symbol": gene,
                        "variant_key": v["key"],
                        "route": route,
                        "event": f"{route.replace('_', ' ')} at {r_alt}; exon {s}-{e}; removed {lo}-{hi}",
                        "supporting_tx": ";".join(sup_txs),
                        "n_supporting_tx": len(sup_txs),
                        "removed_nt": removed,
                        "flank_match": flank_match,
                        "seg_cds_status": seg_cds,
                        "near_alt_splice": near_sp,
                        "frame_preserved": fp,
                        "level": level,
                        "sources": v["sources"],
                    })

            # ---- Route 2b: alternative LEFT boundary (acceptor on +, donor on -) ----
            orig_left = left_by_right[e][s]
            orig_left_splice = [(tid, pe) for (tid, is_sp, pe) in orig_left if is_sp]
            if orig_left_splice:
                orig_prev_ends = {pe for _, pe in orig_left_splice if pe is not None}
                for l_alt, alt_entries in sorted(left_by_right[e].items()):
                    if l_alt <= s:
                        continue
                    alt_splice = [(tid, pe) for (tid, is_sp, pe) in alt_entries if is_sp]
                    if not alt_splice:
                        continue
                    lo, hi = s, l_alt - 1
                    if not interval_contained(es, ee, lo, hi):
                        continue
                    seg_cds = classify_segment_cds(lo, hi, tlist)
                    if seg_cds == "utr_only":
                        counts["utr_only_events_skipped"] += 1
                        continue
                    removed = hi - lo + 1  # == l_alt - s
                    matched_txs = sorted(tid for tid, pe in alt_splice if pe in orig_prev_ends)
                    flank_match = "Y" if matched_txs else "N"
                    sup_txs = matched_txs if matched_txs else sorted(tid for tid, _ in alt_splice)
                    near_sp = "Y" if (
                        (is_ins and ee >= hi) or (not is_ins and hi - ee < 2)
                    ) else "N"
                    if removed % 3 != 0:
                        fp, level = "N", 1
                    elif flank_match == "Y" and seg_cds == "cds_internal":
                        fp, level = "Y", 2
                    elif flank_match == "N":
                        fp, level = "mod3_flank_mismatch", 1
                    else:
                        fp, level = "mod3_non_internal_cds", 1
                    route = "alt_acceptor" if strand == 1 else "alt_donor"
                    counts["events"] += 1
                    counts[f"route_{route}"] += 1
                    best = max(best, level)
                    routes_hit.add(route)
                    candidates.append({
                        "gene_symbol": gene,
                        "variant_key": v["key"],
                        "route": route,
                        "event": f"{route.replace('_', ' ')} at {l_alt}; exon {s}-{e}; removed {lo}-{hi}",
                        "supporting_tx": ";".join(sup_txs),
                        "n_supporting_tx": len(sup_txs),
                        "removed_nt": removed,
                        "flank_match": flank_match,
                        "seg_cds_status": seg_cds,
                        "near_alt_splice": near_sp,
                        "frame_preserved": fp,
                        "level": level,
                        "sources": v["sources"],
                    })

        if best == 0:
            counts["level0_variants"] += 1
        elif best == 1:
            counts["level1_only_variants"] += 1
        else:
            counts["level2_variants"] += 1
        var_levels_local[v["key"]] = {
            "best_level": best,
            "routes": routes_hit,
            "gene": gene,
            "sources": v["sources"],
        }

    return candidates, counts, var_levels_local


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", help="comma-separated gene symbols (default: all cached genes)")
    args = ap.parse_args()
    OUT_DIR.mkdir(exist_ok=True)

    if not P2_CACHE.exists() or not any(P2_CACHE.iterdir()):
        sys.exit(f"Phase 2 cache not found or empty: {P2_CACHE}")

    by_chrom, starts, max_span, total_registry = load_registry_by_chrom()
    gene_filter = (
        {g.strip().upper() for g in args.genes.split(",") if g.strip()}
        if args.genes else None
    )

    all_candidates: list[dict] = []
    gene_rows: list[dict] = []
    variant_best: dict[str, dict] = {}
    totals = {
        "genes": 0,
        "gene_errors": 0,
        "variants_with_exon_hit": 0,
        "variants_with_coding_exon_hit": 0,
        "events": 0,
        "route_exon_skip": 0,
        "route_alt_donor": 0,
        "route_alt_acceptor": 0,
        "utr_only_events_skipped": 0,
    }

    for gf in sorted(P2_CACHE.glob("*.json")):
        gene = gf.stem
        if gene_filter and gene.upper() not in gene_filter:
            continue
        try:
            data = json.loads(gf.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError) as exc:
            totals["gene_errors"] += 1
            print(f"  ! unreadable cache for {gene}: {exc}; skipped", file=sys.stderr)
            continue
        try:
            cands, counts, vlocal = analyse_gene(gene, data, by_chrom, starts, max_span)
        except Exception as exc:  # noqa: BLE001
            totals["gene_errors"] += 1
            print(f"  ! analysis failed for {gene}: {exc}; skipped", file=sys.stderr)
            continue
        if counts["variants_with_exon_hit"] == 0:
            continue
        totals["genes"] += 1
        for k in totals:
            if k not in ("genes", "gene_errors"):
                totals[k] += counts.get(k, 0)
        gene_rows.append({"gene_symbol": gene, **counts})
        all_candidates.extend(cands)
        for vkey, info in vlocal.items():
            b = variant_best.setdefault(
                vkey,
                {"best_level": 0, "routes": set(), "genes": set(), "sources": info["sources"]},
            )
            b["best_level"] = max(b["best_level"], info["best_level"])
            b["routes"].update(info["routes"])
            b["genes"].add(info["gene"])

    variant_rows = [
        {
            "variant_key": k,
            "best_level": b["best_level"],
            "routes": ";".join(sorted(b["routes"])),
            "genes": ";".join(sorted(b["genes"])),
            "sources": b["sources"],
        }
        for k, b in sorted(variant_best.items())
    ]

    def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    write_csv(
        OUT_DIR / "rescue_candidates.csv",
        all_candidates,
        [
            "gene_symbol", "variant_key", "route", "event",
            "supporting_tx", "n_supporting_tx", "removed_nt",
            "flank_match", "seg_cds_status", "near_alt_splice",
            "frame_preserved", "level", "sources",
        ],
    )
    write_csv(
        OUT_DIR / "variant_rescue_levels.csv",
        variant_rows,
        ["variant_key", "best_level", "routes", "genes", "sources"],
    )
    if gene_rows:
        write_csv(OUT_DIR / "gene_rescue_summary.csv", gene_rows, list(gene_rows[0].keys()))

    n_vars = len(variant_rows)
    n_l0 = sum(1 for r in variant_rows if r["best_level"] == 0)
    n_l1_only = sum(1 for r in variant_rows if r["best_level"] == 1)
    n_l2 = sum(1 for r in variant_rows if r["best_level"] == 2)
    n_ge1 = n_l1_only + n_l2
    n_l2_clean_sp = len({
        c["variant_key"] for c in all_candidates
        if c["level"] == 2 and c["near_alt_splice"] == "N"
    })

    lines = [
        "Stage 6 summary - candidate rescue analysis",
        "===========================================",
        f"GRCh38 registry variants loaded            : {total_registry}",
        f"Genes analysed                             : {totals['genes']}",
        f"Gene errors / unreadable caches            : {totals['gene_errors']}",
        f"Exon-hit pairs (gene x variant)            : {totals['variants_with_exon_hit']}",
        f"Coding exon-hit pairs (gene x variant)     : {totals['variants_with_coding_exon_hit']}",
        f"Candidate events (variant x gene x event)  : {totals['events']}",
        f"  route: exon_skip (zero-overlap skippers) : {totals['route_exon_skip']}",
        f"  route: alt_donor                         : {totals['route_alt_donor']}",
        f"  route: alt_acceptor                      : {totals['route_alt_acceptor']}",
        f"  UTR-only Route 2 events filtered out     : {totals['utr_only_events_skipped']}",
        "",
        f"Unique coding exon-hit variants (denom)    : {n_vars}",
        f"  Level 0 (no bypass event)                : {n_l0}/{n_vars} ({100 * n_l0 / max(n_vars, 1):.1f}%)",
        f"  Level 1 only (unverified/non-mod3/flank) : {n_l1_only}/{n_vars} ({100 * n_l1_only / max(n_vars, 1):.1f}%)",
        f"  Level 2 (mod3 + flank_match + cds_int)   : {n_l2}/{n_vars} ({100 * n_l2 / max(n_vars, 1):.1f}%)",
        f"  Level >= 1 (any bypass event)            : {n_ge1}/{n_vars} ({100 * n_ge1 / max(n_vars, 1):.1f}%)",
        f"  Level 2 excluding near_alt_splice=Y      : {n_l2_clean_sp}/{n_vars} ({100 * n_l2_clean_sp / max(n_vars, 1):.1f}%)",
        "",
        "Caveats:",
        "  - Level 2 is a CANDIDATE rescue (protocol Stage 6), not proof.",
        "  - near_alt_splice=Y flags events within 2 nt of the alternative splice",
        "    junction (which may disrupt the alt site itself; check in Stage 8).",
        "  - Exon-skip events remain Level 1 ('unassessed_here') until joined",
        "    with Phase 4 skipping-transcript clean-CDS status.",
        "  - Left-aligned VCF intervals are used; homopolymer/repeat deletions",
        "    overlapping an alt boundary carry right-shift placement ambiguity.",
        "  - Annotated Ensembl transcripts only; cryptic sites require Stage 8.",
        "  - Next: Stage 6b GTEx junction support & Stage 7 domain retention.",
    ]
    (OUT_DIR / "stage6_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\n  outputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()