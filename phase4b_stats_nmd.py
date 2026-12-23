#!/usr/bin/env python3
"""
Phase 4b - Headline statistics + Stage 5 NMD matrix  (revised)
==============================================================
Study: "Beyond Gene-Level Variant Annotation: A Comprehensive Transcript-Resolved
Computational Investigation of Frameshift Consequences Across Neuromuscular
Disease Genes"

Streams phase4_output/transcript_consequences.csv one variant x gene group at a time
(memory is O(transcripts per gene), not O(rows)). Rows must be contiguous per
variant x gene; the script checks this and stops if not.

PRE-SPECIFIED DEFINITIONS (do not change after seeing results)

Row accounting. Every row gets exactly ONE primary reason, in this priority order, so the
exclusion table adds up to the number of rows read:
    legacy_unreliable_model   model_reconciliation = cds_tail_extended_* (earlier Phase 4
                              heuristic that was wrong for 5'-shifted models)
    outside_transcript        the transcript does not reach the variant locus
    no_phase2_structure       no exon/translation structure for the transcript
    non_cds:<region>          intron | 5utr | 3utr | boundary (variant not in the CDS here)
    unreconstructable:<why>   ref_mismatch | cds_length_mismatch | other
    wt_translation:<...>      WT CDS does not translate cleanly (missing stop / length differs)
    other_class:<class>       e.g. a CDS-adjacent insertion classed 5utr_exon/3utr_exon
    CLEAN                     region == cds, class in {frameshift, inframe_indel,
                              stop_retained, start_lost, stop_lost}, WT translates cleanly, REF verified

Per-transcript OUTCOME of a variant (only transcripts that reach the locus, i.e. not
outside_transcript and not unknown/unreconstructable):
    fs                clean frameshift
    inframe           clean inframe_indel or stop_retained (protein not truncated)
    start_lost        clean start_lost
    stop_lost         clean stop_lost (native stop destroyed; C-terminal extension, not a truncation)
    exon_absent       variant lies in an intron of that transcript (exon not included)
    utr_exon          variant lies in a 5'/3' UTR exon of that transcript
    boundary          footprint spans an exon/intron or CDS/UTR boundary of that transcript

Discordance (two levels, BOTH reported)
    restricted (CDS-only): >= 2 clean CDS rows and not all the same class. Because a variant's
        net length change is identical on every transcript, this is expected to be ~0 except for
        start_lost / stop_retained; it measures CDS-level consequence only.
    isoform-level: >= 1 clean frameshift and >= 2 transcripts with a known outcome, and at least
        one transcript whose outcome is not 'fs'. This is the transcript-dependence the study
        asks about; outside_transcript rows are NOT counted (a transcript that does not reach the
        locus is not an alternative isoform of it).

Cross-transcript mitigation (candidate only, never "rescue"; needs expression evidence)
    Defined for variants that are a clean frameshift on MANE Select:
    cds_level      another clean CDS row is inframe/stop_retained            (reported)
    start_lost     another clean row is start_lost or stop_lost (NOT mitigation) (reported separately)
    isoform_level  at least one other transcript that reaches the locus has outcome
                   exon_absent, utr_exon, boundary or inframe  -> reported per category

NMD (Stage 5): per clean frameshift row from phase 4. NMD discordance counts only variants with
>= 2 frameshift rows carrying a RESOLVED call (NMD_predicted / NMD_escape); 'unresolved' is
reported separately and never counted as discordant.

Usage:
    python phase4b_stats_nmd.py
    python phase4b_stats_nmd.py --max-rows N     # smoke test

Outputs (./phase4b_output/): headline_stats.txt, variant_clean_summary.csv, nmd_matrix.csv,
nmd_variant_summary.csv, exon_class_distribution.csv, clean_exclusion_counts.txt
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from itertools import groupby
from pathlib import Path

csv.field_size_limit(sys.maxsize)
PROJECT = Path(__file__).resolve().parent
P4 = PROJECT / "phase4_output"
OUT_DIR = PROJECT / "phase4b_output"

CLEAN_CLASSES = {"frameshift", "inframe_indel", "stop_retained", "start_lost", "stop_lost"}
RESOLVED_NMD = {"NMD_predicted", "NMD_escape"}
ISO_CATEGORIES = ("exon_absent", "utr_exon", "boundary", "inframe")

VAR_FIELDS = ["variant_key", "gene_symbol", "group", "n_rows", "n_clean_cds_rows", "n_spanning_known",
              "outcomes", "restricted_discordant", "isoform_discordant", "mane_select_tid",
              "mane_select_class_clean", "mane_select_nmd", "mitigation_cds_level",
              "start_lost_elsewhere", "mitigation_isoform_categories", "n_frameshift_clean",
              "nmd_predictions", "nmd_unresolved_rows", "nmd_discordant_restricted", "exon_class_fs"]
NMD_FIELDS = ["variant_key", "gene_symbol", "transcript_id", "is_mane_select", "nmd_prediction",
              "nmd_reason", "ptc_to_last_junction_nt", "ptc_type", "predicted_altered_protein_length",
              "fraction_native_retained", "predicted_hgvsp"]
NMDV_FIELDS = ["variant_key", "gene_symbol", "n_frameshift_clean", "nmd_predictions",
               "nmd_unresolved_rows", "nmd_discordant_restricted", "mane_select_nmd", "mane_nmd_reason"]


def primary_reason(r: dict) -> str:
    """'' if the row is clean, else its single primary exclusion reason."""
    if (r.get("model_reconciliation", "") or "").startswith("cds_tail_extended"):
        return "legacy_unreliable_model"
    reg = r.get("region", "")
    if reg == "outside_transcript":
        return "outside_transcript"
    if reg == "no_structure":
        return "no_phase2_structure"
    if reg != "cds":
        return f"non_cds:{reg}"
    c = r["consequence_class"]
    if c == "unreconstructable":
        if r.get("ref_check") == "mismatch":
            return "unreconstructable:ref_mismatch"
        return "unreconstructable:" + ("cds_length_mismatch" if "cds_length_mismatch" in r.get("consequence_note", "") else "other")
    wt = r.get("wt_translation_check", "") or ""
    if not wt.startswith("ok"):
        return f"wt_translation:{wt[:24] or 'missing'}"
    if c not in CLEAN_CLASSES:
        return f"other_class:{c}"
    return ""


def outcome(reason: str, cls: str) -> str:
    """Per-transcript outcome ('' = unknown or transcript does not reach the locus)."""
    if not reason:
        return {"frameshift": "fs", "inframe_indel": "inframe", "stop_retained": "inframe",
                "start_lost": "start_lost", "stop_lost": "stop_lost"}[cls]
    return {"non_cds:intron": "exon_absent", "non_cds:5utr": "utr_exon", "non_cds:3utr": "utr_exon",
            "non_cds:boundary": "boundary"}.get(reason, "")


def pct(a: int, b: int) -> str:
    return f"{a}/{b} ({100 * a / b:.1f}%)" if b else f"{a}/0 (n/a)"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-rows", type=int, default=0)
    args = ap.parse_args()
    tx_csv = P4 / "transcript_consequences.csv"
    if not tx_csv.exists():
        sys.exit(f"Phase 4 output not found: {tx_csv}")
    OUT_DIR.mkdir(exist_ok=True)

    excl = Counter()
    H = Counter()
    exon_class_variants = Counter()
    n_rows = n_clean = 0
    seen: set = set()

    def rows_iter(reader):
        nonlocal n_rows
        for row in reader:
            n_rows += 1
            if args.max_rows and n_rows > args.max_rows:
                return
            yield row

    with tx_csv.open(newline="", encoding="utf-8") as fh, \
            (OUT_DIR / "variant_clean_summary.csv").open("w", newline="", encoding="utf-8") as fv, \
            (OUT_DIR / "nmd_matrix.csv").open("w", newline="", encoding="utf-8") as fn, \
            (OUT_DIR / "nmd_variant_summary.csv").open("w", newline="", encoding="utf-8") as fnv:
        reader = csv.DictReader(fh)
        need = {"variant_key", "gene_symbol", "region", "consequence_class", "mane_status"}
        if not need <= set(reader.fieldnames or []):
            sys.exit(f"transcript_consequences.csv is missing columns: {need - set(reader.fieldnames or [])}")
        wv = csv.DictWriter(fv, VAR_FIELDS, extrasaction="ignore"); wv.writeheader()
        wn = csv.DictWriter(fn, NMD_FIELDS, extrasaction="ignore"); wn.writeheader()
        wnv = csv.DictWriter(fnv, NMDV_FIELDS, extrasaction="ignore"); wnv.writeheader()

        for (vkey, gene), grp in groupby(rows_iter(reader), key=lambda r: (r["variant_key"], r["gene_symbol"])):
            if (vkey, gene) in seen:
                sys.exit(f"rows for {vkey} / {gene} are not contiguous; cannot stream safely")
            seen.add((vkey, gene))
            rows = list(grp)
            clean, out = [], Counter()
            for r in rows:
                reason = primary_reason(r)
                o = outcome(reason, r["consequence_class"])
                if o:
                    out[o] += 1
                if reason:
                    excl[reason] += 1
                else:
                    clean.append(r)
            n_clean += len(clean)
            fs = [r for r in clean if r["consequence_class"] == "frameshift"]
            mane = next((r for r in clean if r["mane_status"] == "MANE_Select"), None)
            classes = {r["consequence_class"] for r in clean}
            n_known = sum(out.values())

            restricted = "NA" if len(clean) < 2 else ("Y" if len(classes) > 1 else "N")
            iso = "NA" if not (fs and n_known >= 2) else ("Y" if sum(v for k, v in out.items() if k != "fs") > 0 else "N")
            mane_fs = bool(mane and mane["consequence_class"] == "frameshift")
            mit_cds = start_lost_else = ""
            iso_cats: list[str] = []
            if mane_fs:
                others = [r for r in clean if r["transcript_id"] != mane["transcript_id"]]
                mit_cds = "Y" if any(r["consequence_class"] in ("inframe_indel", "stop_retained") for r in others) else "N"
                start_lost_else = "Y" if any(r["consequence_class"] in ("start_lost", "stop_lost") for r in others) else "N"
                iso_cats = [k for k in ISO_CATEGORIES if out[k] > 0]

            preds = [r["nmd_prediction"] for r in fs if r.get("nmd_prediction") in RESOLVED_NMD]
            n_unres = sum(1 for r in fs if r.get("nmd_prediction") == "unresolved")
            nmd_disc = "NA" if len(preds) < 2 else ("Y" if len(set(preds)) > 1 else "N")
            ec = next((r.get("exon_class", "") for r in fs if r.get("exon_class")), "")

            # ---- headline counters ----
            H["variants"] += 1
            if len(clean) >= 2:
                H["restricted_denom"] += 1
                H["restricted_disc"] += restricted == "Y"
            if iso != "NA":
                H["iso_denom"] += 1
                H["iso_disc"] += iso == "Y"
            if fs:
                H["variants_with_clean_fs"] += 1
                exon_class_variants[ec or "(none)"] += 1
            if mane_fs:
                H["mane_fs"] += 1
                H["mane_fs_mit_cds"] += mit_cds == "Y"
                H["mane_fs_start_lost_elsewhere"] += start_lost_else == "Y"
                H["mane_fs_iso_any"] += bool(iso_cats)
                for k in iso_cats:
                    H["mane_fs_iso_" + k] += 1
                H["mane_nmd_" + (mane["nmd_prediction"] if mane["nmd_prediction"] in RESOLVED_NMD else "unresolved")] += 1
            if nmd_disc != "NA":
                H["nmd_denom"] += 1
                H["nmd_disc"] += nmd_disc == "Y"

            wv.writerow({
                "variant_key": vkey, "gene_symbol": gene, "group": rows[0].get("group", ""),
                "n_rows": len(rows), "n_clean_cds_rows": len(clean), "n_spanning_known": n_known,
                "outcomes": ";".join(f"{k}={v}" for k, v in sorted(out.items())),
                "restricted_discordant": restricted, "isoform_discordant": iso,
                "mane_select_tid": mane["transcript_id"] if mane else "",
                "mane_select_class_clean": mane["consequence_class"] if mane else "",
                "mane_select_nmd": mane["nmd_prediction"] if mane else "",
                "mitigation_cds_level": mit_cds, "start_lost_elsewhere": start_lost_else,
                "mitigation_isoform_categories": ";".join(iso_cats),
                "n_frameshift_clean": len(fs), "nmd_predictions": ";".join(sorted(set(preds))),
                "nmd_unresolved_rows": n_unres, "nmd_discordant_restricted": nmd_disc, "exon_class_fs": ec})
            wnv.writerow({
                "variant_key": vkey, "gene_symbol": gene, "n_frameshift_clean": len(fs),
                "nmd_predictions": ";".join(sorted(set(preds))) or "none", "nmd_unresolved_rows": n_unres,
                "nmd_discordant_restricted": nmd_disc,
                "mane_select_nmd": mane["nmd_prediction"] if mane else "",
                "mane_nmd_reason": mane.get("nmd_reason", "") if mane else ""})
            for r in fs:
                wn.writerow({**r, "is_mane_select": "Y" if r["mane_status"] == "MANE_Select" else "N"})

    # ---- write remaining files ---------------------------------------------------
    with (OUT_DIR / "exon_class_distribution.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(["exon_class", "n_variants_with_clean_frameshift"])
        for k, v in sorted(exon_class_variants.items()):
            w.writerow([k, v])
    excl_lines = [f"{k}\t{v}" for k, v in excl.most_common()]
    excl_lines += [f"CLEAN\t{n_clean}", f"TOTAL_ROWS\t{n_rows}",
                   f"CHECK_sum_equals_total\t{sum(excl.values()) + n_clean == n_rows}"]
    (OUT_DIR / "clean_exclusion_counts.txt").write_text("\n".join(excl_lines) + "\n", encoding="utf-8")

    L = [
        "Phase 4b headline statistics (pre-specified definitions)",
        "========================================================",
        f"Variant x transcript rows read                    : {n_rows}",
        f"Clean CDS rows (analysis subset)                  : {n_clean}",
        f"Variant x gene groups                             : {H['variants']}",
        f"  with >= 1 clean frameshift row                  : {H['variants_with_clean_fs']}",
        f"  with a clean frameshift on MANE Select          : {H['mane_fs']}",
        "",
        "RQ7 / Figure 8: transcript-dependent consequence",
        f"  restricted (CDS-only) discordance               : {pct(H['restricted_disc'], H['restricted_denom'])}",
        "    note: ~0 by construction (net length is identical on every transcript); non-zero only via",
        "    start_lost / stop_retained. Report it as the CDS-level result, NOT as the transcript-dependence figure.",
        f"  isoform-level discordance                       : {pct(H['iso_disc'], H['iso_denom'])}",
        "    (>=1 clean frameshift; >=1 other transcript reaching the locus where it is not a frameshift)",
        "",
        "Candidate cross-transcript mitigation, among variants that are frameshift on MANE Select "
        f"(n={H['mane_fs']})",
        f"  CDS-level (inframe / stop_retained elsewhere)   : {pct(H['mane_fs_mit_cds'], H['mane_fs'])}",
        f"  start/stop_lost elsewhere (not mitigation)       : {pct(H['mane_fs_start_lost_elsewhere'], H['mane_fs'])}",
        f"  isoform-level, any category                     : {pct(H['mane_fs_iso_any'], H['mane_fs'])}",
    ]
    for k in ISO_CATEGORIES:
        L.append(f"      {k:<12} (variants with >= 1 such transcript)  : {pct(H['mane_fs_iso_' + k], H['mane_fs'])}")
    L += [
        "",
        "Stage 5 / NMD",
        f"  NMD-discordant variants (>= 2 resolved fs rows)  : {pct(H['nmd_disc'], H['nmd_denom'])}",
        f"  MANE-fs: NMD_predicted                          : {H['mane_nmd_NMD_predicted']}",
        f"  MANE-fs: NMD_escape                             : {H['mane_nmd_NMD_escape']}",
        f"  MANE-fs: unresolved (no stop found)             : {H['mane_nmd_unresolved']}",
        "",
        "Frameshift variants by exon class (per variant): " + ", ".join(f"{k}={v}" for k, v in sorted(exon_class_variants.items())),
        "",
        "Row accounting (one primary reason per row; adds up to rows read):",
    ]
    L += [f"  {k:<58}{v}" for k, v in excl.most_common()]
    L += [f"  {'CLEAN':<58}{n_clean}", f"  {'TOTAL':<58}{n_rows}"]
    (OUT_DIR / "headline_stats.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\n  outputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()
