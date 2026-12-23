#!/usr/bin/env python3
"""
synthesize_pipeline.py
======================
Unified cross-phase audit, statistical completion, and synthesis script for:
  "Beyond Gene-Level Variant Annotation: A Comprehensive Transcript-Resolved
   Computational Investigation of Frameshift Consequences Across Neuromuscular
   Disease Genes"  (Project Plan 73/142/XIRA3/neuro/P005)

Reads exact repository outputs across:
  phase1_output/  (gene_inventory.csv, curation_todo.csv)
  phase2_output/  (transcript_reference.csv)
  phase3_output/  (variant_registry.csv, clinvar_frameshift.csv,
                   clinvar_unparsed.csv, gnomad_frameshift.csv)
  phase4_output/  (gene_summary.csv, skipped_variants.csv, variant_summary.csv)
  phase4b_output/ (exon_class_distribution.csv, nmd_matrix.csv,
                   nmd_variant_summary.csv, variant_clean_summary.csv)
  phase6_output/  (gene_rescue_summary.csv, rescue_candidates_enriched.csv,
                   variant_rescue_audit.csv, variant_rescue_levels.csv)
  phase6b_output/ (gtex_event_validation.csv, gtex_junction_details.csv,
                   gtex_variant_validation.csv)
  phase7_output/  (protein_domain_impact.csv, stage7_candidates.csv)
  phase8_output/  (optional: any SpliceAI CSV outputs; decoupled S1 branch!)
  phase9_output/  (a4_rescue_by_group.csv, a5_category_table.csv,
                   a6_diversity_correlations.csv)

Design principles (Project Plan 73/142/XIRA3/neuro/P005):
  - Standard library only (runs cleanly on Windows Python 3.14+).
  - Streams large files (e.g., nmd_matrix.csv) to keep memory footprint low.
  - Strictly preserves Stage 8 (SpliceAI / S1) as a decoupled prediction branch;
    never modifies Stage 4 calls and reports GTEx v11 observed usage separately.
  - Accounts for gene-level non-independence via 10,000x gene-cluster bootstrap.
  - Reconciles every numeric delta across phases (A4 MFS_n / codV, A1 token
    combos, Phase 1->4b gene drops incl. SELENON, Stage 7 dropped CDS row).

Usage:
  python synthesize_pipeline.py
  python synthesize_pipeline.py --phase8-dir phase8_output --boot 10000 --seed 42
  python synthesize_pipeline.py --boot 2000   # faster exploratory pass
"""

from __future__ import annotations

import argparse
import collections
import csv
import datetime
import math
import os
import random
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

PRIORITY_GENES = [
    "NTRK1", "DMD", "NEB", "RYR1", "TTN",
    "SELENON", "COL6A1", "COL6A2", "COL6A3", "LMNA",
]

TRUE_SET = {"y", "yes", "true", "1", "t"}
FALSE_SET = {"n", "no", "false", "0", "f"}

STATUS_RANK = {
    "observed_supported": 4,
    "observed_low": 3,
    "trace": 2,
    "not_in_matrix": 1,
    "absent": 1,
    "unobserved": 1,
    "": 0,
}

# ClinVar 2-star+ review statuses (canonical NCBI wording)
TWO_STAR_PLUS_KEYWORDS = (
    "practice guideline",
    "reviewed by expert panel",
    "criteria provided, multiple submitters, no conflicts",
)


def is_true(val: object) -> bool:
    return str(val or "").strip().lower() in TRUE_SET


def is_false(val: object) -> bool:
    return str(val or "").strip().lower() in FALSE_SET


def parse_float(val: object) -> Optional[float]:
    s = str(val or "").strip()
    if not s or s.lower() in {"na", "nan", "none", "null", "."}:
        return None
    try:
        x = float(s)
        return None if math.isnan(x) or math.isinf(x) else x
    except ValueError:
        return None


def parse_int(val: object) -> Optional[int]:
    f = parse_float(val)
    return int(round(f)) if f is not None else None


def norm_gene(val: object) -> str:
    return str(val or "").strip().upper()


def norm_key(val: object) -> str:
    return str(val or "").strip()


def open_csv_reader(path: Path) -> Tuple[object, csv.DictReader]:
    fh = path.open("r", encoding="utf-8-sig", newline="")
    reader = csv.DictReader(fh)
    return fh, reader


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, fieldnames: Sequence[str], rows: Iterable[Dict[str, object]]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
            n += 1
    return n


def pct(num: int, den: int) -> str:
    return f"{100.0 * num / den:.2f}%" if den > 0 else "NA"


def clinvar_star_bucket(review_statuses: str) -> str:
    """Classify ClinVar review_status string into '2star_plus', '0_1star', or 'none_or_na'."""
    s = (review_statuses or "").strip().lower()
    if not s or s in {"na", "none", "."}:
        return "none_or_na"
    for kw in TWO_STAR_PLUS_KEYWORDS:
        if kw in s:
            return "2star_plus"
    return "0_1star"


def clinvar_sig_bucket(sig_str: str) -> str:
    """Collapse multi-value ClinVar significance_classes into ordered primary bucket."""
    s = (sig_str or "").strip().lower()
    if not s or s in {"na", "none", "."}:
        return "non_clinvar"
    tokens = {t.strip() for t in re.split(r"[;|,/]+", s) if t.strip()}
    if any(("pathogenic" in t and "likely" not in t and "conflict" not in t and "benign" not in t) for t in tokens):
        # distinguish pure P/LP vs conflicting
        if any("conflict" in t for t in tokens):
            return "Conflicting"
        return "Pathogenic_LP"
    if any("likely_pathogenic" in t or "likely pathogenic" in t for t in tokens):
        if any("conflict" in t for t in tokens):
            return "Conflicting"
        return "Pathogenic_LP"
    if any("conflict" in t for t in tokens):
        return "Conflicting"
    if any("uncertain" in t or t == "vus" for t in tokens):
        return "VUS"
    if any("benign" in t for t in tokens):
        return "Benign_LB"
    return "Other_ClinVar"


def gene_cluster_bootstrap(
    gene_num_den: Sequence[Tuple[int, int]],
    n_boot: int,
    rng: random.Random,
) -> Tuple[float, float, float]:
    """Return (point_est, ci_lo, ci_hi) using gene-cluster resampling."""
    valid = [(a, b) for a, b in gene_num_den if b > 0]
    tot_n = sum(a for a, _ in valid)
    tot_d = sum(b for _, b in valid)
    if tot_d == 0 or not valid:
        return (float("nan"), float("nan"), float("nan"))
    pt = tot_n / tot_d
    if n_boot <= 0 or len(valid) == 1:
        return (pt, pt, pt)
    k = len(valid)
    nums = [a for a, _ in valid]
    dens = [b for _, b in valid]
    boots: List[float] = []
    # Draw bootstrap indices efficiently
    for _ in range(n_boot):
        bn = 0
        bd = 0
        for idx in rng.choices(range(k), k=k):
            bn += nums[idx]
            bd += dens[idx]
        if bd > 0:
            boots.append(bn / bd)
    boots.sort()
    lo_i = max(0, int(0.025 * (len(boots) - 1)))
    hi_i = min(len(boots) - 1, int(0.975 * (len(boots) - 1)))
    return (pt, boots[lo_i], boots[hi_i])


def fmt_ci(res: Tuple[float, float, float]) -> str:
    pt, lo, hi = res
    if math.isnan(pt):
        return "NA"
    return f"{100*pt:.2f}% ({100*lo:.2f}%–{100*hi:.2f}%)"


def detect_gtex_file(p6b: Path) -> Tuple[Optional[Path], Optional[Path]]:
    ev_candidates = [p6b / "gtex_event_validation.csv", p6b / "junction_event_validation.csv"]
    var_candidates = [p6b / "gtex_variant_validation.csv", p6b / "junction_validation.csv"]
    ev = next((p for p in ev_candidates if p.exists()), None)
    var = next((p for p in var_candidates if p.exists()), None)
    return ev, var


def best_row_gt_rank(a: Dict[str, str], b: Dict[str, str]) -> bool:
    """Return True if row b outranks row a for best GTEx support per (gene, variant)."""
    sa = STATUS_RANK.get((a.get("best_muscle_heart_status") or "").strip().lower(), 0)
    sb = STATUS_RANK.get((b.get("best_muscle_heart_status") or "").strip().lower(), 0)
    if sb != sa:
        return sb > sa
    # tie-break on L2 primary flag, then max total reads across SkM + LV + AA
    pa = 1 if is_true(a.get("is_l2_primary")) else 0
    pb = 1 if is_true(b.get("is_l2_primary")) else 0
    if pb != pa:
        return pb > pa
    ra = sum(parse_int(a.get(k)) or 0 for k in ("skeletal_muscle_total_r", "heart_lv_total_r", "heart_aa_total_r"))
    rb = sum(parse_int(b.get(k)) or 0 for k in ("skeletal_muscle_total_r", "heart_lv_total_r", "heart_aa_total_r"))
    return rb > ra


def load_phase8_optional(p8_dir: Optional[Path]) -> Tuple[List[Path], Dict[Tuple[str, str], Dict[str, object]], Dict[str, Dict[str, object]]]:
    """
    Flexibly load any Phase 8 SpliceAI per-variant CSV(s) without modifying Stage 4.
    Matches by (gene_symbol, variant_key) when gene_symbol exists, else variant_key.
    """
    if not p8_dir or not p8_dir.exists():
        return [], {}, {}
    csvs = sorted(p for p in p8_dir.rglob("*.csv") if "summary" not in p.name.lower())
    by_gv: Dict[Tuple[str, str], Dict[str, object]] = {}
    by_v: Dict[str, Dict[str, object]] = {}
    used: List[Path] = []

    ds_cols_map = {
        "donor_gain": ("DS_DG", "ds_dg"),
        "donor_loss": ("DS_DL", "ds_dl"),
        "acceptor_gain": ("DS_AG", "ds_ag"),
        "acceptor_loss": ("DS_AL", "ds_al"),
    }

    for p in csvs:
        try:
            fh, reader = open_csv_reader(p)
            cols = reader.fieldnames or []
            if not any(c.lower() in ("variant_key", "variant") for c in cols):
                fh.close()
                continue
            has_spliceai = any(
                c.lower() in ("max_delta", "max_ds", "ds_ag", "ds_al", "ds_dg", "ds_dl", "spliceai_max_delta")
                for c in cols
            )
            if not has_spliceai:
                fh.close()
                continue
            used.append(p)
            for r in reader:
                vk = norm_key(r.get("variant_key") or r.get("variant") or "")
                if not vk:
                    continue
                g = norm_gene(r.get("gene_symbol") or r.get("symbol") or r.get("gene") or "")
                # extract scores
                scores: Dict[str, float] = {}
                for label, keys in ds_cols_map.items():
                    for k in keys:
                        if k in r:
                            v = parse_float(r.get(k))
                            if v is not None:
                                scores[label] = v
                                break
                md = None
                for k in ("max_delta", "max_ds", "spliceai_max_delta"):
                    if k in r:
                        md = parse_float(r.get(k))
                        if md is not None:
                            break
                if md is None and scores:
                    md = max(scores.values())
                top_type = (r.get("top_type") or r.get("max_delta_type") or r.get("best_category") or "").strip()
                if not top_type and scores:
                    top_type = max(scores.items(), key=lambda kv: kv[1])[0]

                dp_vals = []
                for dk in ("DP_AG", "DP_AL", "DP_DG", "DP_DL", "dp_ag", "dp_al", "dp_dg", "dp_dl"):
                    if dk in r and (r.get(dk) or "").strip() not in ("", "."):
                        dp_vals.append(f"{dk.upper()}={r[dk].strip()}")
                rec = {
                    "p8_source_file": p.name,
                    "p8_max_delta": md,
                    "p8_top_type": top_type,
                    "p8_ge_02": "Y" if (md is not None and md >= 0.2) else ("N" if md is not None else "NA"),
                    "p8_ge_05": "Y" if (md is not None and md >= 0.5) else ("N" if md is not None else "NA"),
                    "p8_ge_08": "Y" if (md is not None and md >= 0.8) else ("N" if md is not None else "NA"),
                    "p8_dp_info": ";".join(dp_vals),
                    "p8_ds_dg": scores.get("donor_gain", ""),
                    "p8_ds_dl": scores.get("donor_loss", ""),
                    "p8_ds_ag": scores.get("acceptor_gain", ""),
                    "p8_ds_al": scores.get("acceptor_loss", ""),
                }
                if g:
                    prev = by_gv.get((g, vk))
                    prev_md = prev["p8_max_delta"] if prev else None
                    if prev is None or ((md or -1) > (prev_md if prev_md is not None else -1)):
                        by_gv[(g, vk)] = rec
                prev_v = by_v.get(vk)
                prev_vmd = prev_v["p8_max_delta"] if prev_v else None
                if prev_v is None or ((md or -1) > (prev_vmd if prev_vmd is not None else -1)):
                    by_v[vk] = rec
            fh.close()
        except Exception:
            continue
    return used, by_gv, by_v


def main() -> None:
    ap = argparse.ArgumentParser(description="Unified Phase 1-9 audit & synthesis (Project Plan 73/142/XIRA3/neuro/P005)")
    ap.add_argument("--project-dir", type=Path, default=Path("."), help="Root folder containing phase*_output dirs")
    ap.add_argument("--phase8-dir", type=Path, default=None, help="Optional dir with Colab SpliceAI CSV outputs (default: phase8_output)")
    ap.add_argument("--out-dir", type=Path, default=None, help="Output dir (default: <project-dir>/synthesis_output)")
    ap.add_argument("--boot", type=int, default=10000, help="Gene-cluster bootstrap iterations (default: 10000)")
    ap.add_argument("--seed", type=int, default=42, help="RNG seed for bootstrap reproducibility")
    ap.add_argument("--write-master", action="store_true", default=True, help="Write full master_variant_synthesis.csv")
    ap.add_argument("--no-master", dest="write_master", action="store_false", help="Skip writing master_variant_synthesis.csv")
    args = ap.parse_args()

    root = args.project_dir.resolve()
    p1 = root / "phase1_output"
    p2 = root / "phase2_output"
    p3 = root / "phase3_output"
    p4 = root / "phase4_output"
    p4b = root / "phase4b_output"
    p6 = root / "phase6_output"
    p6b = root / "phase6b_output"
    p7 = root / "phase7_output"
    p8 = args.phase8_dir.resolve() if args.phase8_dir else (root / "phase8_output")
    p9 = root / "phase9_output"
    out_dir = args.out_dir.resolve() if args.out_dir else (root / "synthesis_output")
    out_dir.mkdir(parents=True, exist_ok=True)

    rng = random.Random(args.seed)
    report: List[str] = []
    def log(s: str = "") -> None:
        report.append(s)

    log("=" * 78)
    log("UNIFIED PIPELINE SYNTHESIS & AUDIT REPORT (Phases 1-9)")
    log("Project Plan: 73/142/XIRA3/neuro/P005")
    log(f"Generated   : {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    log(f"Root dir    : {root}")
    log(f"Bootstrap   : {args.boot} gene-cluster resamples (seed={args.seed})")
    log("=" * 78)

    # ------------------------------------------------------------------
    # 1. PHASE 1: GENE INVENTORY, GROUPS A/B/C, MECHANISM & CATEGORIES
    # ------------------------------------------------------------------
    inv_rows = read_csv_rows(p1 / "gene_inventory.csv")
    inv_by_gene: Dict[str, Dict[str, str]] = {}
    grp_cnt = collections.Counter()
    mech_cnt = collections.Counter()
    mech_status_cnt = collections.Counter()
    grp_mech_cnt = collections.Counter()
    cat_nonempty_by_grp = collections.Counter()
    inh_nonempty_by_grp = collections.Counter()
    prio_inv_genes: Set[str] = set()

    for r in inv_rows:
        g = norm_gene(r.get("gene_symbol"))
        if not g:
            continue
        inv_by_gene[g] = r
        grp = (r.get("group") or "MISSING").strip() or "MISSING"
        mech = (r.get("mechanism_tag_manual") or "").strip() or "uncurated"
        mstat = (r.get("mechanism_tag_status") or "").strip() or "empty"
        cat = (r.get("disease_category_manual") or "").strip()
        inh = (r.get("inheritance_manual") or "").strip()
        grp_cnt[grp] += 1
        mech_cnt[mech] += 1
        mech_status_cnt[mstat] += 1
        grp_mech_cnt[(grp, mech)] += 1
        if cat:
            cat_nonempty_by_grp[grp] += 1
        if inh:
            inh_nonempty_by_grp[grp] += 1
        if is_true(r.get("is_protocol_priority")):
            prio_inv_genes.add(g)

    log("\n[1] PHASE 1 — GENE INVENTORY & CURATION COMPLETENESS")
    log(f"  gene_inventory.csv rows       : {len(inv_rows)} (unique symbols: {len(inv_by_gene)})")
    log(f"  Groups (A/B/C)                : {dict(sorted(grp_cnt.items()))}")
    log(f"  mechanism_tag_manual          : {dict(mech_cnt.most_common())}")
    log(f"  mechanism_tag_status          : {dict(mech_status_cnt.most_common())}")
    log(f"  group × mechanism_tag_manual  : {dict(sorted(grp_mech_cnt.items()))}")
    log(f"  disease_category_manual filled: {sum(cat_nonempty_by_grp.values())}/{len(inv_by_gene)} "
        f"(by group: {dict(sorted(cat_nonempty_by_grp.items()))})")
    log(f"  inheritance_manual filled     : {sum(inh_nonempty_by_grp.values())}/{len(inv_by_gene)} "
        f"(by group: {dict(sorted(inh_nonempty_by_grp.items()))})")
    log(f"  is_protocol_priority=Y count  : {len(prio_inv_genes)} ({', '.join(sorted(prio_inv_genes))})")

    # ------------------------------------------------------------------
    # 2. PHASE 2: TRANSCRIPT REFERENCE DATABASE
    # ------------------------------------------------------------------
    tx_rows = read_csv_rows(p2 / "transcript_reference.csv")
    tx_count_by_gene = collections.Counter()
    mane_tx_by_gene: Dict[str, str] = {}
    canon_tx_by_gene: Dict[str, str] = {}
    p2_groups: Dict[str, str] = {}
    p2_mane_status_cnt = collections.Counter()
    p2_cds_incomp = 0

    for r in tx_rows:
        g = norm_gene(r.get("gene_symbol"))
        if not g:
            continue
        tx_count_by_gene[g] += 1
        p2_groups.setdefault(g, (r.get("group") or "").strip())
        ms = (r.get("mane_status") or "").strip()
        if ms:
            p2_mane_status_cnt[ms] += 1
            if "select" in ms.lower() and g not in mane_tx_by_gene:
                mane_tx_by_gene[g] = (r.get("transcript_id") or "").strip()
        if is_true(r.get("is_canonical")) and g not in canon_tx_by_gene:
            canon_tx_by_gene[g] = (r.get("transcript_id") or "").strip()
        if is_true(r.get("cds_incomplete")):
            p2_cds_incomp += 1

    p2_genes = set(tx_count_by_gene.keys())
    p2_by_grp = collections.Counter(inv_by_gene.get(g, {}).get("group", p2_groups.get(g, "?")) for g in p2_genes)
    p1_grpA = {g for g, r in inv_by_gene.items() if (r.get("group") or "").strip() == "A"}
    missing_p1A_in_p2 = sorted(p1_grpA - p2_genes)
    log("\n[2] PHASE 2 — TRANSCRIPT REFERENCE DATABASE")
    log(f"  transcript_reference.csv rows : {len(tx_rows)} across {len(p2_genes)} genes")
    log(f"  Phase 2 genes by group        : {dict(sorted(p2_by_grp.items()))}")
    log(f"  Genes with MANE Select        : {len(mane_tx_by_gene)} | canonical fallback: {len(p2_genes - set(mane_tx_by_gene))}")
    log(f"  mane_status counts            : {dict(p2_mane_status_cnt.most_common())}")
    log(f"  cds_incomplete=Y transcripts  : {p2_cds_incomp}")
    log(f"  Group A in P1 missing from P2 : {len(missing_p1A_in_p2)}"
        + (f" (sample: {', '.join(missing_p1A_in_p2[:15])})" if missing_p1A_in_p2 else ""))

    # ------------------------------------------------------------------
    # 3. PHASE 3: VARIANT REGISTRY, CLINVAR & GNOMAD STRATA
    # ------------------------------------------------------------------
    reg_by_vk: Dict[str, Dict[str, str]] = {}
    p3_reg_path = p3 / "variant_registry.csv"
    if p3_reg_path.exists():
        fh, rd = open_csv_reader(p3_reg_path)
        for r in rd:
            vk = norm_key(r.get("variant_key"))
            if vk:
                reg_by_vk[vk] = {
                    "sources": (r.get("sources") or "").strip(),
                    "significance_classes": (r.get("significance_classes") or "").strip(),
                    "review_statuses": (r.get("review_statuses") or "").strip(),
                    "clinvar_ids": (r.get("clinvar_ids") or "").strip(),
                }
        fh.close()

    unparsed_rows = read_csv_rows(p3 / "clinvar_unparsed.csv")
    gnomad_pass_by_vk: Dict[str, str] = {}
    gnomad_af_by_vk: Dict[str, str] = {}
    p3_gn_path = p3 / "gnomad_frameshift.csv"
    if p3_gn_path.exists():
        fh, rd = open_csv_reader(p3_gn_path)
        for r in rd:
            vk = norm_key(r.get("variant_key"))
            if not vk:
                continue
            pa = (r.get("pass_any") or "").strip()
            if vk not in gnomad_pass_by_vk or is_true(pa):
                gnomad_pass_by_vk[vk] = pa
            af = (r.get("af_estimate") or "").strip()
            if vk not in gnomad_af_by_vk and af:
                gnomad_af_by_vk[vk] = af
        fh.close()

    log("\n[3] PHASE 3 — VARIANT REGISTRY & CLINVAR/GNOMAD COVERAGE")
    log(f"  variant_registry.csv unique   : {len(reg_by_vk)}")
    log(f"  clinvar_unparsed.csv rows     : {len(unparsed_rows)}")
    log(f"  gnomad_frameshift unique keys : {len(gnomad_pass_by_vk)}")

    # ------------------------------------------------------------------
    # 4. PHASE 4: GENE SUMMARY, SKIPPED VARIANTS & VARIANT SUMMARY
    # ------------------------------------------------------------------
    p4_gs_rows = read_csv_rows(p4 / "gene_summary.csv")
    p4_gs_by_gene = {norm_gene(r.get("gene_symbol")): r for r in p4_gs_rows if norm_gene(r.get("gene_symbol"))}
    p4_skipped = read_csv_rows(p4 / "skipped_variants.csv")
    skip_reasons = collections.Counter((r.get("reason") or "empty").strip() for r in p4_skipped)

    p4_vs_keys_by_gv: Set[Tuple[str, str]] = set()
    p4_vs_genes: Set[str] = set()
    p4_vs_rows_count = 0
    p4_vs_group_cnt = collections.Counter()
    p4_vs_path = p4 / "variant_summary.csv"
    if p4_vs_path.exists():
        fh, rd = open_csv_reader(p4_vs_path)
        for r in rd:
            p4_vs_rows_count += 1
            g = norm_gene(r.get("gene_symbol"))
            vk = norm_key(r.get("variant_key"))
            if g:
                p4_vs_genes.add(g)
            if g and vk:
                p4_vs_keys_by_gv.add((g, vk))
            p4_vs_group_cnt[(r.get("group") or "").strip()] += 1
        fh.close()

    log("\n[4] PHASE 4 — MAPPING & SKIPPED VARIANTS")
    log(f"  phase4 gene_summary genes     : {len(p4_gs_by_gene)}")
    log(f"  phase4 variant_summary rows   : {p4_vs_rows_count} (unique (g,vk): {len(p4_vs_keys_by_gv)}; genes: {len(p4_vs_genes)})")
    log(f"  phase4 variant_summary groups : {dict(sorted(p4_vs_group_cnt.items()))}")
    log(f"  phase4 skipped_variants rows  : {len(p4_skipped)} | reasons={dict(skip_reasons.most_common())}")

    # ------------------------------------------------------------------
    # 5. PHASE 4b: CLEAN FRAMESHIFTS, A1/A2/A3 RECONCILIATION, RQ2/H2
    # ------------------------------------------------------------------
    p4b_exon_dist = read_csv_rows(p4b / "exon_class_distribution.csv")
    vcs_rows = read_csv_rows(p4b / "variant_clean_summary.csv")
    vcs_by_gv: Dict[Tuple[str, str], Dict[str, str]] = {}
    p4b_genes: Set[str] = set()
    p4b_mfs_genes: Set[str] = set()
    p4b_mfs_keys: Set[Tuple[str, str]] = set()
    p4b_clean_fs_keys: Set[Tuple[str, str]] = set()
    p4b_grp_cnt = collections.Counter()

    # Exact A1 token & combination tallies
    a1_mfs_combo = collections.Counter()
    a1_mfs_tokens = collections.Counter()
    a1_mfs_iso_disc = collections.Counter()
    a1_mfs_rest_disc = collections.Counter()
    a1_mfs_cds_mit = collections.Counter()
    a1_mfs_nmd_disc = collections.Counter()
    a1_mfs_nmd_cls = collections.Counter()
    a1_all_rest_disc = collections.Counter()
    token_49_audit: List[Dict[str, object]] = []

    # RQ2 / H2 constitutive vs. alternative stratification containers
    h2_groups: Dict[str, Dict[str, List[Tuple[int, int]]]] = collections.defaultdict(
        lambda: {
            "iso_disc_all": [],
            "iso_disc_yn": [],
            "rest_disc_all": [],
            "cds_mit": [],
            "nmd_disc": [],
            "nmd_pred": [],
            "has_skip_gp": [],
            "has_l2_comp": [],
            "has_l2_prim": [],
            "has_l3": [],
        }
    )
    h2_counts: Dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    # gene-level accumulators: (exon_cls, gene) -> metric -> [num, den]
    h2_gene_acc: Dict[Tuple[str, str], Dict[str, List[int]]] = collections.defaultdict(
        lambda: collections.defaultdict(lambda: [0, 0])
    )

    # ClinVar Stage 3 sensitivity containers
    cv_sig_acc: Dict[Tuple[str, str], Dict[str, List[int]]] = collections.defaultdict(
        lambda: collections.defaultdict(lambda: [0, 0])
    )
    cv_star_acc: Dict[Tuple[str, str], Dict[str, List[int]]] = collections.defaultdict(
        lambda: collections.defaultdict(lambda: [0, 0])
    )
    cv_sig_cnt = collections.Counter()
    cv_star_cnt = collections.Counter()
    cv_mfs_sig_cnt = collections.Counter()
    cv_mfs_star_cnt = collections.Counter()

    # Load Phase 6 variant_rescue_audit & Phase 6b & Phase 7 early so we can join into H2 + master!
    vra_by_gv: Dict[Tuple[str, str], Dict[str, str]] = {}
    vra_by_vk: Dict[str, Dict[str, str]] = {}
    p6_vra_path = p6 / "variant_rescue_audit.csv"
    if p6_vra_path.exists():
        fh, rd = open_csv_reader(p6_vra_path)
        for r in rd:
            g = norm_gene(r.get("primary_gene"))
            vk = norm_key(r.get("variant_key"))
            if g and vk:
                vra_by_gv[(g, vk)] = r
            if vk and vk not in vra_by_vk:
                vra_by_vk[vk] = r
        fh.close()

    # Phase 6 gene_rescue_summary
    p6_gs_rows = read_csv_rows(p6 / "gene_rescue_summary.csv")
    p6_gs_by_gene = {norm_gene(r.get("gene_symbol")): r for r in p6_gs_rows if norm_gene(r.get("gene_symbol"))}

    # Phase 6b GTEx validation
    p6b_ev_path, p6b_var_path = detect_gtex_file(p6b)
    p6b_best_by_gv: Dict[Tuple[str, str], Dict[str, str]] = {}
    p6b_nevents_by_gv = collections.Counter()
    p6b_l2p_mfs_events: Dict[str, Set[str]] = collections.defaultdict(set)
    p6b_tier_counts: Dict[str, collections.Counter] = collections.defaultdict(collections.Counter)

    if p6b_var_path and p6b_var_path.exists():
        seen_tier_vk: Dict[str, Dict[str, str]] = collections.defaultdict(dict)
        fh, rd = open_csv_reader(p6b_var_path)
        for r in rd:
            g = norm_gene(r.get("gene_symbol"))
            vk = norm_key(r.get("variant_key"))
            if not (g and vk):
                continue
            p6b_nevents_by_gv[(g, vk)] += 1
            if (g, vk) not in p6b_best_by_gv or best_row_gt_rank(p6b_best_by_gv[(g, vk)], r):
                p6b_best_by_gv[(g, vk)] = r

            mfs = is_true(r.get("is_mane_fs"))
            st = (r.get("best_muscle_heart_status") or "").strip().lower() or "empty"
            if is_true(r.get("is_l2_primary")) and mfs:
                p6b_l2p_mfs_events[g].add((r.get("event_id") or "").strip())

            # Track unique-variant best status per tier
            tiers_hit = []
            if (r.get("route") or "").strip().lower() in ("alt_donor", "alt_acceptor"):
                tiers_hit.append(("L2_raw", True))
                if is_true(r.get("is_compact_l2")):
                    tiers_hit.append(("L2_compact", mfs))
                if is_true(r.get("is_l2_primary")):
                    tiers_hit.append(("L2_primary", mfs))
                if is_true(r.get("is_l2_mane")):
                    tiers_hit.append(("L2_mane", mfs))
            if is_true(r.get("is_skip_gp_wt_ok")):
                tiers_hit.append(("skip_gp_wt_ok", mfs))
            if is_true(r.get("is_skip_mane_wt_ok")):
                tiers_hit.append(("skip_mane_wt_ok", mfs))

            for tname, mflag in tiers_hit:
                for label in (f"{tname}|all", f"{tname}|MFS={'Y' if mflag else 'N'}") if tname != "L2_raw" else ("L2_raw|all",):
                    prev_st = seen_tier_vk[label].get(vk)
                    if prev_st is None or STATUS_RANK.get(st, 0) > STATUS_RANK.get(prev_st, 0):
                        seen_tier_vk[label][vk] = st
        fh.close()
        for label, vkmap in seen_tier_vk.items():
            p6b_tier_counts[label] = collections.Counter(vkmap.values())

    # Phase 7 protein domain impact
    p7_rows = read_csv_rows(p7 / "protein_domain_impact.csv")
    p7_cands = read_csv_rows(p7 / "stage7_candidates.csv")
    p7_by_gv: Dict[Tuple[str, str], Dict[str, str]] = {}
    p7_domain_status_cnt = collections.Counter()
    p7_l3_keys: Set[Tuple[str, str]] = set()
    p7_l3_genes = collections.Counter()
    p7_dropped_rows: List[Dict[str, str]] = []

    for r in p7_rows:
        g = norm_gene(r.get("gene_symbol"))
        vk = norm_key(r.get("variant_key"))
        ds = (r.get("domain_status") or "").strip() or "empty"
        p7_domain_status_cnt[ds] += 1
        if "not_entirely_in_ref_cds" in ds.lower():
            p7_dropped_rows.append(r)
        is_l3 = is_true(r.get("level3_candidate"))
        if is_l3 and g and vk:
            p7_l3_keys.add((g, vk))
            p7_l3_genes[g] += 1
        # Keep highest-value row per (g, vk): L3 > intact > truncated > dropped
        if g and vk:
            prev = p7_by_gv.get((g, vk))
            if prev is None or (is_l3 and not is_true(prev.get("level3_candidate"))):
                p7_by_gv[(g, vk)] = r

    # Identify exact L2_prim & MFS=Y rows missing from Phase 7 (or dropped as not_entirely_in_ref_cds)!
    p7_seen_gv = {(norm_gene(r.get("gene_symbol")), norm_key(r.get("variant_key"))) for r in p7_rows}
    l2p_mfs_missing_in_p7: List[Dict[str, str]] = []
    if p6b_var_path and p6b_var_path.exists():
        fh, rd = open_csv_reader(p6b_var_path)
        for r in rd:
            if is_true(r.get("is_l2_primary")) and is_true(r.get("is_mane_fs")):
                g = norm_gene(r.get("gene_symbol"))
                vk = norm_key(r.get("variant_key"))
                if (g, vk) not in p7_seen_gv:
                    l2p_mfs_missing_in_p7.append(r)
        fh.close()

    # Optional Phase 8 (decoupled S1)
    p8_files, p8_by_gv, p8_by_vk = load_phase8_optional(p8)

    # Now iterate phase4b variant_clean_summary to compute all A1/H2/ClinVar reconciliations
    for r in vcs_rows:
        g = norm_gene(r.get("gene_symbol"))
        vk = norm_key(r.get("variant_key"))
        if not (g and vk):
            continue
        vcs_by_gv[(g, vk)] = r
        p4b_genes.add(g)
        p4b_grp_cnt[(r.get("group") or "").strip()] += 1
        n_fs_clean = parse_int(r.get("n_frameshift_clean")) or 0
        if n_fs_clean > 0:
            p4b_clean_fs_keys.add((g, vk))

        rd_val = (r.get("restricted_discordant") or "").strip().upper() or "NA"
        a1_all_rest_disc[rd_val] += 1

        mc = (r.get("mane_select_class_clean") or "").strip().lower()
        is_mfs = ("frameshift" in mc)
        if is_mfs:
            p4b_mfs_genes.add(g)
            p4b_mfs_keys.add((g, vk))
            id_val = (r.get("isoform_discordant") or "").strip().upper() or "NA"
            a1_mfs_iso_disc[id_val] += 1
            a1_mfs_rest_disc[rd_val] += 1
            cm_val = (r.get("mitigation_cds_level") or "").strip() or "empty"
            a1_mfs_cds_mit[cm_val] += 1
            nmd_d = (r.get("nmd_discordant_restricted") or "").strip().upper() or "NA"
            a1_mfs_nmd_disc[nmd_d] += 1
            nmd_c = (r.get("mane_select_nmd") or "").strip() or "empty"
            a1_mfs_nmd_cls[nmd_c] += 1

            raw_cats = (r.get("mitigation_isoform_categories") or "").strip()
            toks = sorted({t.strip() for t in re.split(r"[;|,]+", raw_cats) if t.strip() and t.strip().lower() not in {"none", "na"}})
            combo_key = "+".join(toks) if toks else "NONE"
            a1_mfs_combo[combo_key] += 1
            for t in toks:
                a1_mfs_tokens[t] += 1
            # Catch exact 49-variant mismatch: isoform_discordant == Y with NONE token, or N with token!
            if (id_val == "Y" and not toks) or (id_val != "Y" and toks):
                token_49_audit.append({
                    "gene_symbol": g,
                    "variant_key": vk,
                    "isoform_discordant": id_val,
                    "restricted_discordant": rd_val,
                    "mitigation_cds_level": cm_val,
                    "mitigation_isoform_categories": raw_cats,
                    "outcomes": (r.get("outcomes") or "").strip(),
                    "exon_class_fs": (r.get("exon_class_fs") or "").strip(),
                })

            # RQ2 / H2 stratification on exon_class_fs
            ec = (r.get("exon_class_fs") or "").strip().lower() or "missing"
            if "constitutive" in ec and "alternative" not in ec and "mixed" not in ec:
                ec_bucket = "constitutive"
            elif "alternative" in ec and "constitutive" not in ec and "mixed" not in ec:
                ec_bucket = "alternative"
            elif "mixed" in ec or ("constitutive" in ec and "alternative" in ec):
                ec_bucket = "mixed_both"
            else:
                ec_bucket = f"other:{ec}"

            h2_counts[ec_bucket]["n_mfs"] += 1
            ga = h2_gene_acc[(ec_bucket, g)]
            ga["iso_disc_all"][1] += 1
            if id_val == "Y":
                ga["iso_disc_all"][0] += 1
            if id_val in ("Y", "N"):
                ga["iso_disc_yn"][1] += 1
                if id_val == "Y":
                    ga["iso_disc_yn"][0] += 1
            ga["rest_disc_all"][1] += 1
            if rd_val == "Y":
                ga["rest_disc_all"][0] += 1
            ga["cds_mit"][1] += 1
            if is_true(cm_val) or (cm_val.lower() not in ("n", "no", "false", "0", "none", "na", "empty", "")):
                ga["cds_mit"][0] += 1
            ga["nmd_disc"][1] += 1
            if nmd_d == "Y":
                ga["nmd_disc"][0] += 1
            ga["nmd_pred"][1] += 1
            if "predicted" in nmd_c.lower():
                ga["nmd_pred"][0] += 1

            vra = vra_by_gv.get((g, vk)) or vra_by_vk.get(vk) or {}
            ga["has_skip_gp"][1] += 1
            if is_true(vra.get("skip_gp_wt_ok")):
                ga["has_skip_gp"][0] += 1
            ga["has_l2_comp"][1] += 1
            if is_true(vra.get("l2_compact_wt_ok")):
                ga["has_l2_comp"][0] += 1
            ga["has_l2_prim"][1] += 1
            if is_true(vra.get("l2_compact_primary")):
                ga["has_l2_prim"][0] += 1
            ga["has_l3"][1] += 1
            if (g, vk) in p7_l3_keys:
                ga["has_l3"][0] += 1

            # ClinVar sensitivity strata (MANE-fs)
            reg = reg_by_vk.get(vk, {})
            sig_b = clinvar_sig_bucket(reg.get("significance_classes", ""))
            star_b = clinvar_star_bucket(reg.get("review_statuses", ""))
            cv_mfs_sig_cnt[sig_b] += 1
            cv_mfs_star_cnt[star_b] += 1
            for acc, bkt in ((cv_sig_acc, sig_b), (cv_star_acc, star_b)):
                ca = acc[(bkt, g)]
                ca["iso_disc_all"][1] += 1
                if id_val == "Y":
                    ca["iso_disc_all"][0] += 1
                ca["rest_disc_all"][1] += 1
                if rd_val == "Y":
                    ca["rest_disc_all"][0] += 1
                ca["has_l3"][1] += 1
                if (g, vk) in p7_l3_keys:
                    ca["has_l3"][0] += 1

        reg = reg_by_vk.get(vk, {})
        cv_sig_cnt[clinvar_sig_bucket(reg.get("significance_classes", ""))] += 1
        cv_star_cnt[clinvar_star_bucket(reg.get("review_statuses", ""))] += 1

    log("\n[5] PHASE 4b & PHASE 9 A1 — CLEAN FRAMESHIFTS & RECONCILIATION")
    log(f"  variant_clean_summary rows    : {len(vcs_rows)} (genes: {len(p4b_genes)}; clean_fs>0: {len(p4b_clean_fs_keys)})")
    log(f"  MANE-fs rows (frameshift)     : {len(p4b_mfs_keys)} across {len(p4b_mfs_genes)} genes")
    log(f"  P4 genes missing in P4b       : {sorted(p4_vs_genes - p4b_genes)}")
    log(f"  P4b genes missing in MANE-fs  : {sorted(p4b_genes - p4b_mfs_genes)}")
    log(f"  A1 restricted_disc (all)      : {dict(a1_all_rest_disc)}")
    log(f"  A1 restricted_disc (MANE-fs)  : {dict(a1_mfs_rest_disc)}")
    log(f"  A1 isoform_disc (MANE-fs)     : {dict(a1_mfs_iso_disc)}")
    log(f"  A1 mitigation_cds_level (MFS) : {dict(a1_mfs_cds_mit)}")
    log(f"  A1 nmd_class (MANE-fs)        : {dict(a1_mfs_nmd_cls)}")
    log(f"  A1 nmd_disc_restricted (MFS)  : {dict(a1_mfs_nmd_disc)}")
    log(f"  A1 token combos (top 15)      : {a1_mfs_combo.most_common(15)}")
    log(f"  A1 individual tokens          : {dict(a1_mfs_tokens.most_common())}")
    log(f"  A1 ISO vs TOKEN mismatch rows : {len(token_49_audit)} (explains 34,202 vs 34,153 delta!)")
    if p4b_exon_dist:
        log(f"  exon_class_distribution.csv   : {p4b_exon_dist}")

    # Reconcile Phase 9 A4 (-298 MFS_n & -692 codV) directly from gene sets!
    p9_a4 = read_csv_rows(p9 / "a4_rescue_by_group.csv")
    a4_mfs_sum = sum(parse_int(r.get("mfs_n")) or 0 for r in p9_a4)
    a4_codv_sum = sum(parse_int(r.get("coding_hit_vars")) or 0 for r in p9_a4)
    a4_exonv_sum = sum(parse_int(r.get("exon_hit_vars")) or 0 for r in p9_a4)
    a4_l3_sum = sum(parse_int(r.get("l3")) or 0 for r in p9_a4)

    # Compare MFS_n counts from p4b vs p6 coding_hit_vars vs p9 a4
    p4b_mfs_in_p6_gs = sum(1 for g, _ in p4b_mfs_keys if g in p6_gs_by_gene)
    p4b_mfs_not_in_p6_gs = collections.Counter(g for g, _ in p4b_mfs_keys if g not in p6_gs_by_gene)
    p4b_mfs_not_in_p6_vra = collections.Counter(g for g, vk in p4b_mfs_keys if (g, vk) not in vra_by_gv)
    p4b_mfs_not_in_inv = collections.Counter(g for g, _ in p4b_mfs_keys if g not in inv_by_gene)
    vcs_not_in_p6_vra = len([1 for k in vcs_by_gv if k not in vra_by_gv])

    log("\n[6] EXACT DELTA RECONCILIATION (A4 -298 MFS_n, -692 codV, Stage 7 drop)")
    log(f"  Phase 9 A4 sums               : exonV={a4_exonv_sum}, codV={a4_codv_sum}, MFS_n={a4_mfs_sum}, L3={a4_l3_sum}")
    log(f"  Delta MFS_n (P4b - A4)        : {len(p4b_mfs_keys) - a4_mfs_sum}")
    log(f"  Delta codV  (P4b vcs - A4)    : {len(vcs_rows) - a4_codv_sum}")
    log(f"  P4b MANE-fs NOT in p6 gene_sum: {sum(p4b_mfs_not_in_p6_gs.values())} ({dict(p4b_mfs_not_in_p6_gs.most_common(10))})")
    log(f"  P4b MANE-fs NOT in p6 vra(g,v): {sum(p4b_mfs_not_in_p6_vra.values())} (top genes: {p4b_mfs_not_in_p6_vra.most_common(10)})")
    log(f"  P4b MANE-fs NOT in p1 inv     : {sum(p4b_mfs_not_in_inv.values())} ({dict(p4b_mfs_not_in_inv.most_common(10))})")
    log(f"  P4b vcs NOT in p6 vra(g,vk)   : {vcs_not_in_p6_vra}")
    log(f"  Stage 7 rows={len(p7_rows)} | cands={len(p7_cands)} | domain_status={dict(p7_domain_status_cnt)}")
    log(f"  Stage 7 not_entirely_in_ref   : {len(p7_dropped_rows)} in CSV / {len(l2p_mfs_missing_in_p7)} pre-write missing "
        f"({[(r.get('gene_symbol'), r.get('variant_key'), r.get('event')) for r in p7_dropped_rows]})")
    log(f"  L2_prim & MFS=Y absent in P7  : {len(l2p_mfs_missing_in_p7)} "
        f"({[(r.get('gene_symbol'), r.get('variant_key'), r.get('event_id')) for r in l2p_mfs_missing_in_p7[:10]]})")
    log(f"  Stage 7 L3 unique (g,vk)={len(p7_l3_keys)} | genes={dict(p7_l3_genes.most_common())}")

    # ------------------------------------------------------------------
    # 7. RQ2 / H2: CONSTITUTIVE VS ALTERNATIVE (CLUSTER BOOTSTRAP)
    # ------------------------------------------------------------------
    log("\n[7] RQ2 / H2 — CONSTITUTIVE VS. ALTERNATIVE EXONS (MANE-fs, CLUSTER BOOTSTRAP)")
    h2_out_rows: List[Dict[str, object]] = []
    buckets_seen = sorted({ec for ec, _ in h2_gene_acc.keys()})
    for bkt in buckets_seen:
        def bstat(metric: str) -> Tuple[int, int, Tuple[float, float, float]]:
            pairs = [(v[metric][0], v[metric][1]) for (ec, _), v in h2_gene_acc.items() if ec == bkt and v[metric][1] > 0]
            return sum(a for a, _ in pairs), sum(b for _, b in pairs), gene_cluster_bootstrap(pairs, args.boot, rng)

        iso_n, iso_d, iso_ci = bstat("iso_disc_all")
        isoy_n, isoy_d, isoy_ci = bstat("iso_disc_yn")
        rst_n, rst_d, rst_ci = bstat("rest_disc_all")
        cds_n, cds_d, cds_ci = bstat("cds_mit")
        nmd_n, nmd_d, nmd_ci = bstat("nmd_disc")
        np_n, np_d, np_ci = bstat("nmd_pred")
        sk_n, sk_d, sk_ci = bstat("has_skip_gp")
        lc_n, lc_d, lc_ci = bstat("has_l2_comp")
        lp_n, lp_d, lp_ci = bstat("has_l2_prim")
        l3_n, l3_d, l3_ci = bstat("has_l3")
        n_genes = len({g for ec, g in h2_gene_acc.keys() if ec == bkt})
        log(f"  [{bkt:<14}] genes={n_genes:3d} n_MFS={iso_d:5d} | iso_disc={fmt_ci(iso_ci)} | rest_disc={fmt_ci(rst_ci)} "
            f"| nmd_disc={fmt_ci(nmd_ci)} | skip_gp={fmt_ci(sk_ci)} | L2_comp={fmt_ci(lc_ci)} | L3={l3_n}/{l3_d}")
        h2_out_rows.append({
            "exon_class_bucket": bkt,
            "n_genes": n_genes,
            "n_mfs": iso_d,
            "iso_disc_num": iso_n, "iso_disc_pct": f"{100*iso_ci[0]:.3f}",
            "iso_disc_ci_lo": f"{100*iso_ci[1]:.3f}", "iso_disc_ci_hi": f"{100*iso_ci[2]:.3f}",
            "iso_disc_yn_num": isoy_n, "iso_disc_yn_den": isoy_d, "iso_disc_yn_pct": f"{100*isoy_ci[0]:.3f}" if isoy_d else "",
            "rest_disc_num": rst_n, "rest_disc_pct": f"{100*rst_ci[0]:.3f}",
            "cds_mit_num": cds_n, "cds_mit_pct": f"{100*cds_ci[0]:.3f}",
            "nmd_pred_num": np_n, "nmd_pred_pct": f"{100*np_ci[0]:.3f}",
            "nmd_disc_num": nmd_n, "nmd_disc_pct": f"{100*nmd_ci[0]:.3f}",
            "skip_gp_num": sk_n, "skip_gp_pct": f"{100*sk_ci[0]:.3f}",
            "skip_gp_ci_lo": f"{100*sk_ci[1]:.3f}", "skip_gp_ci_hi": f"{100*sk_ci[2]:.3f}",
            "l2_comp_num": lc_n, "l2_comp_pct": f"{100*lc_ci[0]:.3f}",
            "l2_prim_num": lp_n, "l2_prim_pct": f"{100*lp_ci[0]:.3f}",
            "l3_num": l3_n,
        })
    write_csv(out_dir / "S_rq2_h2_exon_class_stratified.csv", list(h2_out_rows[0].keys()) if h2_out_rows else ["exon_class_bucket"], h2_out_rows)

    # ------------------------------------------------------------------
    # 8. RQ3 / H3: STREAM nmd_matrix.csv FOR 50 vs 55 nt SENSITIVITY
    # ------------------------------------------------------------------
    nmd_mat_path = p4b / "nmd_matrix.csv"
    nmd_reason_mfs = collections.Counter()
    nmd_reason_all = collections.Counter()
    nmd_dist_bins = collections.Counter()
    nmd_50_55_mfs = collections.Counter()
    nmd_50_55_all = collections.Counter()
    nmd_mat_rows = 0
    vk_to_nmd_calls: Dict[Tuple[str, str], Set[str]] = collections.defaultdict(set)

    if nmd_mat_path.exists():
        fh, rd = open_csv_reader(nmd_mat_path)
        for r in rd:
            nmd_mat_rows += 1
            g = norm_gene(r.get("gene_symbol"))
            vk = norm_key(r.get("variant_key"))
            pred = (r.get("nmd_prediction") or "").strip() or "empty"
            rsn = (r.get("nmd_reason") or "").strip() or "empty"
            is_ms = is_true(r.get("is_mane_select"))
            dist = parse_int(r.get("ptc_to_last_junction_nt"))

            nmd_reason_all[(pred, rsn)] += 1
            if is_ms:
                nmd_reason_mfs[(pred, rsn)] += 1
            if pred.lower() in ("nmd_predicted", "nmd_escape"):
                vk_to_nmd_calls[(g, vk)].add(pred)

            if dist is not None:
                if dist < 0:
                    b = "<0_last_exon"
                elif dist < 50:
                    b = "0-49_nt"
                elif dist <= 55:
                    b = "50-55_nt_gray_zone"
                elif dist <= 100:
                    b = "56-100_nt"
                else:
                    b = ">100_nt"
                nmd_dist_bins[(is_ms, b)] += 1
                if 50 <= dist <= 55:
                    nmd_50_55_all[pred] += 1
                    if is_ms:
                        nmd_50_55_mfs[pred] += 1
        fh.close()

    n_same_var_flip = sum(1 for calls in vk_to_nmd_calls.values() if len(calls) >= 2)
    log("\n[8] RQ3 / H3 — NMD MATRIX & 50-55 nt BOUNDARY SENSITIVITY")
    log(f"  nmd_matrix.csv streamed rows  : {nmd_mat_rows}")
    log(f"  Unique (g,vk) with NMD calls  : {len(vk_to_nmd_calls)} | switching NMD_pred<->escape across tx: {n_same_var_flip}")
    log(f"  50-55 nt gray zone (all tx)   : {dict(nmd_50_55_all)}")
    log(f"  50-55 nt gray zone (MANE-sel) : {dict(nmd_50_55_mfs)}")
    log(f"  MANE-select dist bins         : {dict((b, c) for (ms, b), c in sorted(nmd_dist_bins.items()) if ms)}")
    log(f"  Top MANE-sel (pred, reason)   : {nmd_reason_mfs.most_common(10)}")

    rq3_rows = []
    for (pred, rsn), c in nmd_reason_all.most_common():
        rq3_rows.append({"scope": "all_tx", "nmd_prediction": pred, "nmd_reason": rsn, "n_rows": c})
    for (pred, rsn), c in nmd_reason_mfs.most_common():
        rq3_rows.append({"scope": "mane_select", "nmd_prediction": pred, "nmd_reason": rsn, "n_rows": c})
    for (ms, b), c in sorted(nmd_dist_bins.items()):
        rq3_rows.append({"scope": "dist_mane_select" if ms else "dist_non_mane", "nmd_prediction": b, "nmd_reason": "ptc_to_last_junction_nt", "n_rows": c})
    write_csv(out_dir / "S_rq3_h3_nmd_sensitivity.csv", ["scope", "nmd_prediction", "nmd_reason", "n_rows"], rq3_rows)

    # ------------------------------------------------------------------
    # 9. STAGE 3 CLINVAR SIGNIFICANCE & 2-STAR+ SENSITIVITY
    # ------------------------------------------------------------------
    log("\n[9] STAGE 3 — CLINVAR SIGNIFICANCE & REVIEW-STAR SENSITIVITY (MANE-fs)")
    cv_out_rows: List[Dict[str, object]] = []
    for axis_name, acc in (("significance_bucket", cv_sig_acc), ("review_star_tier", cv_star_acc)):
        bkts = sorted({b for b, _ in acc.keys()})
        for b in bkts:
            iso_pairs = [(v["iso_disc_all"][0], v["iso_disc_all"][1]) for (bk, _), v in acc.items() if bk == b and v["iso_disc_all"][1] > 0]
            rst_pairs = [(v["rest_disc_all"][0], v["rest_disc_all"][1]) for (bk, _), v in acc.items() if bk == b and v["rest_disc_all"][1] > 0]
            l3_n = sum(v["has_l3"][0] for (bk, _), v in acc.items() if bk == b)
            iso_ci = gene_cluster_bootstrap(iso_pairs, args.boot, rng)
            rst_ci = gene_cluster_bootstrap(rst_pairs, args.boot, rng)
            tot_n = sum(d for _, d in iso_pairs)
            log(f"  [{axis_name}={b:<14}] genes={len(iso_pairs):3d} n_MFS={tot_n:5d} | iso_disc={fmt_ci(iso_ci)} | rest_disc={fmt_ci(rst_ci)} | L3={l3_n}")
            cv_out_rows.append({
                "axis": axis_name, "bucket": b, "n_genes": len(iso_pairs), "n_mfs": tot_n,
                "iso_disc_pct": f"{100*iso_ci[0]:.3f}", "iso_disc_ci_lo": f"{100*iso_ci[1]:.3f}", "iso_disc_ci_hi": f"{100*iso_ci[2]:.3f}",
                "rest_disc_pct": f"{100*rst_ci[0]:.3f}", "rest_disc_ci_lo": f"{100*rst_ci[1]:.3f}", "rest_disc_ci_hi": f"{100*rst_ci[2]:.3f}",
                "l3_num": l3_n,
            })
    write_csv(out_dir / "S_stage3_clinvar_strata.csv",
              ["axis", "bucket", "n_genes", "n_mfs", "iso_disc_pct", "iso_disc_ci_lo", "iso_disc_ci_hi", "rest_disc_pct", "rest_disc_ci_lo", "rest_disc_ci_hi", "l3_num"],
              cv_out_rows)

    # ------------------------------------------------------------------
    # 10. PHASE 6b TIER × MFS=Y/N CROSS-CHECK + STAGE 8 (S1) SUMMARY
    # ------------------------------------------------------------------
    log("\n[10] PHASE 6b — GTEx v11 TIER × MFS=Y/N CHECK")
    for label in sorted(p6b_tier_counts.keys()):
        cc = p6b_tier_counts[label]
        tot = sum(cc.values())
        known = cc.get('observed_supported',0) + cc.get('observed_low',0) + cc.get('trace',0) + cc.get('not_in_matrix',0)
        extra = f" | other={ {k:v for k,v in cc.items() if k not in {'observed_supported','observed_low','trace','not_in_matrix'}} }" if known != tot else ""
        log(f"  {label:<24} n={tot:5d} | sup={cc.get('observed_supported',0):4d} | low={cc.get('observed_low',0):4d} "
            f"| trace={cc.get('trace',0):3d} | nim={cc.get('not_in_matrix',0):4d}{extra}")

    log("\n[11] STAGE 8 (S1, DECOUPLED) — SPLICEAI INTEGRATION STATUS")
    if not p8_files:
        log(f"  No SpliceAI per-variant CSV found in {p8}. (Expected while Phase 8 runs in Colab.)")
    else:
        log(f"  Loaded SpliceAI CSVs          : {[p.name for p in p8_files]}")
        log(f"  Unique (g,vk) scored          : {len(p8_by_gv)} | unique vk: {len(p8_by_vk)}")
        s12_rows: List[Dict[str, object]] = []
        p8_ge02_by_gt = collections.Counter()
        p8_ge02_by_p7 = collections.Counter()
        for (g, vk), rec in sorted(p8_by_gv.items()):
            gt = p6b_best_by_gv.get((g, vk), {})
            p7r = p7_by_gv.get((g, vk), {})
            g_st = (gt.get("best_muscle_heart_status") or "not_in_6b").strip()
            p7_st = (p7r.get("domain_status") or "not_in_p7").strip()
            p7_l3 = "Y" if (g, vk) in p7_l3_keys else "N"
            p8_ge02_by_gt[(rec["p8_ge_02"], g_st)] += 1
            p8_ge02_by_p7[(rec["p8_ge_02"], p7_l3)] += 1
            s12_rows.append({
                "gene_symbol": g, "variant_key": vk,
                "predicted_source": rec["p8_source_file"],
                "predicted_max_delta": rec["p8_max_delta"],
                "predicted_top_type": rec["p8_top_type"],
                "predicted_ge_02": rec["p8_ge_02"],
                "predicted_ge_05": rec["p8_ge_05"],
                "predicted_ge_08": rec["p8_ge_08"],
                "predicted_dp_info": rec["p8_dp_info"],
                "observed_gtex_status": g_st,
                "observed_gtex_route": gt.get("route", ""),
                "observed_is_mfs": gt.get("is_mane_fs", ""),
                "observed_skm_r": gt.get("skeletal_muscle_total_r", ""),
                "observed_skm_psi": gt.get("skeletal_muscle_pooled_psi", ""),
                "stage7_domain_status": p7_st,
                "stage7_level3": p7_l3,
            })
        log(f"  SpliceAI >=0.2 × GTEx status  : {dict(p8_ge02_by_gt.most_common())}")
        log(f"  SpliceAI >=0.2 × Stage7 L3    : {dict(p8_ge02_by_p7.most_common())}")
        write_csv(out_dir / "S12_predicted_vs_observed_splicing.csv", list(s12_rows[0].keys()) if s12_rows else ["gene_symbol"], s12_rows)

    # ------------------------------------------------------------------
    # 11. PRIORITY GENES (Project Plan Sec. 6.3) & S1 ENRICHED INVENTORY
    # ------------------------------------------------------------------
    prio_all = sorted(set(PRIORITY_GENES) | prio_inv_genes)
    prio_rows: List[Dict[str, object]] = []
    mfs_cnt_by_gene = collections.Counter(g for g, _ in p4b_mfs_keys)
    clean_cnt_by_gene = collections.Counter(g for g, _ in vcs_by_gv.keys())
    log("\n[12] PROTOCOL PRIORITY GENES (Project Plan Sec. 6.3)")
    for g in prio_all:
        ir = inv_by_gene.get(g, {})
        p4g = p4_gs_by_gene.get(g, {})
        p6g = p6_gs_by_gene.get(g, {})
        row = {
            "gene_symbol": g,
            "in_p1": "Y" if g in inv_by_gene else "N",
            "group": ir.get("group", ""),
            "mechanism_tag_manual": ir.get("mechanism_tag_manual", ""),
            "disease_category_manual": ir.get("disease_category_manual", ""),
            "in_p2": "Y" if g in p2_genes else "N",
            "tx_count": tx_count_by_gene.get(g, 0),
            "mane_select_tid": mane_tx_by_gene.get(g, ""),
            "p4_n_variants": p4g.get("n_variants", ""),
            "p4_n_no_fs_any_tx": p4g.get("n_no_frameshift_in_any_tx", ""),
            "p4b_clean_rows": clean_cnt_by_gene.get(g, 0),
            "p4b_mfs_n": mfs_cnt_by_gene.get(g, 0),
            "p6_coding_hit_vars": p6g.get("variants_with_coding_exon_hit", ""),
            "p6_route_exon_skip": p6g.get("route_exon_skip", ""),
            "p6_route_alt_donor": p6g.get("route_alt_donor", ""),
            "p6_route_alt_acceptor": p6g.get("route_alt_acceptor", ""),
            "p6b_l2_prim_mfs_events": len(p6b_l2p_mfs_events.get(g, set())),
            "p7_l3_variants": p7_l3_genes.get(g, 0),
        }
        prio_rows.append(row)
        log(f"  {g:<8} grp={row['group'] or '?'} P2={row['in_p2']} tx={row['tx_count']:2d} "
            f"P4n={str(row['p4_n_variants']):>5} P4b={row['p4b_clean_rows']:5d} MFS={row['p4b_mfs_n']:5d} "
            f"P6cod={str(row['p6_coding_hit_vars']):>5} L3={row['p7_l3_variants']}")

    write_csv(out_dir / "S_priority_genes_profile.csv", list(prio_rows[0].keys()) if prio_rows else ["gene_symbol"], prio_rows)

    # S1 enriched inventory across all 1,327 genes (A + B + C)
    s1_rows: List[Dict[str, object]] = []
    for g in sorted(set(inv_by_gene.keys()) | p2_genes | p4_vs_genes):
        ir = inv_by_gene.get(g, {})
        p4g = p4_gs_by_gene.get(g, {})
        p6g = p6_gs_by_gene.get(g, {})
        s1_rows.append({
            "gene_symbol": g,
            "hgnc_id": ir.get("hgnc_id", ""),
            "group": ir.get("group", p2_groups.get(g, "")),
            "panelapp_confidence_max": ir.get("panelapp_confidence_max", ""),
            "num_nm_panels": ir.get("num_nm_panels", ""),
            "is_protocol_priority": ir.get("is_protocol_priority", ""),
            "mechanism_tag_manual": ir.get("mechanism_tag_manual", ""),
            "mechanism_tag_status": ir.get("mechanism_tag_status", ""),
            "disease_category_manual": ir.get("disease_category_manual", ""),
            "inheritance_manual": ir.get("inheritance_manual", ""),
            "tx_count": tx_count_by_gene.get(g, 0),
            "mane_select_tid": mane_tx_by_gene.get(g, ""),
            "p4_n_variants": p4g.get("n_variants", ""),
            "p4b_clean_rows": clean_cnt_by_gene.get(g, 0),
            "p4b_mfs_n": mfs_cnt_by_gene.get(g, 0),
            "p6_coding_hit_vars": p6g.get("variants_with_coding_exon_hit", ""),
            "p6_level2_vars": p6g.get("level2_variants", ""),
            "p7_l3_variants": p7_l3_genes.get(g, 0),
        })
    write_csv(out_dir / "S1_gene_inventory_enriched.csv", list(s1_rows[0].keys()) if s1_rows else ["gene_symbol"], s1_rows)

    # Reconciliation deltas export
    delta_rows: List[Dict[str, object]] = []
    for x in token_49_audit:
        delta_rows.append({"delta_type": "A1_iso_vs_token_mismatch", **x})
    for g, c in p4b_mfs_not_in_p6_vra.items():
        delta_rows.append({"delta_type": "P4b_MFS_missing_in_P6_vra", "gene_symbol": g, "variant_key": f"count={c}"})
    for r in p7_dropped_rows:
        delta_rows.append({
            "delta_type": "Stage7_not_entirely_in_ref_cds",
            "gene_symbol": r.get("gene_symbol", ""),
            "variant_key": r.get("variant_key", ""),
            "outcomes": r.get("event", ""),
        })
    for r in l2p_mfs_missing_in_p7:
        delta_rows.append({
            "delta_type": "L2_prim_MFS_absent_in_Stage7",
            "gene_symbol": r.get("gene_symbol", ""),
            "variant_key": r.get("variant_key", ""),
            "outcomes": r.get("event_id", ""),
        })
    write_csv(
        out_dir / "S_reconciliation_deltas.csv",
        ["delta_type", "gene_symbol", "variant_key", "isoform_discordant", "restricted_discordant",
         "mitigation_cds_level", "mitigation_isoform_categories", "outcomes", "exon_class_fs"],
        delta_rows,
    )

    # SRL-style candidate event detail table (all L2_prim & MFS=Y rows in Stage 7)
    srl_rows: List[Dict[str, object]] = []
    for r in p7_rows:
        g = norm_gene(r.get("gene_symbol"))
        vk = norm_key(r.get("variant_key"))
        gt = p6b_best_by_gv.get((g, vk), {})
        p8r = p8_by_gv.get((g, vk)) or p8_by_vk.get(vk) or {}
        srl_rows.append({
            "gene_symbol": g, "variant_key": vk,
            "route": r.get("route", ""), "event": r.get("event", ""),
            "ref_tx": r.get("ref_tx", ""), "ensp": r.get("ensp", ""),
            "wt_aa": r.get("wt_protein_length", ""), "alt_aa": r.get("alt_protein_length", ""),
            "residues_deleted": r.get("residues_deleted", ""),
            "split_codon": r.get("split_codon_junction", ""),
            "domain_status": r.get("domain_status", ""),
            "domains_truncated": r.get("domains_partially_truncated", ""),
            "family_overlapped": r.get("family_entries_overlapped", ""),
            "gtex_observed": r.get("gtex_observed", ""),
            "level3_candidate": r.get("level3_candidate", ""),
            "skm_status": gt.get("skeletal_muscle_status", ""),
            "skm_r": gt.get("skeletal_muscle_total_r", ""),
            "skm_n_ge_min": gt.get("skeletal_muscle_n_ge_min", ""),
            "skm_pooled_psi": gt.get("skeletal_muscle_pooled_psi", ""),
            "lv_n_ge_min": gt.get("heart_lv_n_ge_min", ""),
            "aa_n_ge_min": gt.get("heart_aa_n_ge_min", ""),
            "comp_present_skm_lv_aa": f"{gt.get('skeletal_muscle_comp_present','')}/{gt.get('heart_lv_comp_present','')}/{gt.get('heart_aa_comp_present','')}",
            "p8_max_delta": p8r.get("p8_max_delta", ""),
            "p8_top_type": p8r.get("p8_top_type", ""),
            "p8_ge_02": p8r.get("p8_ge_02", ""),
        })
    write_csv(out_dir / "S_srl_top_candidates.csv", list(srl_rows[0].keys()) if srl_rows else ["gene_symbol"], srl_rows)

    # ------------------------------------------------------------------
    # 12. MASTER VARIANT-LEVEL SYNTHESIS TABLE (Phases 1-9 joined!)
    # ------------------------------------------------------------------
    if args.write_master:
        master_fields = [
            "gene_symbol", "variant_key", "group", "mechanism_tag_manual",
            "disease_category_manual", "is_protocol_priority",
            "tx_count", "mane_select_tid",
            "p3_sources", "clinvar_sig_bucket", "clinvar_star_bucket", "gnomad_pass_any",
            "p4b_mane_class", "is_mane_fs", "exon_class_fs",
            "restricted_discordant", "isoform_discordant",
            "mitigation_cds_level", "mitigation_isoform_categories",
            "mane_select_nmd", "nmd_discordant_restricted",
            "p6_best_level", "p6_routes", "skip_gp_wt_ok", "skip_mane_wt_ok",
            "l2_compact_wt_ok", "l2_compact_primary", "l2_mane",
            "p6b_n_events", "p6b_best_status", "p6b_best_route",
            "p6b_skm_r", "p6b_skm_psi", "p6b_comp_skm_lv_aa",
            "p7_domain_status", "p7_level3_candidate", "p7_residues_deleted", "p7_domains_truncated",
            "p8_max_delta", "p8_top_type", "p8_ge_02",
        ]
        m_rows_iter = []
        for (g, vk), vcs in vcs_by_gv.items():
            ir = inv_by_gene.get(g, {})
            reg = reg_by_vk.get(vk, {})
            vra = vra_by_gv.get((g, vk)) or vra_by_vk.get(vk) or {}
            gt = p6b_best_by_gv.get((g, vk), {})
            p7r = p7_by_gv.get((g, vk), {})
            p8r = p8_by_gv.get((g, vk)) or p8_by_vk.get(vk) or {}
            mc = (vcs.get("mane_select_class_clean") or "").strip().lower()
            m_rows_iter.append({
                "gene_symbol": g, "variant_key": vk,
                "group": ir.get("group", vcs.get("group", "")),
                "mechanism_tag_manual": ir.get("mechanism_tag_manual", ""),
                "disease_category_manual": ir.get("disease_category_manual", ""),
                "is_protocol_priority": ir.get("is_protocol_priority", ""),
                "tx_count": tx_count_by_gene.get(g, 0),
                "mane_select_tid": vcs.get("mane_select_tid", mane_tx_by_gene.get(g, "")),
                "p3_sources": reg.get("sources", vra.get("sources", "")),
                "clinvar_sig_bucket": clinvar_sig_bucket(reg.get("significance_classes", "")),
                "clinvar_star_bucket": clinvar_star_bucket(reg.get("review_statuses", "")),
                "gnomad_pass_any": gnomad_pass_by_vk.get(vk, vra.get("gnomad_pass_any", "")),
                "p4b_mane_class": vcs.get("mane_select_class_clean", ""),
                "is_mane_fs": "Y" if "frameshift" in mc else "N",
                "exon_class_fs": vcs.get("exon_class_fs", ""),
                "restricted_discordant": vcs.get("restricted_discordant", ""),
                "isoform_discordant": vcs.get("isoform_discordant", ""),
                "mitigation_cds_level": vcs.get("mitigation_cds_level", ""),
                "mitigation_isoform_categories": vcs.get("mitigation_isoform_categories", ""),
                "mane_select_nmd": vcs.get("mane_select_nmd", ""),
                "nmd_discordant_restricted": vcs.get("nmd_discordant_restricted", ""),
                "p6_best_level": vra.get("best_level", ""),
                "p6_routes": vra.get("routes", ""),
                "skip_gp_wt_ok": vra.get("skip_gp_wt_ok", ""),
                "skip_mane_wt_ok": vra.get("skip_mane_wt_ok", ""),
                "l2_compact_wt_ok": vra.get("l2_compact_wt_ok", ""),
                "l2_compact_primary": vra.get("l2_compact_primary", ""),
                "l2_mane": vra.get("l2_mane", ""),
                "p6b_n_events": p6b_nevents_by_gv.get((g, vk), 0),
                "p6b_best_status": gt.get("best_muscle_heart_status", ""),
                "p6b_best_route": gt.get("route", ""),
                "p6b_skm_r": gt.get("skeletal_muscle_total_r", ""),
                "p6b_skm_psi": gt.get("skeletal_muscle_pooled_psi", ""),
                "p6b_comp_skm_lv_aa": f"{gt.get('skeletal_muscle_comp_present','')}/{gt.get('heart_lv_comp_present','')}/{gt.get('heart_aa_comp_present','')}" if gt else "",
                "p7_domain_status": p7r.get("domain_status", ""),
                "p7_level3_candidate": p7r.get("level3_candidate", ""),
                "p7_residues_deleted": p7r.get("residues_deleted", ""),
                "p7_domains_truncated": p7r.get("domains_partially_truncated", ""),
                "p8_max_delta": p8r.get("p8_max_delta", ""),
                "p8_top_type": p8r.get("p8_top_type", ""),
                "p8_ge_02": p8r.get("p8_ge_02", ""),
            })
        n_master = write_csv(out_dir / "master_variant_synthesis.csv", master_fields, m_rows_iter)
        log(f"\n[13] WRITTEN OUTPUTS ({out_dir})")
        log(f"  master_variant_synthesis.csv  : {n_master} rows")
    else:
        log(f"\n[13] WRITTEN OUTPUTS ({out_dir}) [master skipped]")

    for fn in sorted(p.name for p in out_dir.glob("*.csv")):
        log(f"  - {fn}")

    report_path = out_dir / "audit_report.txt"
    report_path.write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))
    print(f"\nSaved full audit report to: {report_path}")


if __name__ == "__main__":
    main()
