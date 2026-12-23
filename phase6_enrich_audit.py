#!/usr/bin/env python3
"""
Stage 6 enrichment & statistical audit (offline, stdlib only)
=============================================================
Joins Stage 6 outputs against:
  - phase2_output/cache/*.json             (gencode_primary, ens_canon_extended, is_canonical)
  - phase2_output/transcript_reference.csv (MANE status, exon_count, protein_length, cds_length)
  - phase3_output/clinvar_frameshift.csv   (ClinVar significance class)
  - phase3_output/gnomad_frameshift.csv    (pass_any filter)
  - phase4_output/transcript_consequences.csv (per-transcript WT translation QC on CDS rows)

Outputs (./phase6_output/):
  rescue_candidates_enriched.csv
  variant_rescue_audit.csv
  stage6_audit_report.txt
"""

from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
P2_CACHE = PROJECT / "phase2_output" / "cache"
P2_TX = PROJECT / "phase2_output" / "transcript_reference.csv"
P3_CV = PROJECT / "phase3_output" / "clinvar_frameshift.csv"
P3_GN = PROJECT / "phase3_output" / "gnomad_frameshift.csv"
P4_TX = PROJECT / "phase4_output" / "transcript_consequences.csv"
P6_DIR = PROJECT / "phase6_output"
P6_RC = P6_DIR / "rescue_candidates.csv"
P6_VL = P6_DIR / "variant_rescue_levels.csv"

PLP_CLASSES = {"pathogenic", "likely_pathogenic", "pathogenic_likely_pathogenic"}
CLASS_RANK = {
    "pathogenic": 0,
    "pathogenic_likely_pathogenic": 1,
    "likely_pathogenic": 2,
    "conflicting": 3,
    "vus": 4,
    "likely_benign": 5,
    "benign_likely_benign": 6,
    "benign": 7,
    "not_provided": 8,
    "other": 9,
}
TOP5_L2_GENES = {"SACS", "DSP", "SETX", "PRRT2", "CHCHD10"}


def fmt_p(p: float) -> str:
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def cmh_test(strata: dict[str, list[int]]) -> dict:
    """
    strata[gene] = [a, b, c, d] where:
      group 1 (exposed = gnomad_only PASS): a=outcome1, b=outcome0
      group 2 (ref = clinvar_only PLP)    : c=outcome1, d=outcome0
    Returns crude OR, CMH OR, RBG 95% CI, continuity-corrected chi2 (1 df), p-value.
    """
    A = B = C = D = 0
    num_mh = den_mh = 0.0
    pr = ps_qr = qs = 0.0
    sum_diff = sum_var = 0.0
    k_used = 0

    for a, b, c, d in strata.values():
        A += a; B += b; C += c; D += d
        n1, n2 = a + b, c + d
        m1, m2 = a + c, b + d
        n = n1 + n2
        if n1 == 0 or n2 == 0 or m1 == 0 or m2 == 0 or n <= 1:
            continue
        k_used += 1
        p = (a + d) / n
        q = (b + c) / n
        r = (a * d) / n
        s = (b * c) / n
        num_mh += r
        den_mh += s
        pr += p * r
        ps_qr += p * s + q * r
        qs += q * s
        e_a = (n1 * m1) / n
        v_a = (n1 * n2 * m1 * m2) / (n * n * (n - 1))
        sum_diff += a - e_a
        sum_var += v_a

    # Crude OR (0.5 Haldane correction only if any zero total cell)
    if min(A, B, C, D) == 0:
        crude_or = ((A + 0.5) * (D + 0.5)) / ((B + 0.5) * (C + 0.5))
    else:
        crude_or = (A * D) / (B * C)

    res = {
        "n_gn": A + B, "gn_pos": A,
        "n_cv": C + D, "cv_pos": C,
        "k_strata": k_used,
        "crude_or": crude_or,
        "mh_or": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan"),
        "chi2": float("nan"), "p": float("nan"),
    }
    if num_mh > 0 and den_mh > 0 and sum_var > 0:
        mh_or = num_mh / den_mh
        var_ln = (
            pr / (2.0 * num_mh * num_mh)
            + ps_qr / (2.0 * num_mh * den_mh)
            + qs / (2.0 * den_mh * den_mh)
        )
        se_ln = math.sqrt(max(0.0, var_ln))
        ln_or = math.log(mh_or)
        chi2 = (max(0.0, abs(sum_diff) - 0.5) ** 2) / sum_var
        p_val = math.erfc(math.sqrt(chi2 / 2.0))
        res.update({
            "mh_or": mh_or,
            "ci_lo": math.exp(ln_or - 1.96 * se_ln),
            "ci_hi": math.exp(ln_or + 1.96 * se_ln),
            "chi2": chi2,
            "p": p_val,
        })
    return res


def format_cmh_line(label: str, res: dict) -> str:
    gn_pct = 100.0 * res["gn_pos"] / max(res["n_gn"], 1)
    cv_pct = 100.0 * res["cv_pos"] / max(res["n_cv"], 1)
    if math.isnan(res["mh_or"]):
        return (f"  {label:<44s} gn={res['gn_pos']}/{res['n_gn']} ({gn_pct:4.1f}%)  "
                f"cv={res['cv_pos']}/{res['n_cv']} ({cv_pct:4.1f}%)  crudeOR={res['crude_or']:.2f}  CMH=NA")
    return (
        f"  {label:<44s} gn={res['gn_pos']}/{res['n_gn']} ({gn_pct:4.1f}%)  "
        f"cv={res['cv_pos']}/{res['n_cv']} ({cv_pct:4.1f}%)  "
        f"crudeOR={res['crude_or']:.2f}  "
        f"CMH_OR={res['mh_or']:.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:.2f}]  "
        f"p={fmt_p(res['p'])} (k={res['k_strata']})"
    )


def main() -> None:
    for p in (P2_TX, P3_CV, P3_GN, P4_TX, P6_RC, P6_VL):
        if not p.exists():
            sys.exit(f"Missing required input: {p}")

    # 1. Recover cache-level Ensembl tags (gencode_primary, ens_canon_extended, is_canonical).
    cache_flags: dict[str, dict[str, int]] = {}
    canon_per_gene: dict[str, list[str]] = defaultdict(list)
    n_cache_files = 0
    for gf in sorted(P2_CACHE.glob("*.json")):
        n_cache_files += 1
        gene = gf.stem
        data = json.loads(gf.read_text(encoding="utf-8"))
        for tx in data.get("Transcript") or []:
            if tx.get("biotype") != "protein_coding":
                continue
            tid = str(tx.get("id") or "")
            if not tid:
                continue
            gp = 1 if tx.get("gencode_primary") else 0
            ec = 1 if tx.get("ens_canon_extended") else 0
            ic = 1 if tx.get("is_canonical") else 0
            cache_flags[tid] = {"gp": gp, "ec": ec, "ic": ic}
            if ic:
                canon_per_gene[gene].append(tid)

    multi_canon_genes = {g: ts for g, ts in canon_per_gene.items() if len(ts) > 1}

    # 2. Load Phase 2 transcript metrics & determine per-gene reference transcript.
    tx_meta: dict[str, dict] = {}
    gene_txs: dict[str, list[dict]] = defaultdict(list)
    with P2_TX.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            tid = r["transcript_id"].strip()
            gene = r["gene_symbol"].strip()
            aa = int(r["protein_length"] or 0)
            cds = int(r["cds_length"] or 0) or (aa * 3)
            ex = int(r["exon_count"] or 0)
            cf = cache_flags.get(tid, {"gp": 0, "ec": 0, "ic": 0})
            ic = cf["ic"] or (1 if r.get("is_canonical") == "1" else 0)
            info = {
                "gene": gene,
                "tid": tid,
                "mane": r.get("mane_status", "").strip(),
                "prio": int(r["clinical_priority"] or 5),
                "aa": aa,
                "cds": cds,
                "ex": ex,
                "gp": cf["gp"],
                "ec": cf["ec"],
                "ic": ic,
                "wt_ok": 0,
                "wt_bad": 0,
            }
            tx_meta[tid] = info
            gene_txs[gene].append(info)

    gene_ref: dict[str, dict] = {}
    ref_source_counts = Counter()
    for gene, tlist in gene_txs.items():
        ref = next((t for t in tlist if t["mane"] == "MANE_Select"), None)
        rsrc = "MANE_Select"
        if ref is None:
            ref = next((t for t in tlist if t["mane"] == "MANE_Plus_Clinical"), None)
            rsrc = "MANE_Plus_Clinical"
        if ref is None:
            ref = next((t for t in tlist if t["ic"]), None)
            rsrc = "is_canonical"
        if ref is None:
            ref = max(tlist, key=lambda t: (t["aa"], t["ex"]))
            rsrc = "longest_aa"
        gene_ref[gene] = ref
        ref_source_counts[rsrc] += 1

    # 3. Stream Phase 4 consequences to attach per-transcript WT translation status.
    print("Streaming phase4_output/transcript_consequences.csv for WT translation status...")
    with P4_TX.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("region") != "cds":
                continue
            tid = r.get("transcript_id", "")
            info = tx_meta.get(tid)
            if info is None:
                continue
            chk = (r.get("wt_translation_check") or "").strip()
            if chk == "ok":
                info["wt_ok"] += 1
            elif chk:
                info["wt_bad"] += 1

    def wt_status(info: dict) -> str:
        if info["wt_bad"] > 0:
            return "warn"
        if info["wt_ok"] > 0:
            return "ok"
        return "no_cds_hit"

    # 4. Load Phase 3 ClinVar class & gnomAD pass_any per variant_key.
    cv_classes_map: dict[str, set[str]] = defaultdict(set)
    with P3_CV.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            vk = (r.get("variant_key") or "").strip()
            if vk:
                cv_classes_map[vk].add((r.get("class") or "other").strip())

    def best_cv_class(vk: str) -> str:
        cs = cv_classes_map.get(vk)
        if not cs:
            return "gnomad_only"
        return min(cs, key=lambda c: CLASS_RANK.get(c, 99))

    gn_pass_map: dict[str, str] = {}
    with P3_GN.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            vk = (r.get("variant_key") or "").strip()
            if not vk:
                continue
            py = r.get("pass_any", "")
            if py == "Y":
                gn_pass_map[vk] = "Y"
            elif vk not in gn_pass_map:
                gn_pass_map[vk] = "N"

    # 5. Enrich rescue_candidates.csv.
    print("Enriching rescue_candidates.csv...")
    enriched_rows: list[dict] = []
    var_flags: dict[str, dict] = defaultdict(lambda: {
        "skip_any": False,
        "skip_wt_ok": False,
        "skip_ge50_wt_ok": False,
        "skip_gp_wt_ok": False,
        "skip_mane_wt_ok": False,
        "ge1_ge50_wt_ok": False,
        "ge1_gp_wt_ok": False,
        "l2_any": False,
        "l2_clean_sp": False,
        "l2_wt_ok": False,
        "l2_ntx_ge2": False,
        "l2_gp_or_mane": False,
        "l2_mane": False,
        "l2_rm_le10": False,
        "l2_rm_le20": False,
        "l2_compact_wt_ok": False,
        "l2_compact_primary": False,
        "l2_ge50_wt_ok": False,
        "l2_compact_ge50_wt_ok": False,
    })

    l2_gene_raw: dict[str, set[str]] = defaultdict(set)
    l2_gene_compact: dict[str, set[str]] = defaultdict(set)
    l2_gene_primary: dict[str, set[str]] = defaultdict(set)

    with P6_RC.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            gene = r["gene_symbol"]
            vk = r["variant_key"]
            route = r["route"]
            lvl = int(r["level"])
            rm_nt = int(r["removed_nt"])
            near_sp = r["near_alt_splice"]
            ntx = int(r["n_supporting_tx"])
            tids = [t for t in (r.get("supporting_tx") or "").split(";") if t]
            ref = gene_ref.get(gene, {"aa": 0, "cds": 0, "ex": 0})
            ref_cds = ref["cds"] or (ref["aa"] * 3)
            ref_aa = ref["aa"]
            ref_ex = ref["ex"]

            infos = [tx_meta[t] for t in tids if t in tx_meta]
            any_mane = any(i["mane"] in ("MANE_Select", "MANE_Plus_Clinical") for i in infos)
            any_gp = any(i["gp"] == 1 for i in infos)
            any_gp_or_mane = any_mane or any_gp
            any_ec = any(i["ec"] == 1 for i in infos)
            any_ic = any(i["ic"] == 1 for i in infos)
            any_wt_ok = any(wt_status(i) == "ok" for i in infos)
            any_wt_warn = any(wt_status(i) == "warn" for i in infos)
            any_gp_wt_ok = any((i["gp"] == 1 or i["mane"] in ("MANE_Select", "MANE_Plus_Clinical")) and wt_status(i) == "ok" for i in infos)
            any_mane_wt_ok = any(i["mane"] in ("MANE_Select", "MANE_Plus_Clinical") and wt_status(i) == "ok" for i in infos)

            max_aa = max((i["aa"] for i in infos), default=0)
            max_ex = max((i["ex"] for i in infos), default=0)
            max_rel_aa = (max_aa / ref_aa) if ref_aa > 0 else 0.0
            max_rel_ex = (max_ex / ref_ex) if ref_ex > 0 else 0.0
            any_ge50_both = any(
                (ref_aa > 0 and i["aa"] / ref_aa >= 0.5) and (ref_ex > 0 and i["ex"] / ref_ex >= 0.5)
                for i in infos
            )
            any_ge50_wt_ok = any(
                (ref_aa > 0 and i["aa"] / ref_aa >= 0.5)
                and (ref_ex > 0 and i["ex"] / ref_ex >= 0.5)
                and wt_status(i) == "ok"
                for i in infos
            )
            any_ge25_wt_ok = any(
                (ref_aa > 0 and i["aa"] / ref_aa >= 0.25)
                and (ref_ex > 0 and i["ex"] / ref_ex >= 0.25)
                and wt_status(i) == "ok"
                for i in infos
            )
            rm_pct = (100.0 * rm_nt / ref_cds) if ref_cds > 0 else 999.0

            er = {
                **r,
                "ref_aa": ref_aa,
                "ref_exons": ref_ex,
                "removed_pct_ref_cds": f"{rm_pct:.2f}" if ref_cds > 0 else "",
                "max_sup_aa": max_aa,
                "max_sup_exons": max_ex,
                "max_sup_rel_aa": f"{max_rel_aa:.3f}",
                "max_sup_rel_ex": f"{max_rel_ex:.3f}",
                "any_mane": "Y" if any_mane else "N",
                "any_gencode_primary": "Y" if any_gp else "N",
                "any_ens_canon_ext": "Y" if any_ec else "N",
                "any_is_canonical": "Y" if any_ic else "N",
                "any_wt_ok": "Y" if any_wt_ok else "N",
                "any_wt_warn": "Y" if any_wt_warn else "N",
                "any_ge50_both": "Y" if any_ge50_both else "N",
                "any_ge50_wt_ok": "Y" if any_ge50_wt_ok else "N",
                "any_ge25_wt_ok": "Y" if any_ge25_wt_ok else "N",
                "any_primary_wt_ok": "Y" if any_gp_wt_ok else "N",
            }
            enriched_rows.append(er)

            vf = var_flags[vk]
            if any_ge50_wt_ok:
                vf["ge1_ge50_wt_ok"] = True
            if any_gp_wt_ok:
                vf["ge1_gp_wt_ok"] = True
            if route == "exon_skip":
                vf["skip_any"] = True
                if any_wt_ok:
                    vf["skip_wt_ok"] = True
                if any_ge50_wt_ok:
                    vf["skip_ge50_wt_ok"] = True
                if any_gp_wt_ok:
                    vf["skip_gp_wt_ok"] = True
                if any_mane_wt_ok:
                    vf["skip_mane_wt_ok"] = True
            if lvl == 2:
                vf["l2_any"] = True
                l2_gene_raw[gene].add(vk)
                if near_sp == "N":
                    vf["l2_clean_sp"] = True
                if any_wt_ok:
                    vf["l2_wt_ok"] = True
                if ntx >= 2:
                    vf["l2_ntx_ge2"] = True
                if any_gp_or_mane:
                    vf["l2_gp_or_mane"] = True
                if any_mane:
                    vf["l2_mane"] = True
                if rm_pct <= 10.0:
                    vf["l2_rm_le10"] = True
                if rm_pct <= 20.0:
                    vf["l2_rm_le20"] = True
                if any_ge50_wt_ok:
                    vf["l2_ge50_wt_ok"] = True
                if near_sp == "N" and any_wt_ok and rm_pct <= 10.0:
                    vf["l2_compact_wt_ok"] = True
                    l2_gene_compact[gene].add(vk)
                    if any_ge50_wt_ok:
                        vf["l2_compact_ge50_wt_ok"] = True
                    if any_gp_or_mane:
                        vf["l2_compact_primary"] = True
                        l2_gene_primary[gene].add(vk)

    rc_fields = list(enriched_rows[0].keys()) if enriched_rows else []
    with (P6_DIR / "rescue_candidates_enriched.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=rc_fields)
        w.writeheader()
        w.writerows(enriched_rows)

    # 6. Build variant-level audit CSV (n = 88,895 coding exon-hit variants).
    var_audit: list[dict] = []
    with P6_VL.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            vk = r["variant_key"]
            vf = var_flags.get(vk)
            cv_cls = best_cv_class(vk)
            gn_p = gn_pass_map.get(vk, "NA")
            genes_s = r["genes"]
            primary_gene = genes_s.split(";")[0]
            row = {
                "variant_key": vk,
                "primary_gene": primary_gene,
                "genes": genes_s,
                "sources": r["sources"],
                "best_level": int(r["best_level"]),
                "routes": r["routes"],
                "clinvar_class": cv_cls,
                "gnomad_pass_any": gn_p,
                "skip_any": "Y" if (vf and vf["skip_any"]) else "N",
                "skip_wt_ok": "Y" if (vf and vf["skip_wt_ok"]) else "N",
                "skip_ge50_wt_ok": "Y" if (vf and vf["skip_ge50_wt_ok"]) else "N",
                "skip_gp_wt_ok": "Y" if (vf and vf["skip_gp_wt_ok"]) else "N",
                "skip_mane_wt_ok": "Y" if (vf and vf["skip_mane_wt_ok"]) else "N",
                "ge1_ge50_wt_ok": "Y" if (vf and vf["ge1_ge50_wt_ok"]) else "N",
                "ge1_gp_wt_ok": "Y" if (vf and vf["ge1_gp_wt_ok"]) else "N",
                "l2_any": "Y" if (vf and vf["l2_any"]) else "N",
                "l2_clean_sp": "Y" if (vf and vf["l2_clean_sp"]) else "N",
                "l2_wt_ok": "Y" if (vf and vf["l2_wt_ok"]) else "N",
                "l2_ntx_ge2": "Y" if (vf and vf["l2_ntx_ge2"]) else "N",
                "l2_gp_or_mane": "Y" if (vf and vf["l2_gp_or_mane"]) else "N",
                "l2_mane": "Y" if (vf and vf["l2_mane"]) else "N",
                "l2_rm_le10": "Y" if (vf and vf["l2_rm_le10"]) else "N",
                "l2_rm_le20": "Y" if (vf and vf["l2_rm_le20"]) else "N",
                "l2_ge50_wt_ok": "Y" if (vf and vf["l2_ge50_wt_ok"]) else "N",
                "l2_compact_wt_ok": "Y" if (vf and vf["l2_compact_wt_ok"]) else "N",
                "l2_compact_ge50_wt_ok": "Y" if (vf and vf["l2_compact_ge50_wt_ok"]) else "N",
                "l2_compact_primary": "Y" if (vf and vf["l2_compact_primary"]) else "N",
            }
            var_audit.append(row)

    va_fields = list(var_audit[0].keys())
    with (P6_DIR / "variant_rescue_audit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=va_fields)
        w.writeheader()
        w.writerows(var_audit)

    # 7. Summary metrics & gene-stratified CMH tests.
    n_tot = len(var_audit)
    def cnt(col: str, val: str = "Y") -> str:
        c = sum(1 for r in var_audit if r[col] == val)
        return f"{c}/{n_tot} ({100.0 * c / max(n_tot, 1):.1f}%)"

    def run_cmh(pred, exclude_genes: set[str] | None = None) -> dict:
        strata: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0, 0])
        for r in var_audit:
            g = r["primary_gene"]
            if exclude_genes and g in exclude_genes:
                continue
            is_gn = r["sources"] == "gnomad" and r["gnomad_pass_any"] == "Y"
            is_cv = r["sources"] == "clinvar" and r["clinvar_class"] in PLP_CLASSES
            if not (is_gn or is_cv):
                continue
            pos = bool(pred(r))
            if is_gn:
                strata[g][0 if pos else 1] += 1
            else:
                strata[g][2 if pos else 3] += 1
        return cmh_test(strata)

    lines = [
        "Stage 6 enriched audit report",
        "=============================",
        f"Phase 2 cache JSON files                  : {n_cache_files}",
        f"is_canonical genes (>1 flagged)           : {len(multi_canon_genes)} "
        + (str(sorted((g, len(ts)) for g, ts in multi_canon_genes.items())[:10]) if multi_canon_genes else ""),
        f"Reference transcript source (882 genes)   : {dict(ref_source_counts)}",
        f"Unique coding exon-hit variants           : {n_tot}",
        "",
        "Exon-skip (Route 1) variant counts (out of 88,895):",
        f"  any exon_skip (raw)                     : {cnt('skip_any')}",
        f"  wt_translation_check == ok              : {cnt('skip_wt_ok')}",
        f"  >=50% ref aa & exons + wt_ok            : {cnt('skip_ge50_wt_ok')}",
        f"  GENCODE Primary / MANE + wt_ok          : {cnt('skip_gp_wt_ok')}",
        f"  MANE Select / Plus Clinical + wt_ok     : {cnt('skip_mane_wt_ok')}",
        "",
        "Level 2 (Route 2) progressive filter funnel (unique variants):",
        f"  L2 raw (mod3 + flank + cds_internal)    : {cnt('l2_any')}",
        f"  L2 near_alt_splice=N                    : {cnt('l2_clean_sp')}",
        f"  L2 supporting tx wt_ok                  : {cnt('l2_wt_ok')}",
        f"  L2 n_supporting_tx >= 2                 : {cnt('l2_ntx_ge2')}",
        f"  L2 GENCODE Primary or MANE              : {cnt('l2_gp_or_mane')}",
        f"  L2 MANE Select / Plus Clinical          : {cnt('l2_mane')}",
        f"  L2 removed_nt <= 20% ref CDS            : {cnt('l2_rm_le20')}",
        f"  L2 removed_nt <= 10% ref CDS            : {cnt('l2_rm_le10')}",
        f"  L2 >=50% ref aa & exons + wt_ok         : {cnt('l2_ge50_wt_ok')}",
        f"  L2 compact (clean_sp + wt_ok + <=10%)   : {cnt('l2_compact_wt_ok')}",
        f"  L2 compact + >=50% ref aa/exons + wt_ok : {cnt('l2_compact_ge50_wt_ok')}",
        f"  L2 compact + GENCODE Primary/MANE       : {cnt('l2_compact_primary')}",
        "",
        "Top 12 genes - L2 raw (unique variants):",
        "  " + ", ".join(f"{k}={len(v)}" for k, v in sorted(l2_gene_raw.items(), key=lambda kv: -len(kv[1]))[:12]),
        "Top 12 genes - L2 compact (clean_sp + wt_ok + <=10% ref CDS):",
        "  " + ", ".join(f"{k}={len(v)}" for k, v in sorted(l2_gene_compact.items(), key=lambda kv: -len(kv[1]))[:12]),
        "Top 12 genes - L2 compact + GENCODE Primary/MANE:",
        "  " + ", ".join(f"{k}={len(v)}" for k, v in sorted(l2_gene_primary.items(), key=lambda kv: -len(kv[1]))[:12]),
        "",
        "Gene-stratified CMH: gnomAD-only (pass_any=Y) vs ClinVar-only (P/LP/P-LP)",
        "  (OR > 1 means enriched in population gnomAD frameshifts)",
        format_cmh_line("Level>=1 raw", run_cmh(lambda r: r["best_level"] >= 1)),
        format_cmh_line("Level>=1 (>=50% ref + wt_ok)", run_cmh(lambda r: r["ge1_ge50_wt_ok"] == "Y")),
        format_cmh_line("Level>=1 (GENCODE Prim/MANE + wt_ok)", run_cmh(lambda r: r["ge1_gp_wt_ok"] == "Y")),
        format_cmh_line("Exon-skip (>=50% ref + wt_ok)", run_cmh(lambda r: r["skip_ge50_wt_ok"] == "Y")),
        format_cmh_line("L2 raw", run_cmh(lambda r: r["l2_any"] == "Y")),
        format_cmh_line("L2 raw (excl. SACS/DSP/SETX/PRRT2/CHCHD10)", run_cmh(lambda r: r["l2_any"] == "Y", TOP5_L2_GENES)),
        format_cmh_line("L2 compact (clean_sp+wt_ok+<=10% CDS)", run_cmh(lambda r: r["l2_compact_wt_ok"] == "Y")),
        format_cmh_line("L2 compact + >=50% ref + wt_ok", run_cmh(lambda r: r["l2_compact_ge50_wt_ok"] == "Y")),
        format_cmh_line("L2 compact + GENCODE Prim/MANE", run_cmh(lambda r: r["l2_compact_primary"] == "Y")),
        "",
        "Watchlist genes (L2 raw -> compact -> primary):",
    ]
    for g in ("SACS", "DSP", "SETX", "PRRT2", "CHCHD10", "DMD", "TTN", "NTRK1"):
        lines.append(
            f"  {g:<8s} raw={len(l2_gene_raw[g]):<4d} compact={len(l2_gene_compact[g]):<4d} primary={len(l2_gene_primary[g])}"
        )

    report = "\n".join(lines) + "\n"
    (P6_DIR / "stage6_audit_report.txt").write_text(report, encoding="utf-8")
    print("\n" + report)
    print(f"Outputs written to: {P6_DIR}")


if __name__ == "__main__":
    main()