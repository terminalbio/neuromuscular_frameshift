#!/usr/bin/env python3
"""
Stage 9 - Comparative and statistical analysis (stdlib only)
============================================================
Study: "Beyond Gene-Level Variant Annotation: A Comprehensive Transcript-Resolved
Computational Investigation of Frameshift Consequences Across Neuromuscular
Disease Genes"

Statistical methods (all stdlib, no scipy/pandas required):
  - Fisher's exact test (two-sided), hypergeometric enumeration.
  - Chi-square test of independence (Yates-corrected for 2x2, clamped >= 0)
    with regularised upper incomplete gamma survival function.
  - Mann-Whitney U (two-sided normal approximation with tie correction).
  - Kruskal-Wallis H (chi-square approximation, tie corrected).
  - Spearman rank correlation with tie handling & seeded permutation p
    (10,000 permutations; minimum resolvable p = 1/10,001 ~ 0.0001).
  - Gene-cluster ratio bootstrap CI (variant-level pooled proportion,
    resampling genes with replacement) and gene-level proportion bootstrap CI
    (including False genes; 10,000 resamples, seeded).

Inputs:
  phase1_output/gene_inventory.csv
  phase4_output/gene_summary.csv, variant_summary.csv, transcript_consequences.csv
  phase4b_output/variant_clean_summary.csv
  phase6_output/gene_rescue_summary.csv, variant_rescue_audit.csv (optional)
  phase7_output/stage7_candidates.csv (optional)

Outputs (./phase9_output/):
  stats_report.txt
  a4_rescue_by_group.csv
  a5_category_table.csv
  a6_diversity_correlations.csv

Usage:  python phase9_stats.py
"""

from __future__ import annotations

import csv
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
OUT_DIR = PROJECT / "phase9_output"
RNG_SEED = 20261221
N_BOOT = 10000
N_PERMS = 10000


# --------------------------------------------------------------------------
# Statistics primitives (stdlib only)
# --------------------------------------------------------------------------

def quantile(sorted_vals: list[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return float("nan")
    if n == 1:
        return sorted_vals[0]
    pos = q * (n - 1)
    lo, hi = int(math.floor(pos)), int(math.ceil(pos))
    return sorted_vals[lo] + (pos - lo) * (sorted_vals[hi] - sorted_vals[lo])


def log_binom(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact p-value for [[a, b], [c, d]]."""
    n = a + b + c + d
    r1, c1 = a + b, a + c
    if n == 0 or r1 == 0 or c1 == 0 or r1 == n or c1 == n:
        return 1.0

    def log_p(x: int) -> float:
        return log_binom(r1, x) + log_binom(n - r1, c1 - x) - log_binom(n, c1)

    p_obs = log_p(a)
    total = 0.0
    for x in range(max(0, c1 - (n - r1)), min(r1, c1) + 1):
        lx = log_p(x)
        if lx <= p_obs + 1e-9:
            total += math.exp(lx)
    return min(1.0, total)


def chi2_sf(x: float, df: int) -> float:
    """P(Chi2_df >= x) = Q(df/2, x/2), regularised upper incomplete gamma."""
    if df <= 0:
        return float("nan")
    if x <= 0:
        return 1.0
    a, xx = df / 2.0, x / 2.0
    if xx < a + 1.0:
        term = 1.0 / a
        s, k = term, a
        for _ in range(1000):
            if term <= 1e-15 * max(1.0, s):
                break
            k += 1.0
            term *= xx / k
            s += term
        p = s * math.exp(-xx + a * math.log(xx) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p))
    tiny = 1e-300
    b = xx + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    q = math.exp(-xx + a * math.log(xx) - math.lgamma(a)) * h
    return max(0.0, min(1.0, q))


def chi2_test(observed: list[list[int]]) -> tuple[float, float, bool]:
    """Chi-square test of independence; Yates correction clamped >= 0 for 2x2."""
    if not observed or not observed[0]:
        return (float("nan"), 1.0, False)
    rows = len(observed)
    cols = len(observed[0])
    rt = [sum(r) for r in observed]
    ct = [sum(observed[r][c] for r in range(rows)) for c in range(cols)]
    n = sum(rt)
    if n == 0 or rows < 2 or cols < 2:
        return (float("nan"), 1.0, False)
    yates = (rows == 2 and cols == 2)
    chi2 = 0.0
    for r in range(rows):
        for c in range(cols):
            exp = rt[r] * ct[c] / n
            if exp <= 0:
                continue
            dev = max(0.0, abs(observed[r][c] - exp) - (0.5 if yates else 0.0))
            chi2 += dev * dev / exp
    return (chi2, chi2_sf(chi2, (rows - 1) * (cols - 1)), yates)


def ranks(vals: list[float]) -> list[float]:
    """Midrank transformation (average ranks for ties)."""
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    r = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def mann_whitney_u(x: list[float], y: list[float]) -> tuple[float, float]:
    """Two-sided Mann-Whitney U (tie-corrected normal approximation)."""
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return (float("nan"), float("nan"))
    allv = x + y
    n = nx + ny
    r = ranks(allv)
    rx = sum(r[:nx])
    u1 = rx - nx * (nx + 1) / 2.0
    mu = nx * ny / 2.0
    tc = Counter(allv)
    tie_term = sum(c ** 3 - c for c in tc.values() if c > 1)
    var = (nx * ny / 12.0) * ((n + 1) - tie_term / (n * (n - 1))) if n > 1 else 0.0
    if var <= 0:
        return (u1, 1.0)
    z = max(0.0, abs(u1 - mu) - 0.5) / math.sqrt(var)
    return (u1, math.erfc(z / math.sqrt(2.0)))


def spearman(x: list[float], y: list[float], perms: int = N_PERMS) -> tuple[float, float]:
    """Spearman rho with seeded two-sided permutation p-value."""
    if len(x) != len(y) or len(x) < 3:
        return (float("nan"), float("nan"))
    rx, ry = ranks(x), ranks(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    dx = [a - mx for a in rx]
    dy = [b - my for b in ry]
    den = math.sqrt(sum(a * a for a in dx) * sum(b * b for b in dy))
    if den == 0:
        return (float("nan"), float("nan"))
    num_obs = sum(a * b for a, b in zip(dx, dy))
    rho = num_obs / den
    rng = random.Random(RNG_SEED)
    dy2 = dy[:]
    target = abs(num_obs) * (1.0 - 1e-12)
    count = 0
    for _ in range(perms):
        rng.shuffle(dy2)
        num2 = sum(a * b for a, b in zip(dx, dy2))
        if abs(num2) >= target:
            count += 1
    return (rho, (count + 1) / (perms + 1))


def kruskal_wallis(groups: list[list[float]]) -> tuple[float, float]:
    """Kruskal-Wallis H with chi-square approximation (tie-corrected)."""
    groups = [g for g in groups if g]
    k = len(groups)
    if k < 2 or sum(len(g) for g in groups) < 3:
        return (float("nan"), float("nan"))
    allv = [v for g in groups for v in g]
    r = ranks(allv)
    n = len(allv)
    idx = 0
    h = 0.0
    for g in groups:
        m = len(g)
        rsum = sum(r[idx : idx + m])
        idx += m
        h += rsum * rsum / m
    h = 12.0 / (n * (n + 1)) * h - 3.0 * (n + 1)
    tc = Counter(allv)
    tie_term = sum(c ** 3 - c for c in tc.values() if c > 1)
    denom_tie = 1.0 - tie_term / (n ** 3 - n)
    if denom_tie <= 0:
        return (0.0, 1.0)
    h /= denom_tie
    return (h, chi2_sf(h, k - 1))


def cluster_bootstrap_ratio(
    counts_by_gene: dict[str, tuple[int, int]],
    n_boot: int = N_BOOT,
    seed: int = RNG_SEED,
) -> tuple[float, float, float, int, int, int]:
    """Variant-level pooled proportion with gene-cluster bootstrap 95% CI."""
    vals = [v for v in counts_by_gene.values() if v[1] > 0]
    ng = len(vals)
    tot_pos = sum(p for p, _ in vals)
    tot_n = sum(t for _, t in vals)
    if ng == 0 or tot_n == 0:
        return (float("nan"), float("nan"), float("nan"), 0, 0, 0)
    point = tot_pos / tot_n
    rng = random.Random(seed)
    means: list[float] = []
    for _ in range(n_boot):
        sp = st = 0
        for _ in range(ng):
            p, t = vals[rng.randrange(ng)]
            sp += p
            st += t
        if st > 0:
            means.append(sp / st)
    means.sort()
    lo = means[int(0.025 * len(means))]
    hi = means[min(int(0.975 * len(means)), len(means) - 1)]
    return (point, lo, hi, tot_pos, tot_n, ng)


def gene_prop_bootstrap(
    by_gene: dict[str, bool],
    n_boot: int = N_BOOT,
    seed: int = RNG_SEED,
) -> tuple[float, float, float, int, int]:
    """Gene-level proportion (>=1 event per gene, including False genes)."""
    vals = list(by_gene.values())
    ng = len(vals)
    npos = sum(1 for v in vals if v)
    if ng == 0:
        return (float("nan"), float("nan"), float("nan"), 0, 0)
    point = npos / ng
    rng = random.Random(seed)
    means = [
        sum(vals[rng.randrange(ng)] for _ in range(ng)) / ng
        for _ in range(n_boot)
    ]
    means.sort()
    lo = means[int(0.025 * n_boot)]
    hi = means[min(int(0.975 * n_boot), n_boot - 1)]
    return (point, lo, hi, npos, ng)


def compute_a1_pair(varset: list[dict], col: str) -> tuple[tuple, tuple]:
    """Compute (variant_cluster_boot, gene_prop_boot) for col == 'Y'."""
    g_counts: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    g_any: dict[str, bool] = {}
    for r in varset:
        g = r.get("gene_symbol", "")
        if not g:
            continue
        hit = (r.get(col) == "Y")
        g_counts[g][1] += 1
        if hit:
            g_counts[g][0] += 1
        g_any[g] = g_any.get(g, False) or hit
    vb = cluster_bootstrap_ratio({g: (v[0], v[1]) for g, v in g_counts.items()})
    gb = gene_prop_bootstrap(g_any)
    return vb, gb


# --------------------------------------------------------------------------
# I/O helpers
# --------------------------------------------------------------------------

def read_csv_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(rows)


def to_int(x) -> int:
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def warn_missing_cols(
    rows: list[dict], required: list[str], label: str, warnings_out: list[str]
) -> set[str]:
    if not rows:
        return set()
    present = set(rows[0].keys())
    missing = [c for c in required if c not in present]
    if missing:
        msg = f"SCHEMA WARNING [{label}]: missing columns {missing}"
        print(msg, file=sys.stderr)
        warnings_out.append(msg)
    return present


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    L: list[str] = []
    schema_warnings: list[str] = []
    w = L.append
    w("Stage 9 - comparative and statistical analysis")
    w("==============================================")
    w("")

    inv = read_csv_rows(PROJECT / "phase1_output" / "gene_inventory.csv")
    gene_meta = {r["gene_symbol"]: r for r in inv if r.get("gene_symbol")}
    varsum = read_csv_rows(PROJECT / "phase4_output" / "variant_summary.csv")
    genesum = read_csv_rows(PROJECT / "phase4_output" / "gene_summary.csv")
    varclean = read_csv_rows(PROJECT / "phase4b_output" / "variant_clean_summary.csv")
    rescue_genes = read_csv_rows(PROJECT / "phase6_output" / "gene_rescue_summary.csv")
    rescue_audit = read_csv_rows(PROJECT / "phase6_output" / "variant_rescue_audit.csv")
    stage7 = read_csv_rows(PROJECT / "phase7_output" / "stage7_candidates.csv")

    vc_cols = warn_missing_cols(
        varclean,
        [
            "gene_symbol",
            "mane_select_class_clean",
            "restricted_discordant",
            "isoform_discordant",
            "mitigation_cds_level",
            "mitigation_isoform_categories",
            "outcomes",
            "n_frameshift_clean",
            "mane_select_nmd",
            "nmd_discordant_restricted",
        ],
        "phase4b/variant_clean_summary.csv",
        schema_warnings,
    )
    warn_missing_cols(
        genesum,
        ["gene_symbol", "group", "n_variants", "n_transcripts_in_db"],
        "phase4/gene_summary.csv",
        schema_warnings,
    )
    warn_missing_cols(
        rescue_genes,
        [
            "gene_symbol",
            "variants_with_exon_hit",
            "variants_with_coding_exon_hit",
            "level1_only_variants",
            "level2_variants",
        ],
        "phase6/gene_rescue_summary.csv",
        schema_warnings,
    )
    warn_missing_cols(
        rescue_audit,
        [
            "variant_key",
            "primary_gene",
            "skip_gp_wt_ok",
            "l2_compact_ge50_wt_ok",
            "l2_compact_primary",
        ],
        "phase6/variant_rescue_audit.csv",
        schema_warnings,
    )

    l3_pairs = {
        (r.get("gene_symbol", ""), r.get("variant_key", ""))
        for r in stage7
        if r.get("level3_candidate") == "Y"
    }

    mfs_set: set[tuple[str, str]] = set()
    p4_tx = PROJECT / "phase4_output" / "transcript_consequences.csv"
    if p4_tx.exists():
        with p4_tx.open(newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                if (
                    r.get("mane_status") == "MANE_Select"
                    and r.get("consequence_class") == "frameshift"
                ):
                    mfs_set.add((r.get("variant_key", ""), r.get("gene_symbol", "")))
    elif rescue_audit:
        msg = (
            "SCHEMA WARNING: phase4_output/transcript_consequences.csv missing; "
            "MFS audit counts and Phase 4->4b gene drop check skipped."
        )
        print(msg, file=sys.stderr)
        schema_warnings.append(msg)

    # ---- A1 headline (gene-cluster bootstrap, variant-level & gene-level) ---
    w(f"A1. Headline statistics (gene-cluster bootstrap, {N_BOOT:,} resamples)")
    w("-" * 74)
    mane_fs = [r for r in varclean if r.get("mane_select_class_clean") == "frameshift"]

    a1_specs: list[tuple[str, list[dict], str]] = [
        ("Restricted CDS-only discordance (all clean)", varclean, "restricted_discordant"),
        ("Restricted CDS-only discordance (MANE-fs)", mane_fs, "restricted_discordant"),
    ]
    if "mitigation_cds_level" in vc_cols:
        a1_specs.append(("CDS-level mitigation (inframe, MANE-fs)", mane_fs, "mitigation_cds_level"))
    if "isoform_discordant" in vc_cols:
        a1_specs.append(("Isoform-level discordance (MANE-fs)", mane_fs, "isoform_discordant"))

    for label, varset, col in a1_specs:
        (vp, vlo, vhi, vpos, vn, ng), (gp, glo, ghi, gpos, gtot) = compute_a1_pair(varset, col)
        w(f"  {label}:")
        w(f"    variant-level (all)  : {vpos}/{vn} = {vp:.4f} (cluster 95% CI {vlo:.4f}-{vhi:.4f}; {ng} genes)")
        eval_rows = [r for r in varset if r.get(col) in ("Y", "N")]
        n_na = len(varset) - len(eval_rows)
        if n_na > 0:
            (evp, evlo, evhi, evpos, evn, eng), (egp, eglo, eghi, egpos, egtot) = compute_a1_pair(eval_rows, col)
            w(
                f"    variant-level (Y/N)  : {evpos}/{evn} = {evp:.4f} "
                f"(cluster 95% CI {evlo:.4f}-{evhi:.4f}; {eng} genes; NA excluded={n_na})"
            )
            w(f"    gene-level (Y/N)     : {egpos}/{egtot} = {egp:.3f} (95% CI {eglo:.3f}-{eghi:.3f})")
        else:
            w(f"    gene-level           : {gpos}/{gtot} = {gp:.3f} (95% CI {glo:.3f}-{ghi:.3f})")

    if "outcomes" in vc_cols and "mitigation_cds_level" in vc_cols:
        non_mit = [
            r for r in mane_fs
            if r.get("restricted_discordant") == "Y" and r.get("mitigation_cds_level") == "N"
        ]
        stop_only = start_only = both_sl = neither_sl = 0
        for r in non_mit:
            out_s = r.get("outcomes") or ""
            has_stop = "stop_lost" in out_s
            has_start = "start_lost" in out_s
            if has_stop and has_start:
                both_sl += 1
            elif has_stop:
                stop_only += 1
            elif has_start:
                start_only += 1
            else:
                neither_sl += 1
        w(
            f"  MANE-fs non-mitigating discordant (n={len(non_mit)}): "
            f"stop_lost_only={stop_only}, start_lost_only={start_only}, "
            f"both={both_sl}, neither={neither_sl}"
        )
        w("  Note: classified directly from 'outcomes'; Phase 4b 'start_lost_elsewhere' conflates stop_lost and start_lost.")

    if "mitigation_isoform_categories" in vc_cols and mane_fs:
        tok_counts: Counter[str] = Counter()
        combo_counts: Counter[str] = Counter()
        for r in mane_fs:
            raw = (r.get("mitigation_isoform_categories") or "").strip()
            combo_counts[raw or "(none)"] += 1
            if raw:
                for tok in {t.strip() for t in raw.split(";") if t.strip()}:
                    tok_counts[tok] += 1
        w("  Isoform mitigation tokens (MANE-fs, non-mutually-exclusive):")
        for k, v in tok_counts.most_common():
            w(f"    {k:<28}{v:7d} ({100*v/len(mane_fs):5.2f}%)")
        w("  Isoform mitigation combinations (MANE-fs, mutually exclusive):")
        for k, v in combo_counts.most_common():
            w(f"    {k:<32}{v:7d} ({100*v/len(mane_fs):5.2f}%)")
    w("")

    # ---- A2 exon class (RQ2) -----------------------------------------------
    w("A2. Exon class of frameshift variants (per variant, Phase 4)")
    w("-" * 74)
    ec = Counter(
        (r.get("exon_class_in_frameshift_tx") or "(none)")
        for r in varsum
        if r.get("frameshift_in_any_transcript") == "Y"
    )
    ec_tot = sum(ec.values())
    for k, v in ec.most_common():
        w(f"  {k:<24}{v:7d} ({100*v/max(ec_tot,1):5.1f}%)")
    w(f"  Total (Phase 4)         {ec_tot:7d}")
    w("")

    # ---- A3 NMD (RQ3) -------------------------------------------------------
    w("A3. NMD statistics (clean frameshift variants, Phase 4b)")
    w("-" * 74)
    fs_clean = [r for r in varclean if to_int(r.get("n_frameshift_clean", 0)) > 0]
    mfs_clean = [r for r in fs_clean if r.get("mane_select_class_clean") == "frameshift"]
    non_mfs_clean = [r for r in fs_clean if r.get("mane_select_class_clean") != "frameshift"]
    w(f"  Clean frameshift total (all tx)        : {len(fs_clean):7d} (Phase 4 - 4b drop = {ec_tot - len(fs_clean)})")
    w(f"  MANE_Select frameshifts                : {len(mfs_clean):7d}")
    mfs_nmd_tot = Counter((r.get("mane_select_nmd") or "NA") for r in mfs_clean)
    mfs_nmd_disc = Counter(
        (r.get("mane_select_nmd") or "NA")
        for r in mfs_clean
        if r.get("nmd_discordant_restricted") == "Y"
    )
    for k in sorted(mfs_nmd_tot):
        nt = mfs_nmd_tot[k]
        nd = mfs_nmd_disc[k]
        w(f"    {k:<20} {nt:7d} ({100*nt/max(len(mfs_clean),1):5.1f}%) | discordant={nd:5d} ({100*nd/max(nt,1):4.1f}%)")
    mfs_disc_sum = sum(mfs_nmd_disc.values())
    w(f"    {'MANE-fs discordant':<20} {mfs_disc_sum:7d}/{len(mfs_clean)} ({100*mfs_disc_sum/max(len(mfs_clean),1):4.1f}%)")
    nm_disc = sum(1 for r in non_mfs_clean if r.get("nmd_discordant_restricted") == "Y")
    w(f"  Non-MANE_Select frameshifts            : {len(non_mfs_clean):7d} | discordant={nm_disc:5d} ({100*nm_disc/max(len(non_mfs_clean),1):4.1f}%)")
    all_disc = sum(1 for r in fs_clean if r.get("nmd_discordant_restricted") == "Y")
    w(f"  All clean frameshifts discordant       : {all_disc:7d}/{len(fs_clean)} ({100*all_disc/max(len(fs_clean),1):4.1f}%)")
    if mfs_set:
        p4_mfs_genes = {g for _, g in mfs_set if g}
        p4b_mfs_genes = {r.get("gene_symbol", "") for r in mfs_clean if r.get("gene_symbol")}
        dropped_genes = sorted(p4_mfs_genes - p4b_mfs_genes)
        added_genes = sorted(p4b_mfs_genes - p4_mfs_genes)
        w(
            f"  Phase 4->4b MANE-fs gene reconciliation: P4={len(p4_mfs_genes)}, "
            f"P4b={len(p4b_mfs_genes)}, dropped={dropped_genes or 'none'}, "
            f"added={added_genes or 'none'}"
        )
    w("")

    # ---- A4 rescue by protocol group & mechanism tag (RQ4-RQ6) --------------
    w("A4. Candidate rescue by protocol group and mechanism tag")
    w("-" * 74)
    gene_group: dict[str, str] = {}
    for r in gene_meta.values():
        sym, grp = r.get("gene_symbol", ""), (r.get("group") or "").strip()
        if sym and grp:
            gene_group[sym] = grp
    for r in genesum:
        sym, grp = r.get("gene_symbol", ""), (r.get("group") or "").strip()
        if sym and grp:
            gene_group[sym] = grp
    tag_map = {
        sym: ((m.get("mechanism_tag_manual") or "").strip() or "uncurated")
        for sym, m in gene_meta.items()
    }

    strat: dict[str, dict] = defaultdict(
        lambda: {
            "genes": 0, "exon_hit_vars": 0, "coding_hit_vars": 0,
            "raw_l1_only": 0, "raw_l2": 0,
            "mfs_n": 0, "mfs_skip_gp": 0, "mfs_l2_compact": 0, "mfs_l2_primary": 0,
            "l3": 0,
        }
    )
    gene_rescue_l2: dict[str, float] = {}
    rescue_nvar: dict[str, int] = {}
    for g in rescue_genes:
        sym = g.get("gene_symbol", "")
        key = f"group {gene_group.get(sym, '?')} / {tag_map.get(sym, 'uncurated')}"
        s = strat[key]
        s["genes"] += 1
        nv = to_int(g.get("variants_with_exon_hit", 0))
        cv = to_int(g.get("variants_with_coding_exon_hit", 0))
        s["exon_hit_vars"] += nv
        s["coding_hit_vars"] += cv
        s["raw_l1_only"] += to_int(g.get("level1_only_variants", 0))
        s["raw_l2"] += to_int(g.get("level2_variants", 0))
        gene_rescue_l2[sym] = (to_int(g.get("level2_variants", 0)) / nv) if nv else 0.0
        rescue_nvar[sym] = nv

    mfs_gene_tot: Counter[str] = Counter()
    mfs_gene_skip: Counter[str] = Counter()
    mfs_gene_l2c: Counter[str] = Counter()
    if rescue_audit and mfs_set:
        for r in rescue_audit:
            sym = r.get("primary_gene", "")
            vk = r.get("variant_key", "")
            if (vk, sym) not in mfs_set:
                continue
            key = f"group {gene_group.get(sym, '?')} / {tag_map.get(sym, 'uncurated')}"
            s = strat[key]
            s["mfs_n"] += 1
            mfs_gene_tot[sym] += 1
            if r.get("skip_gp_wt_ok") == "Y":
                s["mfs_skip_gp"] += 1
                mfs_gene_skip[sym] += 1
            if r.get("l2_compact_ge50_wt_ok") == "Y":
                s["mfs_l2_compact"] += 1
                mfs_gene_l2c[sym] += 1
            if r.get("l2_compact_primary") == "Y":
                s["mfs_l2_primary"] += 1

    for sym, _ in l3_pairs:
        if sym in gene_rescue_l2:
            key = f"group {gene_group.get(sym, '?')} / {tag_map.get(sym, 'uncurated')}"
            strat[key]["l3"] += 1

    rows_a4 = []
    for k in sorted(strat):
        s = strat[k]
        skip_pct = f" ({100*s['mfs_skip_gp']/s['mfs_n']:.1f}%)" if s["mfs_n"] else ""
        l2c_pct = f" ({100*s['mfs_l2_compact']/s['mfs_n']:.2f}%)" if s["mfs_n"] else ""
        w(
            f"  {k:<32} genes={s['genes']:<4} exonV={s['exon_hit_vars']:<6} "
            f"codV={s['coding_hit_vars']:<6} rawL1only={s['raw_l1_only']:<6} rawL2={s['raw_l2']:<5} "
            f"MFS_n={s['mfs_n']:<6} MFS_skipGP={s['mfs_skip_gp']}{skip_pct} "
            f"MFS_L2comp={s['mfs_l2_compact']}{l2c_pct} MFS_L2prim={s['mfs_l2_primary']} L3={s['l3']}"
        )
        rows_a4.append({"stratum": k, **s})
    if not rescue_genes:
        w("  (phase6 outputs not found; A4 skipped)")
    elif l3_pairs:
        w(f"  Note: L3 counts unique (gene_symbol, variant_key) Stage 7 candidates (total={len(l3_pairs)}).")
    w("")

    # ---- A5 disease-category comparison (RQ8) -------------------------------
    w("A5. Disease-category comparison (per-gene rescue rates)")
    w("-" * 74)
    cat_map: dict[str, str] = {}
    curated = False
    for sym, m in gene_meta.items():
        cat = (m.get("disease_category_manual") or "").strip()
        if cat:
            curated = True
        cat_map[sym] = cat or f"uncurated / group {gene_group.get(sym, '?')}"

    cats_raw_l2: dict[str, list[float]] = defaultdict(list)
    cats_raw_l2_ge10: dict[str, list[float]] = defaultdict(list)
    cats_skip: dict[str, list[float]] = defaultdict(list)
    cats_l2c: dict[str, list[float]] = defaultdict(list)
    for sym, rate in gene_rescue_l2.items():
        nv = rescue_nvar.get(sym, 0)
        c = cat_map.get(sym, "uncurated")
        if nv > 0:
            cats_raw_l2[c].append(rate)
            if nv >= 10:
                cats_raw_l2_ge10[c].append(rate)
        mn = mfs_gene_tot.get(sym, 0)
        if mn > 0:
            cats_skip[c].append(mfs_gene_skip.get(sym, 0) / mn)
            cats_l2c[c].append(mfs_gene_l2c.get(sym, 0) / mn)

    for lbl, d in (
        ("raw L2 (exonV>=1)", cats_raw_l2),
        ("raw L2 (exonV>=10)", cats_raw_l2_ge10),
        ("MFS_skipGP (MFS_n>=1)", cats_skip),
        ("MFS_L2comp (MFS_n>=1)", cats_l2c),
    ):
        grps = [v for v in d.values() if len(v) >= 3]
        if len(grps) >= 2:
            h, p = kruskal_wallis(grps)
            w(f"  {lbl:<26} Kruskal-Wallis H={h:.3f}, p={p:.4g} ({len(grps)} categories, n>=3 genes)")
        else:
            w(f"  {lbl:<26} insufficient categories with >=3 genes")
    if not curated:
        w("  WARNING: disease_category_manual is not curated in gene_inventory.csv;")
        w("  re-run after Stage 1 curation for the final RQ8 comparison.")
    w("")

    # ---- A6 transcript diversity correlations -------------------------------
    w(f"A6. Transcript diversity correlations (Spearman, {N_PERMS:,} permutations)")
    w("-" * 74)
    a6_rows = []
    for subset_lbl, min_nv in (("all_genes", 1), ("n_variants>=10", 10)):
        nvar_l, ntx_l, l2_l = [], [], []
        ntx_mfs, skip_mfs, l2c_mfs = [], [], []
        for g in genesum:
            nv = to_int(g.get("n_variants", 0))
            nt = to_int(g.get("n_transcripts_in_db", 0))
            sym = g.get("gene_symbol", "")
            if nv >= min_nv and nt > 0:
                nvar_l.append(float(nv))
                ntx_l.append(float(nt))
                l2_l.append(gene_rescue_l2.get(sym, 0.0))
            mn = mfs_gene_tot.get(sym, 0)
            if mn >= min_nv and nt > 0:
                ntx_mfs.append(float(nt))
                skip_mfs.append(mfs_gene_skip.get(sym, 0) / mn)
                l2c_mfs.append(mfs_gene_l2c.get(sym, 0) / mn)

        if len(nvar_l) >= 10:
            rho1, p1 = spearman(ntx_l, nvar_l)
            rho2, p2 = spearman(ntx_l, l2_l)
            w(f"  [{subset_lbl}, n={len(nvar_l)}] tx_count vs n_variants     : rho={rho1:.3f}, p={p1:.4g}")
            w(f"  [{subset_lbl}, n={len(nvar_l)}] tx_count vs raw_L2_rate    : rho={rho2:.3f}, p={p2:.4g}")
            a6_rows.append({"subset": subset_lbl, "pair": "tx_count_vs_n_variants", "n_genes": len(nvar_l), "rho": rho1, "perm_p": p1})
            a6_rows.append({"subset": subset_lbl, "pair": "tx_count_vs_raw_l2_rate", "n_genes": len(nvar_l), "rho": rho2, "perm_p": p2})
        else:
            w(f"  [{subset_lbl}] insufficient genes ({len(nvar_l)} < 10) for Phase 4 correlations")

        if len(ntx_mfs) >= 10:
            rho3, p3 = spearman(ntx_mfs, skip_mfs)
            rho4, p4 = spearman(ntx_mfs, l2c_mfs)
            w(f"  [{subset_lbl}, n={len(ntx_mfs)}] tx_count vs MFS_skipGP_rate: rho={rho3:.3f}, p={p3:.4g}")
            w(f"  [{subset_lbl}, n={len(ntx_mfs)}] tx_count vs MFS_L2comp_rate: rho={rho4:.3f}, p={p4:.4g}")
            a6_rows.append({"subset": subset_lbl, "pair": "tx_count_vs_mfs_skip_gp_rate", "n_genes": len(ntx_mfs), "rho": rho3, "perm_p": p3})
            a6_rows.append({"subset": subset_lbl, "pair": "tx_count_vs_mfs_l2comp_rate", "n_genes": len(ntx_mfs), "rho": rho4, "perm_p": p4})

    w(f"  Note: minimum resolvable permutation p = 1/{N_PERMS + 1:,} ({1/(N_PERMS + 1):.4g});")
    w("  report floor hits as p < 0.001. Transcript diversity correlates with gene")
    w("  length and exon count; treat correlations as descriptive rather than causal.")

    if schema_warnings:
        w("")
        w("Schema warnings:")
        for sw in schema_warnings:
            w(f"  - {sw}")
    w("")

    (OUT_DIR / "stats_report.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    if rows_a4:
        write_csv(OUT_DIR / "a4_rescue_by_group.csv", rows_a4, list(rows_a4[0].keys()))

    cat_rows = []
    for k, vals in sorted(cats_raw_l2.items()):
        sv = sorted(vals)
        sk_v = sorted(cats_skip.get(k, []))
        lc_v = sorted(cats_l2c.get(k, []))
        cat_rows.append({
            "category": k,
            "n_genes": len(sv),
            "mean_raw_l2_rate": sum(sv) / len(sv),
            "median_raw_l2_rate": quantile(sv, 0.5),
            "iqr_lo_raw_l2": quantile(sv, 0.25),
            "iqr_hi_raw_l2": quantile(sv, 0.75),
            "mfs_n_genes": len(sk_v),
            "median_mfs_skip_gp_rate": quantile(sk_v, 0.5) if sk_v else "",
            "median_mfs_l2comp_rate": quantile(lc_v, 0.5) if lc_v else "",
        })
    if cat_rows:
        write_csv(OUT_DIR / "a5_category_table.csv", cat_rows, list(cat_rows[0].keys()))
    if a6_rows:
        write_csv(OUT_DIR / "a6_diversity_correlations.csv", a6_rows, list(a6_rows[0].keys()))

    print("\n".join(L))
    print(f"\n  outputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()