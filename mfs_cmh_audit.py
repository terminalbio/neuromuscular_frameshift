import csv
import math
import pathlib
from collections import Counter, defaultdict


def cmh(rows, name, base_fn, pos_fn):
    gn = lambda r: r["p3_sources"] == "gnomad" and r["gnomad_pass_any"] == "Y"
    cv = lambda r: r["p3_sources"] == "clinvar" and r["clinvar_sig_bucket"] == "Pathogenic_LP"
    st = defaultdict(lambda: [0, 0, 0, 0])
    for r in rows:
        if not base_fn(r):
            continue
        is_gn, is_cv = gn(r), cv(r)
        if not (is_gn or is_cv):
            continue
        cell = st[r["gene_symbol"]]
        hit = pos_fn(r)
        if is_gn:
            cell[0 if hit else 1] += 1
        else:
            cell[2 if hit else 3] += 1
    ps = [(a, b, c, d, a + b + c + d) for a, b, c, d in st.values() if (a + b) > 0 and (c + d) > 0]
    g1, g0 = sum(x[0] for x in ps), sum(x[1] for x in ps)
    c1, c0 = sum(x[2] for x in ps), sum(x[3] for x in ps)
    num = sum(a * d / n for a, b, c, d, n in ps)
    den = sum(b * c / n for a, b, c, d, n in ps)
    e_a = sum((a + b) * (a + c) / n for a, b, c, d, n in ps)
    v_a = sum((a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1)) for a, b, c, d, n in ps if n > 1)
    if not ps or (num == 0 and den == 0):
        or_s, ci_s = "NA", "[NA]"
    elif den == 0:
        or_s, ci_s = "inf", "[NA]"
    else:
        or_v = num / den
        or_s = f"{or_v:.2f}"
        if num > 0:
            d_s = sum((a * d) * (a + d) / (n * n) for a, b, c, d, n in ps)
            e_s = sum(((a * d) * (b + c) + (b * c) * (a + d)) / (n * n) for a, b, c, d, n in ps)
            f_s = sum((b * c) * (b + c) / (n * n) for a, b, c, d, n in ps)
            se = math.sqrt(d_s / (2 * num * num) + e_s / (2 * num * den) + f_s / (2 * den * den))
            ci_s = f"[{math.exp(math.log(or_v) - 1.96 * se):.2f}-{math.exp(math.log(or_v) + 1.96 * se):.2f}]"
        else:
            ci_s = "[NA]"
    chi = (max(0.0, abs(g1 - e_a) - 0.5) ** 2) / v_a if v_a > 0 else 0.0
    p = math.erfc(math.sqrt(chi / 2.0)) if v_a > 0 else 1.0
    gn_pct = (100 * g1 / (g1 + g0)) if (g1 + g0) else 0.0
    cv_pct = (100 * c1 / (c1 + c0)) if (c1 + c0) else 0.0
    print(f"{name:32s} gn={g1:5d}/{g1+g0:<5d} ({gn_pct:4.2f}%) cv={c1:5d}/{c1+c0:<5d} ({cv_pct:4.2f}%)  CMH_OR={or_s:>5s} {ci_s:14s} p={p:.2e} k={len(ps)}")


with open("synthesis_output/master_variant_synthesis.csv", encoding="utf-8-sig") as fh:
    rows = list(csv.DictReader(fh))

mfs = lambda r: r["is_mane_fs"] == "Y"
sup = lambda r: r["p6b_best_status"] == "observed_supported"
all_cod = lambda r: r["p6_best_level"] not in ("", "NA", "na", "none")

print("p6_best_level (all / MFS=Y):",
      dict(Counter(r["p6_best_level"] for r in rows)),
      "/", dict(Counter(r["p6_best_level"] for r in rows if mfs(r))))

print("\n--- GENE-STRATIFIED CMH (gnomAD-only PASS vs ClinVar-only P/LP) ---")
cmh(rows, "ALL_cod  | skip_gp_wt_ok",    all_cod, lambda r: r["skip_gp_wt_ok"] == "Y")
cmh(rows, "ALL_cod  | l2_compact_prim",  all_cod, lambda r: r["l2_compact_primary"] == "Y")
cmh(rows, "MFS=Y    | skip_gp_wt_ok",    mfs,     lambda r: r["skip_gp_wt_ok"] == "Y")
cmh(rows, "MFS=Y    | skip_mane_wt_ok",  mfs,     lambda r: r["skip_mane_wt_ok"] == "Y")
cmh(rows, "MFS=Y    | l2_compact_wt_ok", mfs,     lambda r: r["l2_compact_wt_ok"] == "Y")
cmh(rows, "MFS=Y    | l2_compact_prim",  mfs,     lambda r: r["l2_compact_primary"] == "Y")
cmh(rows, "MFS=Y    | l2_compact+GTEx",  mfs,     lambda r: r["l2_compact_wt_ok"] == "Y" and sup(r))
cmh(rows, "MFS=Y    | l2_prim+GTEx",     mfs,     lambda r: r["l2_compact_primary"] == "Y" and sup(r))
cmh(rows, "MFS=Y    | l2_mane",          mfs,     lambda r: r["l2_mane"] == "Y")

print("\n--- MANE-ABSENT GENES (p4b_mane_class) ---")
for g in ("SELENON", "ORAI1", "VMA21"):
    print(f"  {g}:", dict(Counter(r["p4b_mane_class"] for r in rows if r["gene_symbol"] == g)))

print("\n--- MFS=Y MISSING FROM p6 (top 10 genes) ---")
print(" ", Counter(r["gene_symbol"] for r in rows if mfs(r) and not all_cod(r)).most_common(10))

print("\n--- GYG1 3:149024271:TG:T (Phase 6 vs 6b vs 7 vs 8) ---")
for r in rows:
    if r["variant_key"] == "3:149024271:TG:T":
        print("  master:", {k: r[k] for k in ("gene_symbol","p6_best_level","p6_routes","l2_compact_primary","p6b_n_events","p6b_best_status","p6b_best_route","p6b_skm_r","p6b_skm_psi","p7_domain_status","p7_level3_candidate","p8_max_delta","p8_top_type")})
p6_path = pathlib.Path("phase6_output/rescue_candidates_enriched.csv")
if p6_path.exists():
    with open(p6_path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if "149024271" in str(r.values()):
                print("  p6_enriched:", {k: v for k, v in r.items() if v})

print("\n--- Stage 3 post-patch check (MFS=Y) ---")
print("  buckets:", dict(Counter(r["clinvar_sig_bucket"] for r in rows if mfs(r))))
print("  stars  :", dict(Counter(r["clinvar_star_bucket"] for r in rows if mfs(r))))