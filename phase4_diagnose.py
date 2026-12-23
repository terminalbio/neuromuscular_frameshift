#!/usr/bin/env python3
"""
Phase 4 diagnostics (streaming; safe for >1M rows)
==================================================
Reads phase4_output/ and writes phase4_output/phase4_diagnostics.txt (also printed).

Usage:  python phase4_diagnose.py
"""

from __future__ import annotations

import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parent / "phase4_output"
MM_RE = re.compile(r"cds_length_mismatch\(exon_model=(\d+);ensembl_cds=(\d+)\)")
PAD_RE = re.compile(r"pad=(\d+)")
REFIT_RE = re.compile(r"refit=([a-z_]+)")
WT_RE = re.compile(r"warn\(stop=(\w+);start=(\w+);len=(\d+)vs(\w+)\)")


def raise_csv_field_limit() -> None:
    lim = sys.maxsize
    while True:
        try:
            csv.field_size_limit(lim)
            return
        except OverflowError:
            lim //= 10


def stream(name: str):
    p = OUT / name
    if not p.exists():
        raise SystemExit(f"{p} not found - run phase4_transcript_consequences.py first")
    with p.open(newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh)


def top(counter: Counter, n: int = 10) -> str:
    return ", ".join(f"{k}={v}" for k, v in counter.most_common(n)) or "none"


def main() -> None:
    raise_csv_field_limit()
    cls_total = Counter()
    cls_gene = defaultdict(Counter)
    len_mm: dict[str, dict] = {}
    tx_cds = Counter()
    tx_mm = Counter()
    tx_meta: dict[str, tuple[str, str, str]] = {}
    var_cds = Counter()
    var_mm = Counter()
    ref_examples: list[str] = []
    wt_pat = Counter()
    wt_tx = Counter()
    wt_ex: dict[str, tuple[str, str]] = {}
    nostop_utr = Counter()
    nostop_gene = Counter()
    nostop_late = 0
    nostop_n = 0
    sl_nostop_gene = Counter()
    sl_nostop_n = 0
    recon = Counter()
    edge_n = 0
    edge_gene = Counter()
    ptc_fs = Counter()
    ptc_sl = Counter()
    sl_gene = Counter()
    xl_gene = Counter()
    sr_gene = Counter()
    ok5 = 0
    vep = Counter()
    vep_ex = defaultdict(list)

    for r in stream("transcript_consequences.csv"):
        c, g, tid, vk = r["consequence_class"], r["gene_symbol"], r["transcript_id"], r["variant_key"]
        vg = (vk, g)
        cls_total[c] += 1
        cls_gene[g][c] += 1
        recon[r.get("model_reconciliation", "") or "none"] += 1
        tx_meta.setdefault(tid, (g, r["mane_status"], r.get("model_reconciliation", "")))

        if r["region"] == "cds":
            tx_cds[tid] += 1
            var_cds[vg] += 1
        if r.get("ref_check") == "mismatch":
            tx_mm[tid] += 1
            var_mm[vg] += 1
            if len(ref_examples) < 8:
                ref_examples.append(f"{vk[:40]} {g} {tid} {r['consequence_note'][:110]}")

        note = r.get("consequence_note", "")
        m = MM_RE.search(note)
        if m:
            pm = PAD_RE.search(note)
            pad_nt = int(pm[1]) if pm else int(r.get("cds_5prime_pad_nt") or 0)
            e = len_mm.setdefault(
                tid,
                {"gene": g, "mane": r["mane_status"], "plen": r["wt_protein_length"],
                 "model": int(m[1]), "ens": int(m[2]), "pad": pad_nt, "rows": 0},
            )
            e["rows"] += 1
            rm = REFIT_RE.search(note)
            e["refit"] = rm[1] if rm else "n/a"

        wc = r.get("wt_translation_check", "")
        if wc.startswith("ok_start_not_ATG"):
            ok5 += 1
        elif wc.startswith("warn"):
            mm = WT_RE.match(wc)
            pats = []
            if mm:
                if mm[1] != "True":
                    pats.append("no_stop_codon")
                if mm[4] not in ("None", mm[3]):
                    pats.append("protein_length_differs")
                if mm[2] != "ATG":
                    pats.append("start_not_ATG")
            key = "+".join(pats) or "other"
            wt_pat[key] += 1
            wt_tx[tid] += 1
            wt_ex.setdefault(key, (tid, wc))

        if c == "frameshift":
            ptc_fs[r.get("ptc_type", "")] += 1
            if not r.get("new_stop_residue"):
                nostop_n += 1
                nostop_utr["utr3_available=" + r.get("utr3_available", "?")] += 1
                nostop_gene[g] += 1
                try:
                    if r.get("cds_position") and r.get("wt_protein_length"):
                        if int(r["cds_position"]) > 2 * int(r["wt_protein_length"]):
                            nostop_late += 1
                except ValueError:
                    pass
        elif c == "stop_lost":
            xl_gene[g] += 1
            ptc_sl[r.get("ptc_type", "")] += 1
            if not r.get("new_stop_residue"):
                sl_nostop_n += 1
                sl_nostop_gene[g] += 1
        elif c == "stop_retained":
            sr_gene[g] += 1
        elif c == "start_lost":
            sl_gene[g] += 1

        if r.get("edge_insertion") == "Y":
            edge_n += 1
            edge_gene[g] += 1

        v = r.get("vep_concordance", "")
        if v:
            k = re.sub(r"\d+", "N", v)
            vep[k] += 1
            if k.startswith("disagree") and len(vep_ex[k]) < 3:
                vep_ex[k].append(
                    f"{vk[:40]} {tid} own={r['predicted_hgvsp'] or c} vep={r['vep_hgvsp'] or '-'}"
                )

    var = {r["variant_key"] + "|" + r["gene_symbol"]: r for r in stream("variant_summary.csv")}
    L: list[str] = []
    w = L.append

    w("== 1. rows by consequence class ==")
    w("  " + top(cls_total, 20))
    w("  genes with most unreconstructable rows: "
      + top(Counter({g: cc["unreconstructable"] for g, cc in cls_gene.items() if cc["unreconstructable"]}), 12))

    w("\n== 2. cds_length_mismatch (remaining after refit) ==")
    cat = Counter()
    for e in len_mm.values():
        d = e["model"] - e["ens"]
        pl = int(e["plen"]) if e["plen"] else None
        ens_full = e["ens"] + e["pad"]
        ens_ok = bool(pl) and ens_full in (3 * pl, 3 * pl + 3)
        cat[
            ("model_shorter" if d < 0 else "model_longer")
            + (f"_{abs(d)}nt" if abs(d) <= 3 else "_>3nt")
            + ("|ensembl_plus_pad_matches_protein" if ens_ok else "|ensembl_not_matching_protein")
        ] += 1
    w(f"  transcripts affected: {len(len_mm)}; categories: {top(cat, 12)}")
    for tid, e in sorted(len_mm.items(), key=lambda kv: -kv[1]["rows"])[:12]:
        w(
            f"    {e['gene']} {tid} rows={e['rows']} mane={e['mane'] or '-'} "
            f"model={e['model']} ensembl_core={e['ens']} pad={e['pad']} "
            f"diff={e['model'] - e['ens']} plen={e['plen']}"
        )
    w("  refit status of those transcripts: " + top(Counter(e.get("refit", "n/a") for e in len_mm.values())))

    w("\n== 3. REF mismatches ==")
    tot_mm = sum(tx_mm.values())
    distinct_vk = len({vk for vk, _ in var_mm})
    w(f"  rows={tot_mm}; distinct transcripts={len(tx_mm)}; variant x gene pairs={len(var_mm)}; distinct variants={distinct_vk}")
    in_refit = sum(n for t, n in tx_mm.items() if tx_meta[t][2] == "cds_refit_from_cdna")
    in_legacy = sum(n for t, n in tx_mm.items() if tx_meta[t][2].startswith("cds_tail_extended"))
    w(f"  rows in refit transcripts (cds_refit_from_cdna): {in_refit} ({100 * in_refit / max(tot_mm, 1):.0f}%)")
    w(f"  rows in legacy transcripts (cds_tail_extended*): {in_legacy} ({100 * in_legacy / max(tot_mm, 1):.0f}%)")
    w(f"  rows in MANE Select transcripts: {sum(n for t, n in tx_mm.items() if tx_meta[t][1] == 'MANE_Select')}")
    allmm = sum(1 for vg, n in var_mm.items() if n == var_cds[vg])
    w(f"  variant x gene pairs mismatching on ALL CDS-evaluated tx: {allmm}; on only SOME: {len(var_mm) - allmm}")
    src = Counter(var[f"{vk}|{g}"]["sources"] for vk, g in var_mm if f"{vk}|{g}" in var)
    w(f"  mismatching variant x gene pairs by source: {top(src)}")
    w("  worst transcripts (mismatch rate; need >=3 mismatches):")
    ranked = sorted(((tx_mm[t] / tx_cds[t], t) for t in tx_mm if tx_mm[t] >= 3 and tx_cds[t]), reverse=True)[:12]
    for rate, t in ranked:
        g, mane, rc = tx_meta[t]
        w(f"    {g} {t} mismatch={tx_mm[t]}/{tx_cds[t]} cds rows ({100 * rate:.0f}%) mane={mane or '-'} recon={rc or 'no'}")
    w("  examples:")
    for e in ref_examples:
        w("    " + e)

    w("\n== 4. variants with NO frameshift on any transcript ==")
    nofs = [v for v in var.values() if v["frameshift_in_any_transcript"] == "N"]
    w(f"  total {len(nofs)}; genes: {top(Counter(v['gene_symbol'] for v in nofs), 10)}")
    rs = Counter()
    for v in nofs:
        if v["n_unreconstructable"] == v["n_transcripts"]:
            rs["all_transcripts_unreconstructable"] += 1
        elif v["n_unreconstructable"] != "0":
            rs["some_unreconstructable"] += 1
        elif v.get("n_stop_lost", "0") != "0":
            rs["stop_lost_only"] += 1
        elif v.get("n_inframe_indel", "0") != "0" or v.get("n_stop_retained", "0") != "0":
            rs["inframe_or_stop_retained"] += 1
        elif v["n_boundary"] != "0" and v["n_intronic"] == "0":
            rs["boundary_only"] += 1
        else:
            rs["intron/UTR/outside/other"] += 1
    w("  reasons: " + top(rs))
    w("  sources: " + top(Counter(v["sources"] for v in nofs)))

    w("\n== 5. WT translation warnings ==")
    w(f"  clean but start not ATG / 5'-incomplete: {ok5} rows")
    for k, n in wt_pat.most_common():
        w(f"  {k}: {n} rows, e.g. {wt_ex[k][0]} {wt_ex[k][1]}")
    w("  transcripts with most warnings: " + top(wt_tx, 8))

    w("\n== 6. no-stop rows even after reading into the 3'UTR ==")
    w(f"  frameshift rows: total {nostop_n}; by utr3 availability: {top(nostop_utr)}; in last third of CDS: {nostop_late}")
    w("  frameshift genes: " + top(nostop_gene, 10))
    w(f"  stop_lost rows:  total {sl_nostop_n}; genes: {top(sl_nostop_gene, 10)}")

    w("\n== 7. frameshift variants where MANE Select is not a frameshift ==")
    mn = Counter(
        v["mane_select_class"]
        for v in var.values()
        if v["frameshift_in_any_transcript"] == "Y"
        and v["mane_select_class"] not in ("frameshift", "no_mane_select")
    )
    w(f"  total {sum(mn.values())}: {top(mn, 12)}")
    fs_no_mane = sum(
        1 for v in var.values()
        if v["frameshift_in_any_transcript"] == "Y" and v["mane_select_class"] == "no_mane_select"
    )
    all_no_mane = sum(1 for v in var.values() if v["mane_select_class"] == "no_mane_select")
    w(f"  frameshift variants without a MANE Select: {fs_no_mane} (all variants without MANE Select: {all_no_mane})")

    w("\n== 8. reconciliation / edge insertions / PTC types / start-stop classes ==")
    w("  model_reconciliation rows: " + top(recon))
    w(f"  edge insertions treated as exonic: {edge_n} rows; genes: {top(edge_gene, 8)}")
    w("  ptc_type (frameshift): " + top(ptc_fs, 8))
    w("  ptc_type (stop_lost):  " + top(ptc_sl, 8))
    w("  start_lost rows by gene: " + top(sl_gene, 8))
    w("  stop_lost rows by gene:  " + top(xl_gene, 8))
    w("  stop_retained rows by gene: " + top(sr_gene, 8))

    w("\n== 9. exon class among frameshift variants ==")
    ec = Counter(v["exon_class_in_frameshift_tx"] or "(none)" for v in var.values())
    w("  " + top(ec))

    w("\n== 10. VEP cross-check ==")
    if not vep:
        w("  not run")
    for k, n in vep.most_common():
        w(f"  {k}: {n}")
    for k, ex in vep_ex.items():
        w(f"  -- {k}")
        for e in ex:
            w("     " + e)

    text = "\n".join(L) + "\n"
    (OUT / "phase4_diagnostics.txt").write_text(text, encoding="utf-8")
    print(text)
    print(f"written: {OUT / 'phase4_diagnostics.txt'}")


if __name__ == "__main__":
    main()