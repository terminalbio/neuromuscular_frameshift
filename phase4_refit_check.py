#!/usr/bin/env python3
"""
Phase 4 refit check - why do some transcripts still have cds_length_mismatch?
=============================================================================
Reads only existing caches (no rerun of Phase 4 needed):
    phase2_output/transcript_reference.csv, phase2_output/cache/<GENE>.json
    phase4_output/cache/cds_cache.jsonl, phase4_output/cache/utr3_cache.jsonl

For every transcript whose Phase 2 CDS model length differs from the Ensembl CDS length it
reports which stage of the cDNA refit failed, with the numbers involved:

    cdna_not_fetched          no cDNA record at all (fetch failed / never requested)
    old_cache_format          record from before the refit code (no 5'UTR length stored)
    cds_not_found_in_cdna     the Ensembl CDS is not a substring of the Ensembl cDNA
    exon_sum_ne_cdna_len      exon lengths in the Phase 2 cache do not add up to the cDNA length
    refit_should_work         everything is consistent but a refit still returned nothing (bug)
    refit_ok                  would be fixed by the refit (rerun Phase 4)

Optional: --fetch-examples N downloads the cDNA of N failing transcripts and looks inside
(start/end anchors of the CDS inside the cDNA, implied length, number of differing bases).

Usage:
    python phase4_refit_check.py
    python phase4_refit_check.py --fetch-examples 6
Output: phase4_output/phase4_refit_check.txt (also printed)
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase4_transcript_consequences as P   # noqa: E402


def lcp(a: str, b: str) -> int:
    n = min(len(a), len(b))
    i = 0
    while i < n and a[i] == b[i]:
        i += 1
    return i


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch-examples", type=int, default=0)
    args = ap.parse_args()

    tx_rows = P.read_csv(P.TX_CSV)
    info = {r["transcript_id"]: r for r in tx_rows}
    cds = P.load_cds_cache()
    raw: dict[str, dict] = {}
    if P.UTR_CACHE.exists():
        with P.UTR_CACHE.open(encoding="utf-8") as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                    raw[rec["id"]] = rec
                except (ValueError, KeyError):
                    continue
    print(f"{len(cds)} CDS sequences cached; {len(raw)} cDNA records cached "
          f"({sum(1 for r in raw.values() if r.get('ok'))} ok)")

    gene_json: dict[str, dict] = {}
    cats: Counter = Counter()
    diffs: dict[str, Counter] = defaultdict(Counter)
    examples: dict[str, list] = defaultdict(list)
    matched = 0
    for tid, seq in cds.items():
        t = info.get(tid)
        if not t:
            continue
        g = t["gene_symbol"]
        if g not in gene_json:
            f = P.TX_CACHE_DIR / f"{g}.json"
            gene_json[g] = {x["id"]: x for x in json.loads(f.read_text(encoding="utf-8")).get("Transcript", [])} if f.exists() else {}
            gene_json[g]["__chrom__"] = ""
        tx = gene_json[g].get(tid)
        if tx is None:
            cats["no_phase2_cache_entry"] += 1
            continue
        model = P.build_model(tx, "")
        if model is None:
            cats["no_model(no translation/exons)"] += 1
            continue
        if model["cds_total"] == len(seq):
            matched += 1
            continue
        exon_sum = sum(int(e["end"]) - int(e["start"]) + 1 for e in tx.get("Exon") or [])
        rec = raw.get(tid)
        pl = int(t["protein_length"]) if t.get("protein_length") else None
        d = model["cds_total"] - len(seq)
        base = (f"{g} {tid} mane={t.get('mane_status') or '-'} model={model['cds_total']} cds={len(seq)} diff={d} "
                f"3L+3={3 * pl + 3 if pl else '?'} exon_sum={exon_sum} strand={model['strand']} "
                f"cds_start={seq[:3]} cds_end={seq[-3:]}")
        if rec is None:
            cat = "cdna_not_fetched"
        elif "u5" not in rec:
            cat = "old_cache_format"
        elif not rec.get("ok"):
            cat = "cds_not_found_in_cdna"
            base += f" cdna_len={rec.get('cdna_len')}"
        elif exon_sum != rec["cdna_len"]:
            cat = "exon_sum_ne_cdna_len"
            base += f" cdna_len={rec['cdna_len']} exon_minus_cdna={exon_sum - rec['cdna_len']}"
        else:
            m = P.refit_model(tx, "", rec["u5"], len(seq), rec["cdna_len"])
            cat = "refit_ok" if m else "refit_should_work"
            base += f" u5={rec['u5']} cdna_len={rec['cdna_len']}"
        cats[cat] += 1
        diffs[cat][d] += 1
        examples[cat].append((tid, base))

    L = [f"transcripts with a CDS cached: {len(cds)}; model length == Ensembl CDS: {matched}",
         f"length mismatches by cause: " + ", ".join(f"{k}={v}" for k, v in cats.most_common()), ""]
    for cat, ex in examples.items():
        L.append(f"-- {cat} ({cats[cat]} transcripts); model-minus-cds length diffs: "
                 + ", ".join(f"{k}:{v}" for k, v in diffs[cat].most_common(8)))
        seen_genes = set()
        shown = 0
        for tid, b in ex:
            g = b.split()[0]
            if g in seen_genes and shown >= 3:
                continue
            seen_genes.add(g)
            L.append("     " + b)
            shown += 1
            if shown >= 8:
                break

    if args.fetch_examples:
        L.append("\n== inside look: cDNA of failing transcripts ==")
        bad = [tid for cat in ("cds_not_found_in_cdna", "exon_sum_ne_cdna_len", "cdna_not_fetched", "old_cache_format")
               for tid, _ in examples.get(cat, [])][: args.fetch_examples]
        if bad:
            s = P.make_session()
            resp = s.post(f"{P.ENSEMBL_REST}/sequence/id", json={"ids": bad, "type": "cdna"}, timeout=P.REQUEST_TIMEOUT)
            time.sleep(0.2)
            if resp.status_code != 200:
                L.append(f"  fetch failed: HTTP {resp.status_code} {resp.text[:200]}")
            else:
                for e in resp.json():
                    tid, cdna = e["id"], e["seq"].upper()
                    seq = cds[tid]
                    k = 40
                    i0 = cdna.find(seq[:k])
                    i1 = cdna.find(seq[-k:])
                    full = cdna.find(seq)
                    implied = (i1 + k - i0) if (i0 >= 0 and i1 >= 0) else None
                    mism = None
                    if i0 >= 0 and implied == len(seq):
                        window = cdna[i0:i0 + len(seq)]
                        mism = sum(1 for a, b in zip(window, seq) if a != b)
                    L.append(f"  {tid}: cdna_len={len(cdna)} cds_len={len(seq)} full_substring={full >= 0} "
                             f"start_anchor_at={i0} end_anchor_at={i1} implied_cds_len={implied} "
                             f"differing_bases_if_same_length={mism} common_prefix_with_cdna@start={lcp(seq, cdna[i0:]) if i0 >= 0 else 'n/a'}")
                L.append("  reading: implied_cds_len != cds_len => the Ensembl CDS and cDNA disagree in length (indel);")
                L.append("  same length with differing bases => sequence edits; anchors not found => CDS is not part of this cDNA.")

    text = "\n".join(L) + "\n"
    P.OUT_DIR.mkdir(exist_ok=True)
    (P.OUT_DIR / "phase4_refit_check.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
