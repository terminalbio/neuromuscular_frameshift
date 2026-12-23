#!/usr/bin/env python3
"""
Phase 4 explain-variant: show exactly how one variant was reconstructed on one transcript
=========================================================================================
Reads the existing caches (no rerun of Phase 4) and prints, step by step, the transcript model
at the variant, the wild-type and mutant sequence around the edit and around the CDS end, the
codon-by-codon translation, and the final call. With --vep-live it also asks Ensembl VEP for the
same variant and prints VEP's own codon / amino-acid / HGVS fields for that transcript, so the two
views can be compared directly.

Usage:
    python phase4_explain_variant.py --variant 11:95835290:TTA:T --transcript ENST00000346299
    python phase4_explain_variant.py --variant 17:31221961:T:TTTAAATTTTATTTTGTATTTTTGTC \\
        --transcript ENST00000431387 --vep-live
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase4_transcript_consequences as P   # noqa: E402


def codons(seq: str) -> str:
    return " ".join(seq[i:i + 3] for i in range(0, len(seq), 3))


def aa_of(seq: str) -> str:
    return "".join(P.CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", required=True, help="GRCh38 key chrom:pos:ref:alt")
    ap.add_argument("--transcript", required=True)
    ap.add_argument("--vep-live", action="store_true")
    args = ap.parse_args()

    m = P.KEY_RE.match(args.variant)
    if not m:
        sys.exit("variant must look like 11:95835290:TTA:T")
    chrom, pos, ref, alt = m["chrom"], int(m["pos"]), m["ref"], m["alt"]
    tid = args.transcript

    tx_rows = P.read_csv(P.TX_CSV)
    t = next((r for r in tx_rows if r["transcript_id"] == tid), None)
    if t is None:
        sys.exit(f"{tid} not in Phase 2 transcript table")
    gene = t["gene_symbol"]
    data = json.loads((P.TX_CACHE_DIR / f"{gene}.json").read_text(encoding="utf-8"))
    tx = next(x for x in data["Transcript"] if x["id"] == tid)
    gchrom = str(data.get("seq_region_name", ""))
    model = P.build_model(tx, gchrom)
    cds = P.load_cds_cache().get(tid)
    rec = P.load_utr_cache().get(tid)
    utr3 = rec["utr3"] if rec else None
    if model is None:
        sys.exit("no exon/translation model for this transcript")
    if cds is None:
        sys.exit("CDS sequence of this transcript is not cached; run Phase 4 first")
    pad, core = P.split_pad(cds)
    note = ""
    if model["cds_total"] != len(core) and rec:
        new = P.refit_model(tx, gchrom, rec["u5"], len(core), rec["cdna_len"])
        if new:
            model, note = new, "  (CDS geometry refit from cDNA)"

    p, r, a = P.normalise_variant(pos, ref, alt)
    lo, hi = P.footprint(p, r, a)
    V = {"key": args.variant, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "p": p, "r": r, "a": a, "lo": lo, "hi": hi}
    row = P.analyse(V, gene, t, model, cds, "", utr3, "exonic")
    labels, pcs = P.locate(model, lo, hi)

    print(f"{gene} {tid}  strand {'+' if model['strand'] == 1 else '-'}  protein_length {t['protein_length']}  "
          f"mane={t.get('mane_status') or '-'}{note}")
    print(f"variant {args.variant}")
    print(f"  normalised edit: genomic {p}: delete '{r}' insert '{a}'  (footprint {lo}-{hi}, net {len(a) - len(r):+d} nt)")
    print(f"  footprint overlaps: {sorted(set(labels))}  -> region={row['region']}, class={row['consequence_class']}")
    if row.get("consequence_note"):
        print(f"  note: {row['consequence_note']}")
    print(f"  Ensembl CDS: {len(cds)} nt (5' N pad {pad}), model CDS {model['cds_total']} nt; 3'UTR {'n/a' if utr3 is None else str(len(utr3)) + ' nt'}")

    if row["region"] == "cds" and row["consequence_class"] in ("frameshift", "inframe_indel", "stop_retained", "start_lost"):
        piece = next((pc for pc in pcs if pc["region"] == "cds"), None)
        mut, i0, ref_len = P.apply_edit(model, core, piece, p, r, a)
        print(f"\nedit in CDS coordinates: index {i0} (1-based {i0 + 1}), removes {ref_len} nt, inserts {len(mut) - len(core) + ref_len} nt")
        w = 15
        left = core[max(0, i0 - w):i0]
        print(f"  WT  : {left} [{core[i0:i0 + ref_len] or '-'}] {core[i0 + ref_len:i0 + ref_len + w]}")
        ins = mut[i0:i0 + (len(mut) - len(core) + ref_len)]
        print(f"  MUT : {left} [{ins or '-'}] {mut[i0 + len(ins):i0 + len(ins) + w]}")
        print("\nCDS end (WT vs mutant mRNA, | marks the end of the CDS as annotated; UTR follows):")
        print(f"  WT  : ...{core[-24:]} | {(utr3 or '')[:24]}")
        print(f"  MUT : ...{mut[-24:]} | {(utr3 or '')[:24]}   (mutant CDS length {len(mut)} nt)")
        wt_full = "N" * pad + core + (utr3 or "")
        mut_full = "N" * pad + mut + (utr3 or "")
        wt_aa, _ = P.translate(wt_full)
        mut_aa, mut_stop = P.translate(mut_full)
        f = row.get("first_changed_residue") or 0
        print(f"\ntranslation: WT protein {len(wt_aa)} aa; mutant {'stops after ' + str(len(mut_aa)) + ' aa' if mut_stop else 'no stop found (read ' + str(len(mut_aa)) + ' aa)'}")
        if f:
            k0 = max(1, int(f) - 3)
            end = min(len(mut_aa) + 1, int(f) + 20)
            print(f"  first changed residue {f}; WT  residues {k0}-{end}: {wt_aa[k0 - 1:end]}{'*' if len(wt_aa) < end else ''}")
            print(f"                                  MUT residues {k0}-{end}: {mut_aa[k0 - 1:end]}{'*' if (mut_stop and len(mut_aa) < end) else ''}")
            s0 = 3 * (k0 - 1)
            print(f"  WT  codons from {k0}: {codons(wt_full[s0:s0 + 3 * (end - k0 + 2)])}")
            print(f"  MUT codons from {k0}: {codons(mut_full[s0:s0 + 3 * (end - k0 + 2)])}")
    print(f"\nPhase 4 call: class={row['consequence_class']} hgvsp={row.get('predicted_hgvsp') or '-'} "
          f"new_stop_residue={row.get('new_stop_residue') or '-'} altered_length={row.get('predicted_altered_protein_length') or '-'} "
          f"ptc_type={row.get('ptc_type') or '-'} nmd={row.get('nmd_prediction')} ({row.get('nmd_reason') or '-'})")

    vc = P.load_vep_cache().get(args.variant, [])
    for tc in vc:
        if tc.get("transcript_id") == tid:
            print(f"cached VEP : terms={tc.get('consequence_terms')} hgvsp={tc.get('hgvsp')} cds_start={tc.get('cds_start')}")

    if args.vep_live:
        s = P.make_session()
        resp = s.post(f"{P.ENSEMBL_REST}/vep/human/region",
                      json={"variants": [P.vep_line(args.variant)], **P.VEP_OPTIONS, "shift_3prime": 0}, timeout=P.REQUEST_TIMEOUT)
        print(f"\nVEP live: HTTP {resp.status_code}")
        if resp.ok:
            for rec_ in resp.json():
                print(f"  allele_string={rec_.get('allele_string')} start={rec_.get('start')} end={rec_.get('end')} strand={rec_.get('strand')}")
                for tc in rec_.get("transcript_consequences", []):
                    if tc.get("transcript_id") == tid:
                        for k in ("consequence_terms", "impact", "exon", "intron", "cds_start", "cds_end", "protein_start",
                                  "protein_end", "codons", "amino_acids", "hgvsc", "hgvsp", "variant_allele"):
                            print(f"    {k}: {tc.get(k)}")
        else:
            print("  " + resp.text[:300])


if __name__ == "__main__":
    main()
