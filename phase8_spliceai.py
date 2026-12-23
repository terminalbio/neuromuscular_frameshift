#!/usr/bin/env python3
"""
Stage 8 - SpliceAI splice-alteration predictions (kept separate from Stage 4)
=============================================================================
Fixes vs original:
  - Auto-detects 'chr' prefix and valid contigs from <genome>.fai.
  - Validates alleles ([ACGTN]+, ref != alt), deduplicates, and sorts VCF.
  - Parses comma-separated multi-gene INFO/SpliceAI annotations safely.
  - Handles signed DP_* offsets accurately ('-1' is 1 nt upstream, not missing).
  - Counts max_category only for splice-altering variants (max_delta >= threshold).
  - Fixes Stage 6 cross-reference to require best_level >= 1 (excludes Level 0).
  - Adds --tier / --sample-n / --distance for stratified local runs.
  - Resolves Windows venv spliceai.exe path cleanly.
"""

from __future__ import annotations

import argparse
import csv
import random
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
OUT_DIR = PROJECT / "phase8_output"
P4 = PROJECT / "phase4_output"
P6 = PROJECT / "phase6_output"

ALLELE_RE = re.compile(r"^[ACGTN]+$")
THRESHOLDS = (0.2, 0.5, 0.8)


def fail(msg: str) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def find_spliceai_cli() -> str | None:
    found = shutil.which("spliceai")
    if found:
        return found
    cand = Path(sys.executable).parent / ("spliceai.exe" if sys.platform == "win32" else "spliceai")
    return str(cand) if cand.exists() else None


def load_fai_contigs(fai_path: Path) -> tuple[list[str], dict[str, str]]:
    """Return ordered contigs and normalized-name -> actual-FASTA-name map."""
    order: list[str] = []
    norm_map: dict[str, str] = {}
    with fai_path.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            name = line.split("\t", 1)[0]
            order.append(name)
            norm = name.removeprefix("chr").upper()
            norm_map.setdefault(norm, name)
            norm_map.setdefault(name.upper(), name)
    return order, norm_map


def check_prerequisites(genome: str | None) -> dict:
    cli = find_spliceai_cli()
    if not cli:
        return {"ok": False, "problem": "spliceai CLI not found on PATH or in current Python environment."}
    if not genome:
        return {"ok": False, "problem": "No --genome FASTA path given."}
    g = Path(genome)
    if not g.exists():
        return {"ok": False, "problem": f"Genome FASTA not found: {g}"}
    fai = Path(str(g) + ".fai")
    if not fai.exists():
        return {"ok": False, "problem": f"FASTA index missing: {fai} (create with samtools faidx)"}
    return {"ok": True, "cli": cli, "fai": fai}


def load_stage6_tiers() -> dict[str, dict]:
    """Map variant_key -> Stage 6 bypass status (strictly excluding Level 0)."""
    out: dict[str, dict] = {}
    vrl = P6 / "variant_rescue_levels.csv"
    if vrl.exists():
        with vrl.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                vk = r.get("variant_key", "")
                if vk:
                    lvl = int(r.get("best_level") or 0)
                    out[vk] = {"best_level": lvl, "l2_compact": "N", "l2_primary": "N", "skip_gp": "N"}
    vra = P6 / "variant_rescue_audit.csv"
    if vra.exists():
        with vra.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                vk = r.get("variant_key", "")
                if vk in out:
                    out[vk]["l2_compact"] = r.get("l2_compact_ge50_wt_ok", "N")
                    out[vk]["l2_primary"] = r.get("l2_compact_primary", "N")
                    out[vk]["skip_gp"] = r.get("skip_gp_wt_ok", "N")
    return out


def load_variants(
    gene_filter: set[str] | None,
    tier: str,
    s6_map: dict[str, dict],
) -> list[dict]:
    src = P4 / "variant_summary.csv"
    if not src.exists():
        fail(f"Phase 4 output missing: {src}")
    seen: set[tuple[str, int, str, str]] = set()
    variants: list[dict] = []
    with src.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("frameshift_in_any_transcript") != "Y":
                continue
            gene = row.get("gene_symbol", "").strip()
            if gene_filter and gene.upper() not in gene_filter:
                continue
            key = row.get("variant_key", "").strip()
            info = s6_map.get(key, {"best_level": 0, "l2_compact": "N", "l2_primary": "N", "skip_gp": "N"})
            if tier == "stage6_any_bypass" and info["best_level"] < 1:
                continue
            if tier == "l2_raw" and info["best_level"] < 2:
                continue
            if tier == "l2_compact" and info["l2_compact"] != "Y":
                continue
            if tier == "l2_primary" and info["l2_primary"] != "Y":
                continue
            if tier == "skip_gp" and info["skip_gp"] != "Y":
                continue

            parts = key.split(":")
            if len(parts) < 4 or not parts[1].isdigit():
                continue
            chrom_norm = parts[0].removeprefix("chr").upper()
            pos = int(parts[1])
            ref, alt = parts[2].upper(), parts[3].upper()
            if ref == alt or not ALLELE_RE.match(ref) or not ALLELE_RE.match(alt):
                continue
            dedup = (chrom_norm, pos, ref, alt)
            if dedup in seen:
                continue
            seen.add(dedup)
            variants.append({"key": key, "chrom_norm": chrom_norm, "pos": pos, "ref": ref, "alt": alt})
    return variants


def write_sorted_vcf(
    variants: list[dict], path: Path, contig_order: list[str], norm_map: dict[str, str]
) -> tuple[int, int]:
    rank = {c: i for i, c in enumerate(contig_order)}
    valid = []
    skipped = 0
    for v in variants:
        fasta_c = norm_map.get(v["chrom_norm"])
        if fasta_c is None:
            skipped += 1
            continue
        valid.append((rank[fasta_c], v["pos"], v["ref"], v["alt"], fasta_c, v["key"]))
    valid.sort()

    with path.open("w", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for c in contig_order:
            fh.write(f"##contig=<ID={c}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, pos, ref, alt, fasta_c, key in valid:
            # Phase 3 keys are 1-based left-aligned VCF-style alleles (not SPDI).
            fh.write(f"{fasta_c}\t{pos}\t{key}\t{ref}\t{alt}\t.\t.\t.\n")
    return len(valid), skipped


def parse_output(vcf_out: Path, delta_threshold: float) -> list[dict]:
    """Parse SpliceAI INFO tags, handling comma-separated multi-gene hits & signed DP_*."""
    categories = ("acceptor_gain", "acceptor_loss", "donor_gain", "donor_loss")
    rows: list[dict] = []
    with vcf_out.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 8:
                continue
            tag = ""
            for field in f[7].split(";"):
                if field.startswith("SpliceAI="):
                    tag = field[len("SpliceAI="):]
                    break
            if not tag:
                continue
            for entry in tag.split(","):
                parts = entry.split("|")
                if len(parts) < 10:
                    continue
                try:
                    deltas = [0.0 if x in (".", "") else float(x) for x in parts[2:6]]
                    dists = [None if x in (".", "") else int(x) for x in parts[6:10]]
                except ValueError:
                    continue
                max_d = max(deltas)
                max_i = max(range(4), key=lambda k: deltas[k])
                rows.append({
                    "variant_key": f[2],
                    "chrom": f[0],
                    "pos": int(f[1]),
                    "allele": parts[0],
                    "spliceai_symbol": parts[1],
                    "ds_acceptor_gain": deltas[0],
                    "ds_acceptor_loss": deltas[1],
                    "ds_donor_gain": deltas[2],
                    "ds_donor_loss": deltas[3],
                    "dp_acceptor_gain": "" if dists[0] is None else dists[0],
                    "dp_acceptor_loss": "" if dists[1] is None else dists[1],
                    "dp_donor_gain": "" if dists[2] is None else dists[2],
                    "dp_donor_loss": "" if dists[3] is None else dists[3],
                    "max_delta": max_d,
                    "max_category": categories[max_i] if max_d >= delta_threshold else "below_threshold",
                    "max_delta_distance_nt": (
                        "" if (max_d < delta_threshold or dists[max_i] is None) else dists[max_i]
                    ),
                    "splice_altering": "Y" if max_d >= delta_threshold else "N",
                })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", help="GRCh38 FASTA (with .fai) for SpliceAI")
    ap.add_argument("--genes", help="comma-separated gene symbols")
    ap.add_argument(
        "--tier",
        choices=["all", "stage6_any_bypass", "l2_raw", "l2_compact", "l2_primary", "skip_gp"],
        default="l2_primary",
    )
    ap.add_argument("--distance", type=int, default=50, help="SpliceAI -D window (50 default, max 10000)")
    ap.add_argument("--delta-threshold", type=float, default=0.2)
    ap.add_argument("--sample-n", type=int, default=0, help="optional seeded random subset size")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--check-only", action="store_true")
    args = ap.parse_args()
    OUT_DIR.mkdir(exist_ok=True)

    status = check_prerequisites(args.genome)
    if args.check_only:
        print(status.get("problem") or f"Prerequisites OK (cli={status['cli']}).")
        sys.exit(0 if status.get("ok") else 1)
    if not status.get("ok"):
        fail(status.get("problem", "prerequisites not met"))

    contig_order, norm_map = load_fai_contigs(status["fai"])
    s6_map = load_stage6_tiers()
    gene_filter = ({g.strip().upper() for g in args.genes.split(",") if g.strip()}
                   if args.genes else None)
    variants = load_variants(gene_filter, args.tier, s6_map)
    if args.sample_n and len(variants) > args.sample_n:
        variants = random.Random(args.seed).sample(variants, args.sample_n)

    vcf_in = OUT_DIR / "input_variants.vcf"
    n_written, n_skipped = write_sorted_vcf(variants, vcf_in, contig_order, norm_map)
    print(f"Wrote {n_written} sorted variants to {vcf_in} (contig_mismatch_skipped={n_skipped}).")
    if n_written == 0:
        fail("No valid variants written to VCF.")

    vcf_out = OUT_DIR / "spliceai_raw.vcf"
    cmd = [
        status["cli"], "-I", str(vcf_in), "-O", str(vcf_out),
        "-R", str(args.genome), "-A", "grch38", "-D", str(args.distance),
    ]
    print(f"Running SpliceAI (-D {args.distance})...")
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        fail(f"SpliceAI exited {proc.returncode}:\n{proc.stderr[-2000:]}")

    rows = parse_output(vcf_out, args.delta_threshold)
    for r in rows:
        info = s6_map.get(r["variant_key"], {"best_level": 0, "l2_compact": "N", "l2_primary": "N", "skip_gp": "N"})
        r["stage6_best_level"] = info["best_level"]
        r["has_stage6_bypass"] = "Y" if info["best_level"] >= 1 else "N"
        r["is_l2_compact"] = info["l2_compact"]

    fields = [
        "variant_key", "chrom", "pos", "allele", "spliceai_symbol",
        "ds_acceptor_gain", "ds_acceptor_loss", "ds_donor_gain", "ds_donor_loss",
        "dp_acceptor_gain", "dp_acceptor_loss", "dp_donor_gain", "dp_donor_loss",
        "max_delta", "max_category", "max_delta_distance_nt", "splice_altering",
        "stage6_best_level", "has_stage6_bypass", "is_l2_compact",
    ]
    with (OUT_DIR / "spliceai_predictions.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    # Collapse per variant_key for headline summary counts.
    best_by_var: dict[str, dict] = {}
    for r in rows:
        vk = r["variant_key"]
        if vk not in best_by_var or r["max_delta"] > best_by_var[vk]["max_delta"]:
            best_by_var[vk] = r
    uvals = list(best_by_var.values())
    n_u = len(uvals)
    cats = Counter(r["max_category"] for r in uvals if r["splice_altering"] == "Y")
    n_alt = sum(cats.values())
    n_both = sum(1 for r in uvals if r["splice_altering"] == "Y" and r["has_stage6_bypass"] == "Y")
    t_line = ", ".join(
        f">={t}: {sum(1 for r in uvals if r['max_delta'] >= t)}" for t in THRESHOLDS
    )
    lines = [
        "Stage 8 summary - SpliceAI splice-alteration predictions",
        "========================================================",
        f"Tier / -D window                        : {args.tier} / ±{args.distance} nt",
        f"Variant-gene rows scored                : {len(rows)}",
        f"Unique variants scored                  : {n_u}",
        f"Counts by delta threshold               : {t_line}",
        f"Splice-altering (max delta >= {args.delta_threshold})      : {n_alt} ({100*n_alt/max(n_u,1):.1f}%)",
        f"  acceptor_loss / donor_loss            : {cats['acceptor_loss']} / {cats['donor_loss']}",
        f"  acceptor_gain / donor_gain            : {cats['acceptor_gain']} / {cats['donor_gain']}",
        f"Splice-altering AND Stage 6 Level >= 1  : {n_both}",
        "",
        "Caveats:",
        "  - Predictions only; kept strictly separate from Stage 4 mapping and",
        "    never treated as observed RNA usage (Stage 6b / GTEx takes precedence).",
    ]
    (OUT_DIR / "stage8_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()