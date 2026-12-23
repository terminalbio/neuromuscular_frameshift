#!/usr/bin/env python3
"""
Phase 4 - Transcript-specific variant mapping (central stage)
=============================================================
Outputs in ./phase4_output/:
  transcript_consequences.csv   long form, one row per variant x gene x transcript
  consequence_matrix/<GENE>.csv wide form compact matrix per gene
  variant_summary.csv, gene_summary.csv, skipped_variants.csv, phase4_qc.txt
  cache/ (cds_cache.jsonl, utr3_cache.jsonl, vep_cache.jsonl, liftover_cache.json)

Inputs:
  phase2_output/transcript_reference.csv, phase2_output/cache/<GENE>.json
  phase3_output/variant_registry.csv, clinvar_frameshift.csv, gnomad_frameshift.csv

Requires: Python 3.9+, requests.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

try:
    import requests
    from requests.adapters import HTTPAdapter, Retry
except ImportError:
    sys.exit("The 'requests' package is required: pip install requests")

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

ENSEMBL_REST = "https://rest.ensembl.org"
ENSEMBL_HEADERS = {
    "Accept": "application/json",
    "Content-Type": "application/json",
    "User-Agent": "nm-frameshift-phase4/2.1",
}
REQUEST_TIMEOUT = 180
SEQ_BATCH = 10
VEP_BATCH = 100
VEP_PAUSE = 0.5
ENS_PAUSE = 0.14
VEP_OPTIONS = {
    "hgvs": 1,
    "canonical": 1,
    "mane": 1,
    "appris": 1,
    "numbers": 1,
    "protein": 1,
    "shift_3prime": 0,
}

NMD_RULE_NT = 50
START_PROXIMAL_NT = 150
DEFAULT_CONSTITUTIVE_THRESHOLD = 1.0
BISECT_HTTP_CODES = {400, 404, 422}

PROJECT = Path(__file__).resolve().parent
TX_CSV = PROJECT / "phase2_output" / "transcript_reference.csv"
TX_CACHE_DIR = PROJECT / "phase2_output" / "cache"
P3_DIR = PROJECT / "phase3_output"
REGISTRY_CSV = P3_DIR / "variant_registry.csv"
CLINVAR_CSV = P3_DIR / "clinvar_frameshift.csv"
GNOMAD_CSV = P3_DIR / "gnomad_frameshift.csv"

OUT_DIR = PROJECT / "phase4_output"
CACHE_DIR = OUT_DIR / "cache"
MATRIX_DIR = OUT_DIR / "consequence_matrix"
CDS_CACHE = CACHE_DIR / "cds_cache.jsonl"
UTR_CACHE = CACHE_DIR / "utr3_cache.jsonl"
VEP_CACHE = CACHE_DIR / "vep_cache.jsonl"
LIFTOVER_CACHE = CACHE_DIR / "liftover_cache.json"

KEY_RE = re.compile(r"^(?P<chrom>[0-9]{1,2}|X|Y):(?P<pos>\d+):(?P<ref>[ACGT]+):(?P<alt>[ACGT]+)$")
FS_RE = re.compile(
    r"p\.\(?(?P<ref>[A-Z][a-z]{2}|\*)(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2}|\*)?fs"
    r"(?:(?:Ter|\*|X)(?P<n>\d+|\?))?"
)
HGVSP_SYN_RE = re.compile(r"p\.\(?[A-Za-z0-9*]+=\)?$")

_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {"".join(c): _AMINO[i] for i, c in enumerate(itertools.product("TCAG", repeat=3))}
THREE = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
    "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
    "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter",
    "U": "Sec", "X": "Xaa",
}
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")

TC_FIELDS_KEPT = ["transcript_id", "gene_symbol", "consequence_terms", "hgvsp", "cds_start"]

TX_FIELDS = [
    "variant_key", "gene_symbol", "group", "transcript_id", "protein_accession",
    "mane_status", "appris_tag", "clinical_priority", "is_canonical", "strand",
    "in_transcript", "in_cds", "region", "region_detail", "edge_insertion", "cds_position",
    "intron_number", "intron_edge_distance_nt", "canonical_splice_site_within_2nt",
    "exon_number", "exon_id", "exon_inclusion_fraction", "locus_exonic_fraction",
    "locus_cds_fraction", "locus_exonic_fraction_spanning", "exon_class",
    "consequence_class", "consequence_note", "ref_check",
    "net_length_change", "frame_shift", "wt_protein_length", "first_changed_residue",
    "new_stop_residue", "ptc_cds_position", "ptc_codon", "ptc_exon_number",
    "predicted_hgvsp", "ptc_type",
    "predicted_altered_protein_length", "aberrant_residues", "fraction_native_retained",
    "residues_lost_vs_wt",
    "start_codon_affected", "stop_codon_affected", "wt_translation_check", "cds_5prime_pad_nt",
    "model_reconciliation", "utr3_available",
    "nmd_prediction", "nmd_reason", "last_junction_cds_wt", "last_junction_cds_mut",
    "ptc_to_last_junction_nt", "start_proximal",
    "vep_class", "vep_hgvsp", "vep_concordance",
]

VAR_FIELDS = [
    "variant_key", "gene_symbol", "group", "gene_assignment", "sources", "clinvar_ids",
    "significance_classes", "gnomad_ac_total", "gnomad_af_estimate", "original_keys",
    "n_transcripts", "n_frameshift", "n_inframe_indel", "n_start_lost", "n_stop_lost",
    "n_stop_retained", "n_utr_exon", "n_intronic", "n_boundary", "n_outside",
    "n_unreconstructable",
    "frameshift_in_any_transcript", "frameshift_in_all_transcripts",
    "discordant_across_transcripts", "locus_exonic_fraction", "locus_exonic_fraction_spanning",
    "exon_class_in_frameshift_tx",
    "mane_select_id", "mane_select_class", "mane_select_altered_length", "mane_select_nmd",
    "canonical_class", "nmd_discordant", "min_altered_length", "max_altered_length",
    "min_fraction_native_retained", "max_fraction_native_retained",
]

GENE_FIELDS = [
    "gene_symbol", "group", "n_variants", "n_clinvar_variants", "n_gnomad_variants",
    "n_frameshift_in_any_tx", "n_discordant_across_tx", "n_frameshift_not_in_mane_select",
    "n_frameshift_in_alternative_exon", "n_mane_select_nmd_predicted",
    "n_mane_select_nmd_escape", "n_nmd_discordant", "n_no_frameshift_in_any_tx",
    "n_transcripts_in_db",
]


# --------------------------------------------------------------------------
# Generic helpers
# --------------------------------------------------------------------------

def raise_csv_field_limit() -> None:
    lim = sys.maxsize
    while True:
        try:
            csv.field_size_limit(lim)
            return
        except OverflowError:
            lim //= 10


def make_session() -> requests.Session:
    s = requests.Session()
    s.headers.update(ENSEMBL_HEADERS)
    s.mount(
        "https://",
        HTTPAdapter(
            max_retries=Retry(
                total=4,
                backoff_factor=2,
                status_forcelist=[429, 500, 502, 503, 504],
                allowed_methods=["GET", "POST"],
            )
        ),
    )
    return s


def format_http_error(exc: requests.RequestException) -> str:
    resp = getattr(exc, "response", None)
    if resp is not None:
        return f"HTTP {resp.status_code} | {resp.url} | {(resp.text or '')[:200]!r}"
    return f"{exc.__class__.__name__}: {exc}"


def http_status(exc: requests.RequestException) -> int | None:
    resp = getattr(exc, "response", None)
    return resp.status_code if resp is not None else None


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        sys.exit(f"Required input not found: {path}. Run the earlier phase first.")
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def load_json(path: Path, default):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else default


def write_json_atomic(path: Path, data) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data), encoding="utf-8")
    os.replace(tmp, path)


def to_int(x):
    if isinstance(x, (list, tuple)):
        x = x[0] if x else None
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def parse_ac(val) -> float | None:
    if val in ("", None):
        return None
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def split_pad(seq: str) -> tuple[int, str]:
    core = seq.lstrip("N")
    return len(seq) - len(core), core


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def translate(seq: str) -> tuple[str, bool]:
    aa = []
    for i in range(0, len(seq) - 2, 3):
        a = CODON.get(seq[i:i + 3].upper(), "X")
        if a == "*":
            return "".join(aa), True
        aa.append(a)
    return "".join(aa), False


def normalise_variant(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    p, r, a = pos, ref, alt
    while r and a and r[0] == a[0]:
        r, a, p = r[1:], a[1:], p + 1
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    return p, r, a


# --------------------------------------------------------------------------
# Liftover (GRCh37 -> GRCh38)
# --------------------------------------------------------------------------

def liftover_key(session: requests.Session, key: str) -> tuple[str | None, str]:
    m = KEY_RE.match(key)
    if not m:
        return None, "unparseable_key"
    chrom, pos, ref, alt = m["chrom"], int(m["pos"]), m["ref"], m["alt"]
    end = pos + len(ref) - 1
    try:
        resp = session.get(
            f"{ENSEMBL_REST}/map/human/GRCh37/{chrom}:{pos}..{end}:1/GRCh38",
            timeout=REQUEST_TIMEOUT,
        )
        time.sleep(ENS_PAUSE)
        if resp.status_code in (400, 404):
            return None, "map_no_result"
        resp.raise_for_status()
        maps = resp.json().get("mappings", [])
        if len(maps) != 1:
            return None, f"map_{len(maps)}_segments"
        mp = maps[0]["mapped"]
        s38, e38 = int(mp["start"]), int(mp["end"])
        if int(mp.get("strand", 1)) != 1:
            return None, "map_reverse_strand"
        if e38 - s38 + 1 != len(ref):
            return None, "map_length_changed"
        chrom38 = str(mp["seq_region_name"])
        sr = session.get(
            f"{ENSEMBL_REST}/sequence/region/human/{chrom38}:{s38}..{e38}:1",
            params={"coord_system_version": "GRCh38"},
            timeout=REQUEST_TIMEOUT,
        )
        time.sleep(ENS_PAUSE)
        sr.raise_for_status()
        if (sr.json().get("seq") or "").upper() != ref:
            return None, "liftover_ref_mismatch"
        return f"{chrom38}:{s38}:{ref}:{alt}", ""
    except requests.RequestException as exc:
        return None, f"liftover_error:{format_http_error(exc)[:120]}"


# --------------------------------------------------------------------------
# Transcript model
# --------------------------------------------------------------------------

def build_model(tx: dict, default_chrom: str) -> dict | None:
    exons = tx.get("Exon") or []
    tr = tx.get("Translation") or tx.get("translation") or {}
    if not exons or tr.get("start") is None or tr.get("end") is None:
        return None
    strand = int(tx.get("strand", 1) or 1)
    cds_lo, cds_hi = sorted((int(tr["start"]), int(tr["end"])))
    asc = sorted(exons, key=lambda e: int(e["start"]))
    n = len(asc)
    rank_of = {id(e): (i + 1 if strand == 1 else n - i) for i, e in enumerate(asc)}
    exon_list = []
    pieces = []
    for i, e in enumerate(asc):
        a, b = int(e["start"]), int(e["end"])
        rank = rank_of[id(e)]
        exon_list.append({"rank": rank, "id": e.get("id", ""), "start": a, "end": b})
        left_label, right_label = ("5utr", "3utr") if strand == 1 else ("3utr", "5utr")
        if a <= min(b, cds_lo - 1):
            pieces.append({"lo": a, "hi": min(b, cds_lo - 1), "region": left_label, "exon_rank": rank})
        if max(a, cds_lo) <= min(b, cds_hi):
            pieces.append({"lo": max(a, cds_lo), "hi": min(b, cds_hi), "region": "cds", "exon_rank": rank})
        if max(a, cds_hi + 1) <= b:
            pieces.append({"lo": max(a, cds_hi + 1), "hi": b, "region": right_label, "exon_rank": rank})
        if i + 1 < n:
            nxt = int(asc[i + 1]["start"])
            if nxt - b > 1:
                irank = i + 1 if strand == 1 else n - 1 - i
                pieces.append({"lo": b + 1, "hi": nxt - 1, "region": "intron", "intron_rank": irank})
    pieces.sort(key=lambda p: p["lo"])
    cds_pieces = [p for p in pieces if p["region"] == "cds"]
    cds_pieces.sort(key=lambda p: p["lo"], reverse=(strand == -1))
    off = 0
    for p in cds_pieces:
        p["cds_off"] = off
        off += p["hi"] - p["lo"] + 1
    return {
        "strand": strand,
        "chrom": str(tx.get("seq_region_name") or default_chrom),
        "n_exons": n,
        "exons": exon_list,
        "pieces": pieces,
        "cds_pieces": cds_pieces,
        "cds_total": off,
        "junctions": list(itertools.accumulate(p["hi"] - p["lo"] + 1 for p in cds_pieces[:-1])),
        "cds_ends": list(itertools.accumulate(p["hi"] - p["lo"] + 1 for p in cds_pieces)),
    }


def g_to_cds(model: dict, piece: dict, g: int) -> int:
    if model["strand"] == 1:
        return piece["cds_off"] + (g - piece["lo"])
    return piece["cds_off"] + (piece["hi"] - g)


def locate(model: dict, lo: int, hi: int) -> tuple[list[str], list[dict]]:
    labels, pcs, covered = [], [], 0
    for pc in model["pieces"]:
        if pc["hi"] < lo:
            continue
        if pc["lo"] > hi:
            break
        labels.append(pc["region"])
        pcs.append(pc)
        covered += min(hi, pc["hi"]) - max(lo, pc["lo"]) + 1
    if covered < hi - lo + 1:
        labels.append("outside")
    return labels, pcs


def footprint(p: int, r: str, a: str) -> tuple[int, int]:
    return (p, p + len(r) - 1) if r else (p - 1, p)


def cds_slice_genomic(model: dict, cds_seq: str, piece: dict, lo: int, hi: int) -> str:
    if model["strand"] == 1:
        return cds_seq[g_to_cds(model, piece, lo): g_to_cds(model, piece, hi) + 1]
    return revcomp(cds_seq[g_to_cds(model, piece, hi): g_to_cds(model, piece, lo) + 1])


def apply_edit(model: dict, cds_seq: str, piece: dict, p: int, r: str, a: str) -> tuple[str, int, int]:
    plus = model["strand"] == 1
    if r:
        i = g_to_cds(model, piece, p) if plus else g_to_cds(model, piece, p + len(r) - 1)
    else:
        q = p - 1
        if piece["lo"] <= q <= piece["hi"]:
            i = g_to_cds(model, piece, q) + (1 if plus else 0)
        else:
            i = g_to_cds(model, piece, p) + (0 if plus else 1)
    new = a if plus else revcomp(a)
    return cds_seq[:i] + new + cds_seq[i + len(r):], i, len(r)


def refit_model(tx: dict, default_chrom: str, u5: int, cds_len: int, cdna_len: int) -> dict | None:
    plus = int(tx.get("strand", 1) or 1) == 1
    exons = sorted(tx.get("Exon") or [], key=lambda e: int(e["start"]), reverse=not plus)
    if not exons or u5 < 0 or cds_len <= 0 or sum(int(e["end"]) - int(e["start"]) + 1 for e in exons) != cdna_len:
        return None

    def g_at(off: int):
        cum = 0
        for e in exons:
            a, b = int(e["start"]), int(e["end"])
            n = b - a + 1
            if off < cum + n:
                return a + (off - cum) if plus else b - (off - cum)
            cum += n
        return None

    first, last = g_at(u5), g_at(u5 + cds_len - 1)
    if first is None or last is None:
        return None
    tx2 = dict(tx)
    tx2["Translation"] = {**(tx.get("Translation") or {}), "start": min(first, last), "end": max(first, last)}
    m = build_model(tx2, default_chrom)
    return m if m and m["cds_total"] == cds_len else None


def cds_geometry(model: dict) -> list[tuple[int, int]]:
    return [(p["lo"], p["hi"]) for p in model["cds_pieces"]]


# --------------------------------------------------------------------------
# Sequence caches (Ensembl)
# --------------------------------------------------------------------------

def load_cds_cache() -> dict[str, str]:
    cache: dict[str, str] = {}
    if CDS_CACHE.exists():
        with CDS_CACHE.open(encoding="utf-8") as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                    if rec.get("id") and rec.get("seq"):
                        cache[rec["id"]] = rec["seq"]
                except (ValueError, KeyError):
                    continue
    return cache


def fetch_cds(session: requests.Session, ids: list[str], cache: dict[str, str]) -> dict[str, str]:
    errors: dict[str, str] = {}
    todo = [i for i in ids if i not in cache]

    def run_batch(batch: list[str], fh) -> None:
        try:
            resp = session.post(
                f"{ENSEMBL_REST}/sequence/id",
                json={"ids": batch, "type": "cds"},
                timeout=REQUEST_TIMEOUT,
            )
            time.sleep(ENS_PAUSE)
            resp.raise_for_status()
            data = resp.json()
        except requests.RequestException as exc:
            if len(batch) > 1 and http_status(exc) in BISECT_HTTP_CODES:
                mid = len(batch) // 2
                run_batch(batch[:mid], fh)
                run_batch(batch[mid:], fh)
            else:
                msg = f"sequence_error:{format_http_error(exc)[:120]}"
                for i in batch:
                    errors[i] = msg
            return
        got = set()
        for e in data:
            tid, seq = e.get("id"), e.get("seq")
            if tid and seq:
                cache[tid] = seq.upper()
                fh.write(json.dumps({"id": tid, "seq": cache[tid]}) + "\n")
                fh.flush()
                got.add(tid)
        for i in batch:
            if i not in got:
                errors[i] = "missing_in_sequence_response"

    with CDS_CACHE.open("a", encoding="utf-8") as fh:
        for s in range(0, len(todo), SEQ_BATCH):
            run_batch(todo[s:s + SEQ_BATCH], fh)
            print(f"  CDS sequences: {min(s + SEQ_BATCH, len(todo))}/{len(todo)} fetched; {len(errors)} errors")
    return errors


def load_utr_cache() -> dict[str, dict | None]:
    cache: dict[str, dict | None] = {}
    if UTR_CACHE.exists():
        with UTR_CACHE.open(encoding="utf-8") as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                    tid = rec["id"]
                    if "u5" not in rec:
                        continue
                    if rec.get("ok"):
                        cache[tid] = {"u5": rec["u5"], "utr3": rec["utr3"], "cdna_len": rec["cdna_len"]}
                    elif rec.get("pad_stripped"):
                        cache[tid] = None
                    else:
                        continue
                except (ValueError, KeyError):
                    continue
    return cache


def load_utr_failure_reasons() -> dict[str, str]:
    reasons: dict[str, str] = {}
    if UTR_CACHE.exists():
        with UTR_CACHE.open(encoding="utf-8") as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                    tid = rec["id"]
                    if "u5" not in rec:
                        continue
                    if rec.get("ok"):
                        reasons.pop(tid, None)
                    elif rec.get("pad_stripped"):
                        reasons[tid] = rec.get("reason") or "cds_not_found_in_cdna"
                except (ValueError, KeyError):
                    continue
    return reasons


def fetch_utr3(session: requests.Session, ids: list[str], cds_cache: dict[str, str], utr_cache: dict) -> None:
    todo = [i for i in ids if i in cds_cache and i not in utr_cache]

    def run_batch(batch: list[str], fh) -> None:
        try:
            resp = session.post(
                f"{ENSEMBL_REST}/sequence/id",
                json={"ids": batch, "type": "cdna"},
                timeout=REQUEST_TIMEOUT,
            )
            time.sleep(ENS_PAUSE)
            resp.raise_for_status()
            data = resp.json()
        except requests.RequestException as exc:
            if len(batch) > 1 and http_status(exc) in BISECT_HTTP_CODES:
                mid = len(batch) // 2
                run_batch(batch[:mid], fh)
                run_batch(batch[mid:], fh)
            else:
                print(
                    f"  ! cDNA fetch failed ({format_http_error(exc)[:100]}); "
                    "affected transcripts keep Phase 2 geometry and remain uncached for retry",
                    file=sys.stderr,
                )
            return

        seen = set()
        for e in data:
            tid, cdna = e.get("id"), (e.get("seq") or "").upper()
            if tid not in cds_cache:
                continue
            seen.add(tid)
            core = split_pad(cds_cache[tid])[1]
            if not core:
                rec = {"id": tid, "u5": -1, "cdna_len": len(cdna), "ok": False,
                       "reason": "empty_cds_core", "pad_stripped": True, "utr3": ""}
                utr_cache[tid] = None
            else:
                idx = cdna.find(core)
                if idx < 0:
                    rec = {"id": tid, "u5": -1, "cdna_len": len(cdna), "ok": False,
                           "reason": "cds_not_found_in_cdna", "pad_stripped": True, "utr3": ""}
                    utr_cache[tid] = None
                elif cdna.find(core, idx + 1) >= 0:
                    rec = {"id": tid, "u5": -1, "cdna_len": len(cdna), "ok": False,
                           "reason": "ambiguous_cds_in_cdna", "pad_stripped": True, "utr3": ""}
                    utr_cache[tid] = None
                else:
                    utr3 = cdna[idx + len(core):]
                    rec = {"id": tid, "u5": idx, "cdna_len": len(cdna), "ok": True,
                           "pad_stripped": True, "utr3": utr3}
                    utr_cache[tid] = {"u5": idx, "utr3": utr3, "cdna_len": len(cdna)}
            fh.write(json.dumps(rec) + "\n")
            fh.flush()

        for tid in batch:
            if tid not in seen:
                rec = {"id": tid, "u5": -1, "cdna_len": 0, "ok": False,
                       "reason": "missing_in_cdna_response", "pad_stripped": True, "utr3": ""}
                utr_cache[tid] = None
                fh.write(json.dumps(rec) + "\n")
                fh.flush()

    with UTR_CACHE.open("a", encoding="utf-8") as fh:
        for s in range(0, len(todo), SEQ_BATCH):
            run_batch(todo[s:s + SEQ_BATCH], fh)
            print(f"  cDNA/3'UTR: {min(s + SEQ_BATCH, len(todo))}/{len(todo)}")


# --------------------------------------------------------------------------
# Optional VEP cross-check
# --------------------------------------------------------------------------

def vep_id(key: str) -> str:
    return "v_" + key.replace(":", "_")


def vep_line(key: str) -> str:
    c, p, r, a = key.split(":")
    return f"{c} {p} {vep_id(key)} {r} {a} . . ."


def load_vep_cache() -> dict[str, list]:
    cache = {}
    if VEP_CACHE.exists():
        with VEP_CACHE.open(encoding="utf-8") as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                    cache[rec["key"]] = rec["tcs"]
                except (ValueError, KeyError):
                    continue
    return cache


def vep_annotate(session: requests.Session, keys: list[str], cache: dict, errors: dict) -> None:
    def batch_run(batch: list[str], fh) -> None:
        try:
            resp = session.post(
                f"{ENSEMBL_REST}/vep/human/region",
                json={"variants": [vep_line(k) for k in batch], **VEP_OPTIONS},
                timeout=REQUEST_TIMEOUT,
            )
            time.sleep(VEP_PAUSE)
            resp.raise_for_status()
            data = resp.json()
        except requests.RequestException as exc:
            if len(batch) > 1 and http_status(exc) in BISECT_HTTP_CODES:
                mid = len(batch) // 2
                batch_run(batch[:mid], fh)
                batch_run(batch[mid:], fh)
            else:
                msg = f"vep_error:{format_http_error(exc)[:120]}"
                for k in batch:
                    errors[k] = msg
            return
        id2k = {vep_id(k): k for k in batch}
        seen = set()
        for rec in data:
            k = id2k.get(str(rec.get("id", "")))
            if k is None:
                continue
            tcs = [
                {f: tc.get(f) for f in TC_FIELDS_KEPT if f in tc}
                for tc in (rec.get("transcript_consequences") or [])
            ]
            cache[k] = tcs
            fh.write(json.dumps({"key": k, "tcs": tcs}) + "\n")
            fh.flush()
            seen.add(k)
        for k in batch:
            if k not in seen:
                errors[k] = "missing_in_vep_response"

    todo = sorted(k for k in set(keys) if k not in cache)
    with VEP_CACHE.open("a", encoding="utf-8") as fh:
        for i in range(0, len(todo), VEP_BATCH):
            batch_run(todo[i:i + VEP_BATCH], fh)
            print(f"  VEP: {min(i + VEP_BATCH, len(todo))}/{len(todo)} annotated")


def vep_compare(row: dict, tc: dict | None) -> None:
    cls = row["consequence_class"]
    if tc is None:
        row["vep_class"] = "not_reported"
        row["vep_hgvsp"] = ""
        if cls in ("frameshift", "stop_lost", "stop_retained", "inframe_indel"):
            row["vep_concordance"] = "disagree:vep_not_reported"
        elif cls in ("boundary_spanning", "unreconstructable", "start_lost"):
            row["vep_concordance"] = f"not_comparable:vep_not_reported,own_{cls}"
        else:
            row["vep_concordance"] = "agree"
        return

    terms = set(tc.get("consequence_terms") or [])
    vfs = "frameshift_variant" in terms
    hg = tc.get("hgvsp") or ""
    row["vep_class"] = "frameshift" if vfs else ";".join(sorted(terms))
    row["vep_hgvsp"] = hg

    if cls == "stop_lost":
        row["vep_concordance"] = (
            "agree" if ("stop_lost" in terms or vfs)
            else f"disagree:own=stop_lost,vep={';'.join(sorted(terms)) or 'none'}"
        )
        return
    if cls == "stop_retained":
        row["vep_concordance"] = (
            "agree_protein_unchanged"
            if (bool(HGVSP_SYN_RE.search(hg)) or "stop_retained_variant" in terms)
            else f"disagree:own=stop_retained,vep={';'.join(sorted(terms)) or 'none'}"
        )
        return
    if cls == "start_lost":
        if "start_lost" in terms:
            row["vep_concordance"] = "agree"
        elif vfs:
            row["vep_concordance"] = "not_comparable:vep_frameshift,own_start_lost"
        else:
            row["vep_concordance"] = f"disagree:own=start_lost,vep={';'.join(sorted(terms)) or 'none'}"
        return
    if cls in ("boundary_spanning", "unreconstructable") and vfs:
        row["vep_concordance"] = f"not_comparable:vep_frameshift,own_{cls}"
        return

    own_fs = cls == "frameshift"
    if own_fs != vfs:
        row["vep_concordance"] = f"disagree:own={'fs' if own_fs else 'not_fs'},vep={'fs' if vfs else 'not_fs'}"
        return
    if own_fs:
        m = FS_RE.search(hg)
        if not m:
            row["vep_concordance"] = "agree_class_only:no_vep_hgvsp"
            return
        if m["n"] is None:
            row["vep_concordance"] = "agree_class_only:vep_fs_no_ter_distance"
            return
        own_stop = row.get("new_stop_residue")
        own_has_stop = isinstance(own_stop, int)
        vep_has_stop = m["n"].isdigit()
        if vep_has_stop and own_has_stop:
            vstop = int(m["pos"]) + int(m["n"]) - 1
            if vstop != own_stop:
                row["vep_concordance"] = f"disagree:stop_residue own={own_stop} vep={vstop}"
                return
        elif vep_has_stop != own_has_stop:
            who = "own_only" if own_has_stop else "vep_only"
            row["vep_concordance"] = f"disagree:stop_found_by_{who}"
            return
    row["vep_concordance"] = "agree"


# --------------------------------------------------------------------------
# NMD and PTC exon mapping
# --------------------------------------------------------------------------

def nmd_call(
    model: dict,
    edit_cds_start_1based: int,
    delta: int,
    stop_res: int | None,
    pad: int = 0,
    edited_piece_idx: int | None = None,
):
    if stop_res is None:
        return "unresolved", "no_new_stop_in_cds", None, None
    junctions = model["junctions"]
    if not junctions:
        return "NMD_escape", "single_coding_exon", None, None
    j_wt = junctions[-1]
    last_idx = len(model["cds_pieces"]) - 1
    in_last_exon = (
        edited_piece_idx == last_idx
        if edited_piece_idx is not None
        else edit_cds_start_1based > j_wt
    )
    if in_last_exon:
        return "NMD_escape", "variant_in_last_coding_exon", j_wt, None
    j_mut = j_wt + delta
    ptc_end = 3 * stop_res - pad
    if ptc_end > j_mut:
        return "NMD_escape", "ptc_in_last_coding_exon", j_mut, None
    dist = j_mut - ptc_end
    if dist <= NMD_RULE_NT:
        return "NMD_escape", f"ptc_within_{NMD_RULE_NT}nt_of_last_junction", j_mut, dist
    return "NMD_predicted", f"ptc_{dist}nt_upstream_of_last_junction", j_mut, dist


def ptc_exon_number(
    model: dict,
    edit_i0: int,
    delta: int,
    ptc_end: int,
    edited_piece_idx: int | None = None,
) -> str:
    for idx, (piece, end_wt) in enumerate(zip(model["cds_pieces"], model["cds_ends"])):
        if edited_piece_idx is not None:
            mut_end = end_wt + (delta if idx >= edited_piece_idx else 0)
        else:
            mut_end = end_wt if end_wt <= edit_i0 else end_wt + delta
        if ptc_end <= mut_end:
            return f"{piece['exon_rank']}/{model['n_exons']}"
    return "3UTR"


# --------------------------------------------------------------------------
# Per variant x transcript analysis
# --------------------------------------------------------------------------

EDGE_NOTE = (
    "pure insertion at an exon edge: canonical splice dinucleotides are untouched, "
    "so the inserted bases are assumed retained in the exon (--edge-insertions skip to disable)"
)


def analyse(
    V: dict,
    gene: str,
    t: dict,
    model: dict | None,
    cds_seq: str | None,
    seq_error: str,
    utr3: str | None = None,
    edge_insertions: str = "exonic",
) -> dict:
    wt_len = to_int(t.get("protein_length"))
    net = len(V["a"]) - len(V["r"])
    row = {
        "variant_key": V["key"],
        "gene_symbol": gene,
        "group": t.get("group", ""),
        "transcript_id": t["transcript_id"],
        "protein_accession": t.get("protein_accession", ""),
        "mane_status": t.get("mane_status", ""),
        "appris_tag": t.get("appris_tag", ""),
        "clinical_priority": t.get("clinical_priority", ""),
        "is_canonical": t.get("is_canonical", ""),
        "strand": model["strand"] if model else "",
        "wt_protein_length": wt_len if wt_len else "",
        "net_length_change": net,
        "frame_shift": ["0", "+1", "+2"][net % 3] if net % 3 else "0",
        "nmd_prediction": "NA",
        "vep_concordance": "",
        "edge_insertion": "",
        "model_reconciliation": (model or {}).get("reconciliation", ""),
        "utr3_available": "Y" if utr3 is not None else "N",
    }
    if model is None:
        row.update({
            "in_transcript": "", "in_cds": "", "region": "no_structure",
            "consequence_class": "unreconstructable",
            "consequence_note": "no Phase 2 exon/translation structure for this transcript",
        })
        return row

    lo, hi = V["lo"], V["hi"]
    if model["chrom"] != V["chrom"]:
        labels, pcs = ["outside"], []
    else:
        labels, pcs = locate(model, lo, hi)
    lset = set(labels)
    if lset == {"outside"}:
        region, in_tx = "outside_transcript", "N"
    elif len(lset) == 1:
        region, in_tx = labels[0], "Y"
    else:
        region, in_tx = "boundary", "partial" if "outside" in lset else "Y"
    row.update({
        "in_transcript": in_tx,
        "region": region,
        "region_detail": "+".join(sorted(lset)),
        "in_cds": "Y" if region == "cds" else ("partial" if "cds" in lset else "N"),
    })

    edge_ins = False
    piece_idx: int | None = None
    if region == "boundary" and not V["r"] and lset == {"cds", "intron"} and edge_insertions == "exonic":
        edge_ins = True
        region = "cds"
        piece = next(pc for pc in pcs if pc["region"] == "cds")
        piece_idx = next(idx for idx, cp in enumerate(model["cds_pieces"]) if cp is piece)
        row.update({"region": "cds", "in_cds": "Y", "edge_insertion": "Y"})
    else:
        piece = pcs[0] if (len(lset) == 1 and pcs) else None
        if piece is not None and piece["region"] == "cds":
            piece_idx = next(idx for idx, cp in enumerate(model["cds_pieces"]) if cp is piece)

    def done() -> dict:
        if edge_ins:
            prev = row.get("consequence_note", "")
            row["consequence_note"] = (prev + "; " if prev else "") + EDGE_NOTE
        return row

    if piece and piece["region"] in ("cds", "5utr", "3utr"):
        ex = next(e for e in model["exons"] if e["rank"] == piece["exon_rank"])
        row["exon_number"] = f"{ex['rank']}/{model['n_exons']}"
        row["exon_id"] = ex["id"]
        row["_exon_key"] = (ex["start"], ex["end"])
    if piece and piece["region"] == "intron":
        row["intron_number"] = f"{piece['intron_rank']}/{model['n_exons'] - 1}"
        d = min(lo - piece["lo"], piece["hi"] - hi) + 1
        row["intron_edge_distance_nt"] = d
        row["canonical_splice_site_within_2nt"] = "Y" if d <= 2 else "N"

    cls_map = {
        "5utr": "5utr_exon", "3utr": "3utr_exon", "intron": "intron",
        "outside_transcript": "outside_transcript", "boundary": "boundary_spanning",
    }
    if region != "cds":
        row["consequence_class"] = cls_map[region]
        row["consequence_note"] = (
            "footprint spans an exon/intron or CDS/UTR boundary; splicing outcome not predicted"
            if region == "boundary" else ""
        )
        return row

    if cds_seq is None:
        row.update({
            "consequence_class": "unreconstructable",
            "consequence_note": seq_error or "CDS sequence unavailable",
        })
        return done()

    pad, core = split_pad(cds_seq)
    row["cds_5prime_pad_nt"] = pad
    if model["cds_total"] != len(core):
        row.update({
            "consequence_class": "unreconstructable",
            "consequence_note": (
                f"cds_length_mismatch(exon_model={model['cds_total']};ensembl_cds={len(core)}); "
                f"pad={pad}; refit={model.get('refit_status') or 'not_attempted'}"
                f"{model.get('refit_detail', '')}"
            ),
        })
        return done()

    ref_check, exp, got = "unvalidated", "", ""
    o_lo, o_hi = V["pos"], V["pos"] + len(V["ref"]) - 1
    l2, p2 = locate(model, o_lo, o_hi)
    if set(l2) == {"cds"} and len(p2) == 1:
        got, exp = cds_slice_genomic(model, core, p2[0], o_lo, o_hi), V["ref"]
        ref_check = "ok" if got == exp else "mismatch"
    elif V["r"]:
        exp = V["r"]
        got = cds_slice_genomic(model, core, piece, V["p"], V["p"] + len(V["r"]) - 1)
        ref_check = "ok_trimmed" if got == exp else "mismatch"
    else:
        ol, oh = max(o_lo, piece["lo"]), min(o_hi, piece["hi"])
        if ol <= oh:
            exp = V["ref"][ol - o_lo: oh - o_lo + 1]
            got = cds_slice_genomic(model, core, piece, ol, oh)
            ref_check = "ok_partial_cds" if got == exp else "mismatch"
        else:
            ref_check = "unvalidated_intron_anchor"
    row["ref_check"] = ref_check
    if ref_check == "mismatch":
        row.update({
            "consequence_class": "unreconstructable",
            "consequence_note": (
                f"REF allele does not match transcript sequence "
                f"(variant REF {exp[:30]} vs transcript {got[:30]}; "
                f"reconciliation={model.get('reconciliation') or 'none'})"
            ),
        })
        return done()

    mut, i0, ref_len = apply_edit(model, core, piece, V["p"], V["r"], V["a"])
    wt_aa, wt_stop = translate("N" * pad + core)

    # Pure insertion strictly outside start codon or native stop codon
    if ref_len == 0 and (
        (i0 == 0 and not pad and core[:3] == "ATG") or (i0 == len(core) and wt_stop)
    ):
        is_5p = i0 == 0
        row.update({
            "region": "5utr" if is_5p else "3utr",
            "in_cds": "N",
            "cds_position": "",
            "consequence_class": "5utr_exon" if is_5p else "3utr_exon",
            "consequence_note": "insertion immediately outside the CDS (before start / after stop codon)",
        })
        return done()

    row["cds_position"] = i0 + 1
    if wt_stop and len(wt_aa) == (wt_len if wt_len is not None else len(wt_aa)):
        row["wt_translation_check"] = (
            "ok" if (core[:3] == "ATG" and not pad)
            else "ok_start_not_ATG(incomplete_5prime_cds)"
        )
    else:
        row["wt_translation_check"] = f"warn(stop={wt_stop};start={cds_seq[:3]};len={len(wt_aa)}vs{wt_len})"

    start_aff = (not pad) and core[:3] == "ATG" and i0 < 3 and not (ref_len == 0 and i0 == 0)
    stop_aff = i0 + ref_len > len(core) - 3
    row["start_codon_affected"] = "Y" if start_aff else "N"
    row["stop_codon_affected"] = "Y" if stop_aff else "N"

    if start_aff:
        row.update({
            "consequence_class": "start_lost",
            "consequence_note": "edit overlaps the start codon; no PTC claimed",
        })
        return done()

    mut_full = "N" * pad + mut + (utr3 or "")
    mut_aa, mut_stop = translate(mut_full)
    f = next(
        (k for k in range(min(len(wt_aa), len(mut_aa))) if wt_aa[k] != mut_aa[k]),
        min(len(wt_aa), len(mut_aa)),
    ) + 1

    if mut_stop and wt_stop and mut_aa == wt_aa and (net % 3 != 0 or stop_aff):
        row.update({
            "consequence_class": "stop_retained",
            "ptc_type": "protein_unchanged",
            "predicted_altered_protein_length": len(mut_aa),
            "consequence_note": (
                "stop codon is re-formed and the native protein is unchanged; not a truncating frameshift"
            ),
        })
        return done()

    stop_lost = bool(wt_stop) and f == len(wt_aa) + 1

    if net % 3 == 0 and not stop_lost:
        row["consequence_class"] = "inframe_indel"
        if mut_stop:
            row["predicted_altered_protein_length"] = len(mut_aa)
            expected_len = len(wt_aa) + (net // 3)
            if wt_stop and len(mut_aa) < expected_len:
                stop_res = len(mut_aa) + 1
                row.update({
                    "new_stop_residue": stop_res,
                    "ptc_cds_position": 3 * len(mut_aa) - pad + 1,
                    "ptc_codon": mut_full[3 * len(mut_aa): 3 * len(mut_aa) + 3],
                    "ptc_type": "inframe_stop_gain",
                    "consequence_note": "net length change multiple of 3; creates internal stop codon",
                })
            elif mut_aa == wt_aa:
                row["consequence_note"] = "net length change multiple of 3; protein unchanged (synonymous)"
            else:
                row["consequence_note"] = "net length change is a multiple of 3 on this transcript"
        else:
            row["predicted_altered_protein_length"] = f">={len(mut_aa)}"
            row["consequence_note"] = "net length change multiple of 3; no stop codon found in mutant sequence"
        return done()

    row["consequence_class"] = "stop_lost" if stop_lost else "frameshift"
    row["first_changed_residue"] = f
    ref_aa = THREE.get(wt_aa[f - 1], "Xaa") if f - 1 < len(wt_aa) else ("Ter" if wt_stop else "Xaa")
    alt_aa = THREE.get(mut_aa[f - 1], "Xaa") if f - 1 < len(mut_aa) else "Ter"
    kind = "ext" if stop_lost else "fs"
    if stop_lost:
        row["consequence_note"] = (
            "native stop codon destroyed: C-terminal extension (read-through), not a truncating frameshift"
        )

    if not mut_stop:
        where = "CDS and 3'UTR" if utr3 is not None else "CDS (3'UTR sequence not available)"
        prev = row.get("consequence_note", "")
        row.update({
            "ptc_type": f"no_stop_in_mutant_{'cds_and_3utr' if utr3 is not None else 'cds'}",
            "predicted_altered_protein_length": f">={len(mut_aa)}",
            "consequence_note": (prev + "; " if prev else "") + f"no stop codon within the mutant {where}",
            "predicted_hgvsp": f"p.{ref_aa}{f}{alt_aa}{kind}Ter?",
            "nmd_prediction": "NA" if stop_lost else "unresolved",
            "nmd_reason": (
                "no_stop_in_remaining_mrna(nonstop_decay_candidate)"
                if utr3 is not None
                else "no_new_stop_found(3utr_not_available)"
            ),
        })
        return done()

    stop_res = len(mut_aa) + 1
    ptc_start = 3 * len(mut_aa)
    ptc_end = 3 * stop_res - pad
    in_utr = ptc_end > len(mut)
    wl = len(wt_aa)

    if not wt_stop:
        ptc_type = "wt_incomplete_3prime"
    elif len(mut_aa) < wl:
        ptc_type = "truncating"
    elif len(mut_aa) > wl:
        ptc_type = "extended_beyond_native_stop"
    else:
        ptc_type = "same_length_altered"

    row.update({
        "new_stop_residue": stop_res,
        "ptc_cds_position": ptc_start - pad + 1,
        "ptc_codon": mut_full[ptc_start: ptc_start + 3],
        "predicted_altered_protein_length": len(mut_aa),
        "aberrant_residues": max(len(mut_aa) - (f - 1), 0),
        "ptc_exon_number": ptc_exon_number(model, i0, net, ptc_end, piece_idx),
        "ptc_type": ptc_type,
        "predicted_hgvsp": (
            f"p.{ref_aa}{f}{alt_aa}{kind}Ter{stop_res - f + 1}"
            if f - 1 < len(mut_aa) else f"p.{ref_aa}{f}Ter"
        ),
        "start_proximal": "Y" if ptc_end <= START_PROXIMAL_NT else "",
    })
    if wt_len:
        row["fraction_native_retained"] = round((f - 1) / wt_len, 4)
        row["residues_lost_vs_wt"] = wt_len - len(mut_aa)

    if stop_lost:
        row.update({"nmd_prediction": "NA", "nmd_reason": "stop_lost_extension_not_ptc"})
    elif in_utr:
        row.update({"nmd_prediction": "NMD_escape", "nmd_reason": "stop_in_3utr_readthrough"})
    else:
        pred, reason, j_mut, dist = nmd_call(model, i0 + 1, net, stop_res, pad, piece_idx)
        row.update({
            "nmd_prediction": pred,
            "nmd_reason": reason,
            "last_junction_cds_wt": model["junctions"][-1] if model["junctions"] else "",
            "last_junction_cds_mut": j_mut if j_mut is not None else "",
            "ptc_to_last_junction_nt": dist if dist is not None else "",
        })
    return done()


# --------------------------------------------------------------------------
# Summaries & matrices
# --------------------------------------------------------------------------

def finalise_gene_rows(rows: list[dict], exon_counts: Counter, threshold: float, basis: str = "spanning") -> None:
    if not rows:
        return
    n = len(rows)
    exonic = sum(r["region"] in ("cds", "5utr", "3utr") for r in rows)
    cds = sum(r["region"] == "cds" for r in rows)
    spanning = sum(r.get("in_transcript") in ("Y", "partial") for r in rows)
    lf_all = round(exonic / n, 4)
    lf_span = round(exonic / spanning, 4) if spanning else 0.0
    denom = spanning if basis == "spanning" else n
    lf = lf_span if basis == "spanning" else lf_all
    for r in rows:
        r["locus_exonic_fraction"] = lf_all
        r["locus_exonic_fraction_spanning"] = lf_span
        r["locus_cds_fraction"] = round(cds / n, 4)
        key = r.pop("_exon_key", None)
        if key is not None:
            r["exon_inclusion_fraction"] = round(exon_counts[key] / denom, 4) if denom else ""
            r["exon_class"] = "constitutive" if lf >= threshold else "alternative"


def summarise_variant_gene(vkey: str, gene: str, rows: list[dict], meta: dict) -> dict:
    cc = Counter(r["consequence_class"] for r in rows)
    fs = [r for r in rows if r["consequence_class"] == "frameshift"]
    mane = next((r for r in rows if r["mane_status"] == "MANE_Select"), None)
    canon = next((r for r in rows if str(r["is_canonical"]) == "1"), None)
    nmd = {r["nmd_prediction"] for r in fs if r["nmd_prediction"] in ("NMD_predicted", "NMD_escape")}
    lens = [r["predicted_altered_protein_length"] for r in fs if isinstance(r.get("predicted_altered_protein_length"), int)]
    fr = [float(r["fraction_native_retained"]) for r in fs if r.get("fraction_native_retained") not in ("", None)]
    classes = {r.get("exon_class") for r in fs if r.get("exon_class")}
    return {
        "variant_key": vkey,
        "gene_symbol": gene,
        "group": rows[0]["group"],
        "gene_assignment": meta["gene_assignment"],
        "sources": meta["sources"],
        "clinvar_ids": meta["clinvar_ids"],
        "significance_classes": meta["classes"],
        "gnomad_ac_total": meta["gnomad_ac"],
        "gnomad_af_estimate": meta["gnomad_af"],
        "original_keys": meta["original_keys"],
        "n_transcripts": len(rows),
        "n_frameshift": len(fs),
        "n_inframe_indel": cc["inframe_indel"],
        "n_start_lost": cc["start_lost"],
        "n_stop_lost": cc["stop_lost"],
        "n_stop_retained": cc["stop_retained"],
        "n_utr_exon": cc["5utr_exon"] + cc["3utr_exon"],
        "n_intronic": cc["intron"],
        "n_boundary": cc["boundary_spanning"],
        "n_outside": cc["outside_transcript"],
        "n_unreconstructable": cc["unreconstructable"],
        "frameshift_in_any_transcript": "Y" if fs else "N",
        "frameshift_in_all_transcripts": "Y" if len(fs) == len(rows) else "N",
        "discordant_across_transcripts": "Y" if 0 < len(fs) < len(rows) else "N",
        "locus_exonic_fraction": rows[0]["locus_exonic_fraction"],
        "locus_exonic_fraction_spanning": rows[0]["locus_exonic_fraction_spanning"],
        "exon_class_in_frameshift_tx": "/".join(sorted(classes)),
        "mane_select_id": mane["transcript_id"] if mane else "",
        "mane_select_class": mane["consequence_class"] if mane else "no_mane_select",
        "mane_select_altered_length": mane.get("predicted_altered_protein_length", "") if mane else "",
        "mane_select_nmd": mane["nmd_prediction"] if mane else "",
        "canonical_class": canon["consequence_class"] if canon else "",
        "nmd_discordant": "Y" if len(nmd) > 1 else "N",
        "min_altered_length": min(lens) if lens else "",
        "max_altered_length": max(lens) if lens else "",
        "min_fraction_native_retained": min(fr) if fr else "",
        "max_fraction_native_retained": max(fr) if fr else "",
    }


def summarise_genes(var_rows: list[dict], tx_by_gene: dict[str, list[dict]]) -> list[dict]:
    by = defaultdict(list)
    for v in var_rows:
        by[v["gene_symbol"]].append(v)
    out = []
    for g, vs in sorted(by.items()):
        out.append({
            "gene_symbol": g,
            "group": vs[0]["group"],
            "n_variants": len(vs),
            "n_clinvar_variants": sum("clinvar" in v["sources"] for v in vs),
            "n_gnomad_variants": sum("gnomad" in v["sources"] for v in vs),
            "n_frameshift_in_any_tx": sum(v["frameshift_in_any_transcript"] == "Y" for v in vs),
            "n_discordant_across_tx": sum(v["discordant_across_transcripts"] == "Y" for v in vs),
            "n_frameshift_not_in_mane_select": sum(
                v["frameshift_in_any_transcript"] == "Y"
                and v["mane_select_class"] not in ("frameshift", "no_mane_select")
                for v in vs
            ),
            "n_frameshift_in_alternative_exon": sum("alternative" in v["exon_class_in_frameshift_tx"] for v in vs),
            "n_mane_select_nmd_predicted": sum(v["mane_select_nmd"] == "NMD_predicted" for v in vs),
            "n_mane_select_nmd_escape": sum(v["mane_select_nmd"] == "NMD_escape" for v in vs),
            "n_nmd_discordant": sum(v["nmd_discordant"] == "Y" for v in vs),
            "n_no_frameshift_in_any_tx": sum(v["frameshift_in_any_transcript"] == "N" for v in vs),
            "n_transcripts_in_db": len(tx_by_gene.get(g, [])),
        })
    return out


def matrix_cell(r: dict) -> str:
    c = r["consequence_class"]
    if c == "frameshift":
        tag = {"NMD_predicted": "NMD+", "NMD_escape": "NMD-"}.get(r.get("nmd_prediction"), "NMD?")
        return f"FS|{r.get('predicted_altered_protein_length', '?')}aa|{tag}"
    return {
        "inframe_indel": "IF", "stop_retained": "SR", "stop_lost": "XL", "start_lost": "SL",
        "5utr_exon": "5UTR", "3utr_exon": "3UTR", "intron": "INT",
        "boundary_spanning": "BND", "outside_transcript": "OUT",
    }.get(c, "ERR")


def write_matrices_from_compact(mat_tx_meta: dict, mat_cells: dict) -> int:
    MATRIX_DIR.mkdir(exist_ok=True)
    for gene, txs in mat_tx_meta.items():
        cols = sorted(txs.values())
        header_names = {t: (f"{t}({m})" if m else t) for _, t, m in cols}
        variants = mat_cells[gene]
        with (MATRIX_DIR / f"{gene}.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["variant_key"] + [header_names[t] for _, t, _ in cols])
            for vk in sorted(variants):
                w.writerow([vk] + [variants[vk].get(t, "") for _, t, _ in cols])
    return len(mat_tx_meta)


# --------------------------------------------------------------------------
# Input assembly
# --------------------------------------------------------------------------

def split_genes(s: str) -> list[str]:
    return [g.strip() for g in re.split(r"[;,|]", s or "") if g.strip()]


def pick_gnomad(cur_ac: str, cur_af: str, new_ac: str, new_af: str) -> tuple[str, str, bool]:
    if new_ac == "":
        return cur_ac, cur_af, False
    if cur_ac == "":
        return new_ac, new_af, False
    collided = (new_ac != cur_ac) or (new_af != cur_af)
    a1, a2 = parse_ac(cur_ac), parse_ac(new_ac)
    if a1 is not None and a2 is not None and a2 > a1:
        return new_ac, new_af, collided
    return cur_ac, cur_af, collided


def load_variant_metadata(gene_filter, known_genes) -> tuple[dict[str, dict], int]:
    registry = read_csv(REGISTRY_CSV)
    genes_by_key: dict[str, set] = defaultdict(set)
    gnomad_by_key: dict[str, tuple[str, str]] = {}
    collisions = 0
    if CLINVAR_CSV.exists():
        for r in read_csv(CLINVAR_CSV):
            genes_by_key[r["variant_key"]].update(split_genes(r.get("gene_symbol", "")))
    if GNOMAD_CSV.exists():
        for r in read_csv(GNOMAD_CSV):
            vk = r["variant_key"]
            genes_by_key[vk].update(split_genes(r.get("gene_symbol", "")))
            cur_ac, cur_af = gnomad_by_key.get(vk, ("", ""))
            ac, af, col = pick_gnomad(cur_ac, cur_af, r.get("ac_total", ""), r.get("af_estimate", ""))
            gnomad_by_key[vk] = (ac, af)
            collisions += int(col)
    meta = {}
    for r in registry:
        key = r["variant_key"]
        declared = {g for g in genes_by_key.get(key, set()) if g in known_genes}
        if gene_filter and declared and not ({g.upper() for g in declared} & gene_filter):
            continue
        ac, af = gnomad_by_key.get(key, ("", ""))
        meta[key] = {
            "assembly": r.get("assembly", ""),
            "sources": r.get("sources", ""),
            "clinvar_ids": r.get("clinvar_ids", ""),
            "classes": r.get("significance_classes", ""),
            "genes": declared,
            "gnomad_ac": ac,
            "gnomad_af": af,
        }
    return meta, collisions


def merge_into_grch38(resolved) -> tuple[dict[str, dict], int]:
    merged: dict[str, dict] = {}
    collisions = 0
    for key38, orig, m in resolved:
        e = merged.setdefault(
            key38,
            {"original_keys": set(), "sources": set(), "clinvar_ids": set(),
             "classes": set(), "genes": set(), "gnomad_ac": "", "gnomad_af": ""},
        )
        e["original_keys"].add(orig)
        e["sources"].update(s for s in m["sources"].split(";") if s)
        e["clinvar_ids"].update(s for s in m["clinvar_ids"].split(";") if s)
        e["classes"].update(s for s in m["classes"].split(";") if s)
        e["genes"].update(m["genes"])
        ac, af, col = pick_gnomad(e["gnomad_ac"], e["gnomad_af"], m["gnomad_ac"], m["gnomad_af"])
        e["gnomad_ac"], e["gnomad_af"] = ac, af
        collisions += int(col)
    for e in merged.values():
        for k in ("original_keys", "sources", "clinvar_ids", "classes"):
            e[k] = ";".join(sorted(e[k]))
    return merged, collisions


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def run_connectivity_test() -> None:
    s = make_session()
    print("Test 1: Ensembl /sequence/id type=cds for DMD ENST00000357033 ...")
    r = s.post(f"{ENSEMBL_REST}/sequence/id", json={"ids": ["ENST00000357033"], "type": "cds"}, timeout=REQUEST_TIMEOUT)
    print(f"  HTTP {r.status_code}; body[:300] = {r.text[:300]}")
    print("Test 2: Ensembl /map GRCh37 -> GRCh38 ...")
    r2 = s.get(f"{ENSEMBL_REST}/map/human/GRCh37/21:26960070..26960070:1/GRCh38", timeout=REQUEST_TIMEOUT)
    print(f"  HTTP {r2.status_code}; body[:300] = {r2.text[:300]}")
    print("Test 3: Ensembl VEP POST ...")
    r3 = s.post(
        f"{ENSEMBL_REST}/vep/human/region",
        json={"variants": ["21 26960070 rs116645811 G A . . ."], **VEP_OPTIONS},
        timeout=REQUEST_TIMEOUT,
    )
    print(f"  HTTP {r3.status_code}; body[:300] = {r3.text[:300]}")


def main() -> None:
    raise_csv_field_limit()
    ap = argparse.ArgumentParser(description="Phase 4 transcript-specific variant mapping")
    ap.add_argument("--genes", help="comma-separated gene symbols (default: all in Phase 2 db)")
    ap.add_argument("--no-liftover", action="store_true")
    ap.add_argument("--offline", action="store_true", help="use cached sequences/liftover/VEP only")
    ap.add_argument("--vep-check", action="store_true", help="add Ensembl VEP cross-check columns")
    ap.add_argument(
        "--edge-insertions", choices=["exonic", "skip"], default="exonic",
        help="pure insertions between a CDS exon edge and its intron",
    )
    ap.add_argument("--constitutive-threshold", type=float, default=DEFAULT_CONSTITUTIVE_THRESHOLD)
    ap.add_argument("--constitutive-denominator", choices=["spanning", "all"], default="spanning")
    ap.add_argument("--test", action="store_true", help="connectivity check")
    args = ap.parse_args()
    if args.test:
        run_connectivity_test()
        return

    OUT_DIR.mkdir(exist_ok=True)
    CACHE_DIR.mkdir(exist_ok=True)

    tx_rows = read_csv(TX_CSV)
    tx_by_gene: dict[str, list[dict]] = defaultdict(list)
    for r in tx_rows:
        tx_by_gene[r["gene_symbol"]].append(r)
    known = set(tx_by_gene)
    gene_filter = {g.strip().upper() for g in args.genes.split(",") if g.strip()} if args.genes else None
    search_genes = {g for g in known if not gene_filter or g.upper() in gene_filter}

    meta, gn_col_src = load_variant_metadata(gene_filter, known)
    print(f"{len(meta)} registry entries loaded from Phase 3.")
    if gn_col_src:
        print(f"  ! {gn_col_src} gnomAD source-row AC/AF collision(s) detected; kept max AC.", file=sys.stderr)
    session = None if args.offline else make_session()

    lift_cache: dict = load_json(LIFTOVER_CACHE, {})
    lift_dirty = 0
    skipped: list[dict] = []
    resolved = []
    try:
        for key, m in sorted(meta.items()):
            if not KEY_RE.match(key):
                skipped.append({"variant_key": key, "assembly": m["assembly"],
                                "reason": "unparseable_or_placeholder_key", "sources": m["sources"]})
            elif m["assembly"] == "GRCh38":
                resolved.append((key, key, m))
            elif m["assembly"] == "GRCh37":
                if key not in lift_cache:
                    if args.no_liftover or args.offline:
                        skipped.append({"variant_key": key, "assembly": "GRCh37",
                                        "reason": "grch37_liftover_disabled", "sources": m["sources"]})
                        continue
                    lift_cache[key] = list(liftover_key(session, key))
                    lift_dirty += 1
                    if lift_dirty % 50 == 0:
                        write_json_atomic(LIFTOVER_CACHE, lift_cache)
                k38, why = lift_cache[key]
                if k38:
                    resolved.append((k38, key, m))
                else:
                    skipped.append({"variant_key": key, "assembly": "GRCh37",
                                    "reason": f"liftover_failed:{why}", "sources": m["sources"]})
            else:
                skipped.append({"variant_key": key, "assembly": m["assembly"],
                                "reason": "unknown_assembly", "sources": m["sources"]})
    finally:
        if not args.offline and lift_dirty:
            write_json_atomic(LIFTOVER_CACHE, lift_cache)

    variants, gn_col_merge = merge_into_grch38(resolved)
    gn_collisions = gn_col_src + gn_col_merge
    if gn_col_merge:
        print(f"  ! {gn_col_merge} merged-key gnomAD AC/AF collision(s); kept max AC.", file=sys.stderr)
    print(f"{len(variants)} unique GRCh38 variants ({len(skipped)} registry entries skipped).")

    gene_cache: dict[str, dict] = {}
    gene_bounds: dict[str, tuple[str, int, int] | None] = {}

    def gene_data(gene: str) -> dict:
        if gene in gene_cache:
            return gene_cache[gene]
        f = TX_CACHE_DIR / f"{gene}.json"
        models: dict[str, dict | None] = {}
        raw: dict[str, dict] = {}
        chrom = ""
        g_lo, g_hi = None, None
        if f.exists():
            data = json.loads(f.read_text(encoding="utf-8"))
            chrom = str(data.get("seq_region_name", ""))
            wanted = {t["transcript_id"] for t in tx_by_gene[gene]}
            for tx in data.get("Transcript", []):
                if tx.get("id") in wanted:
                    m = build_model(tx, chrom)
                    models[tx["id"]] = m
                    raw[tx["id"]] = tx
                    if m and m["pieces"]:
                        lo_m, hi_m = m["pieces"][0]["lo"], m["pieces"][-1]["hi"]
                        g_lo = lo_m if g_lo is None else min(g_lo, lo_m)
                        g_hi = hi_m if g_hi is None else max(g_hi, hi_m)
        counts: Counter = Counter()
        for m in models.values():
            if m:
                counts.update({(e["start"], e["end"]) for e in m["exons"]})
        gene_cache[gene] = {"models": models, "exon_counts": counts, "chrom": chrom, "raw": raw}
        gene_bounds[gene] = (chrom, g_lo, g_hi) if (g_lo is not None and g_hi is not None) else None
        return gene_cache[gene]

    def overlap_genes(chrom: str, lo: int, hi: int) -> set[str]:
        out = set()
        for g in search_genes:
            gd = gene_data(g)
            b = gene_bounds[g]
            if b is None or b[0] != chrom or b[2] < lo or b[1] > hi:
                continue
            for m in gd["models"].values():
                if m and m["chrom"] == chrom and m["pieces"]:
                    if m["pieces"][0]["lo"] <= hi and m["pieces"][-1]["hi"] >= lo:
                        out.add(g)
                        break
        return out

    plan = []
    need_cds: set[str] = set()
    for vkey, m in sorted(variants.items()):
        chrom, pos_s, ref, alt = vkey.split(":")
        pos = int(pos_s)
        p, r, a = normalise_variant(pos, ref, alt)
        if not r and not a:
            skipped.append({"variant_key": vkey, "assembly": "GRCh38",
                            "reason": "ref_equals_alt", "sources": m["sources"]})
            continue
        lo, hi = footprint(p, r, a)
        V = {"key": vkey, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
             "p": p, "r": r, "a": a, "lo": lo, "hi": hi}
        genes = {g for g in m["genes"] if g in search_genes}
        assignment = "source_gene"
        if not genes and not m["genes"]:
            genes, assignment = overlap_genes(chrom, lo, hi), "locus_overlap"
        if not genes:
            skipped.append({"variant_key": vkey, "assembly": "GRCh38",
                            "reason": "no_phase2_gene_assignable", "sources": m["sources"]})
            continue
        plan.append((V, genes, dict(m, gene_assignment=assignment)))
        for g in genes:
            gd = gene_data(g)
            for t in tx_by_gene[g]:
                mod = gd["models"].get(t["transcript_id"])
                if mod and mod["chrom"] == chrom:
                    labels, _ = locate(mod, lo, hi)
                    if "cds" in labels:
                        need_cds.add(t["transcript_id"])

    cds_cache = load_cds_cache()
    seq_errors: dict[str, str] = {}
    missing = sorted(need_cds - set(cds_cache))
    if missing and not args.offline:
        print(f"Fetching {len(missing)} transcript CDS sequences from Ensembl ...")
        seq_errors = fetch_cds(session, missing, cds_cache)
    elif missing:
        seq_errors = {t: "cds_not_cached_offline" for t in missing}

    utr_cache = load_utr_cache()
    if not args.offline:
        pending = [t for t in sorted(need_cds) if t in cds_cache and t not in utr_cache]
        if pending:
            print(f"Fetching 3'UTR sequences for {len(pending)} transcripts ...")
            fetch_utr3(session, pending, cds_cache, utr_cache)
    utr_fail = load_utr_failure_reasons()

    n_refit = 0
    refit_reasons: Counter = Counter()
    for gene in sorted({g for _, gs, _ in plan for g in gs}):
        gd = gene_data(gene)
        for t in tx_by_gene[gene]:
            tid = t["transcript_id"]
            if tid not in need_cds:
                continue
            mod, rec, seq = gd["models"].get(tid), utr_cache.get(tid), cds_cache.get(tid)
            if mod is None:
                continue
            mod["reconciliation"], mod["refit_status"], mod["refit_detail"] = "", "", ""
            if not seq:
                continue
            core_len = len(split_pad(seq)[1])
            mismatch = mod["cds_total"] != core_len
            if rec is None:
                mod["refit_status"] = utr_fail.get(tid, "cds_not_found_in_cdna") if tid in utr_cache else "no_cdna_record"
            else:
                new = refit_model(gd["raw"][tid], gd["chrom"], rec["u5"], core_len, rec["cdna_len"])
                if new is None:
                    exon_sum = sum(int(e["end"]) - int(e["start"]) + 1 for e in gd["raw"][tid].get("Exon") or [])
                    mod["refit_status"] = "exon_sum_ne_cdna_len" if exon_sum != rec["cdna_len"] else "refit_cds_total_mismatch"
                    mod["refit_detail"] = f"[exons={exon_sum};cdna={rec['cdna_len']};u5={rec['u5']};cds={core_len}]"
                elif cds_geometry(new) != cds_geometry(mod):
                    new["reconciliation"] = "cds_refit_from_cdna"
                    new["refit_status"] = "refit_ok"
                    new["refit_detail"] = ""
                    gd["models"][tid] = new
                    n_refit += 1
                    continue
            if mismatch:
                refit_reasons[mod["refit_status"] or "no_refit_reason"] += 1
    print(f"{n_refit} transcript CDS models refit from the Ensembl cDNA.")
    if refit_reasons:
        print(
            "  transcripts still mismatching the Ensembl CDS, by refit status: "
            + ", ".join(f"{k}={v}" for k, v in refit_reasons.most_common())
        )

    vep_cache: dict = {}
    vep_errors: dict = {}
    if args.vep_check:
        vep_cache = load_vep_cache()
        if not args.offline:
            print("Running VEP cross-check ...")
            vep_annotate(session, [v["key"] for v, _, _ in plan], vep_cache, vep_errors)

    # Stream transcript_consequences.csv directly; keep compact structures for summaries & matrices
    var_out: list[dict] = []
    mat_tx_meta: dict[str, dict] = defaultdict(dict)
    mat_cells: dict[str, dict] = defaultdict(lambda: defaultdict(dict))
    cc_total: Counter = Counter()
    unrec_notes: Counter = Counter()
    vep_qc: Counter = Counter()
    n_tx_rows = n_fs_no_stop_any = n_fs_no_stop_cds = n_fs_3utr = 0
    n_ref_mm = n_refit_rows = n_edge_rows = n_wt_warn = 0

    with (OUT_DIR / "transcript_consequences.csv").open("w", newline="", encoding="utf-8") as ftx:
        wtx = csv.DictWriter(ftx, fieldnames=TX_FIELDS, extrasaction="ignore")
        wtx.writeheader()
        for V, genes, m in plan:
            by_tx = {tc["transcript_id"]: tc for tc in vep_cache.get(V["key"], []) if tc.get("transcript_id")}
            for gene in sorted(genes):
                gd = gene_data(gene)
                rows = []
                for t in tx_by_gene[gene]:
                    tid = t["transcript_id"]
                    row = analyse(
                        V, gene, t, gd["models"].get(tid), cds_cache.get(tid),
                        seq_errors.get(tid, ""),
                        (utr_cache.get(tid) or {}).get("utr3"),
                        args.edge_insertions,
                    )
                    if args.vep_check:
                        if V["key"] in vep_cache:
                            vep_compare(row, by_tx.get(tid))
                        else:
                            row["vep_concordance"] = f"vep_unavailable:{vep_errors.get(V['key'], 'not_run')}"
                    rows.append(row)
                finalise_gene_rows(rows, gd["exon_counts"], args.constitutive_threshold, args.constitutive_denominator)
                for r in rows:
                    wtx.writerow(r)
                    n_tx_rows += 1
                    c = r["consequence_class"]
                    cc_total[c] += 1
                    if c == "unreconstructable":
                        unrec_notes[r.get("consequence_note", "").split("(")[0][:40] or "other"] += 1
                    if c == "frameshift":
                        no_stop = not isinstance(r.get("new_stop_residue"), int)
                        in_utr_s = r.get("nmd_reason") == "stop_in_3utr_readthrough"
                        n_fs_no_stop_any += int(no_stop)
                        n_fs_no_stop_cds += int(no_stop or in_utr_s)
                        n_fs_3utr += int(in_utr_s)
                    n_ref_mm += int(r.get("ref_check") == "mismatch")
                    n_refit_rows += int(bool(r.get("model_reconciliation")))
                    n_edge_rows += int(r.get("edge_insertion") == "Y")
                    n_wt_warn += int(str(r.get("wt_translation_check", "")).startswith("warn"))
                    if args.vep_check:
                        vep_qc[str(r.get("vep_concordance", "")).split(":")[0]] += 1
                    tid = r["transcript_id"]
                    mat_tx_meta[gene][tid] = (to_int(r["clinical_priority"]) or 9, tid, r["mane_status"])
                    mat_cells[gene][V["key"]][tid] = matrix_cell(r)
                var_out.append(summarise_variant_gene(V["key"], gene, rows, m))

    gene_out = summarise_genes(var_out, tx_by_gene)
    write_csv(OUT_DIR / "variant_summary.csv", var_out, VAR_FIELDS)
    write_csv(OUT_DIR / "gene_summary.csv", gene_out, GENE_FIELDS)
    write_csv(OUT_DIR / "skipped_variants.csv", skipped, ["variant_key", "assembly", "reason", "sources"])
    n_mat = write_matrices_from_compact(mat_tx_meta, mat_cells)

    qc = [
        "Phase 4 QC report",
        "=================",
        f"Registry entries considered                   : {len(meta)}",
        f"Registry entries skipped                      : {len(skipped)}",
    ]
    for reason, n in Counter(s["reason"].split(":")[0] for s in skipped).most_common():
        qc.append(f"    {reason:<44}{n}")
    qc += [
        f"Variant x gene rows                           : {len(var_out)}",
        f"Variant x transcript rows                     : {n_tx_rows}",
        "  by consequence class: " + (", ".join(f"{k}={v}" for k, v in sorted(cc_total.items())) or "none"),
        f"  frameshift rows without stop in CDS (total) : {n_fs_no_stop_cds}",
        f"  frameshift rows with stop in 3'UTR readthru : {n_fs_3utr}",
        f"  frameshift rows without stop (CDS+3'UTR)    : {n_fs_no_stop_any}",
        "  unreconstructable, by note                  : "
        + (", ".join(f"{k}={v}" for k, v in unrec_notes.most_common(5)) or "none"),
        f"  REF mismatches                              : {n_ref_mm}",
        f"  rows on models refit from cDNA              : {n_refit_rows}",
        f"  edge insertions treated as exonic           : {n_edge_rows}",
        f"  WT translation warnings                     : {n_wt_warn}",
        f"  gnomAD AC/AF merge collisions (kept max AC) : {gn_collisions}",
        f"Variants with NO frameshift on any tx         : {sum(v['frameshift_in_any_transcript'] == 'N' for v in var_out)}",
        f"Variants discordant across transcripts        : {sum(v['discordant_across_transcripts'] == 'Y' for v in var_out)}",
        f"Frameshift variants in alternative exons      : {sum('alternative' in v['exon_class_in_frameshift_tx'] for v in var_out)}",
        "Frameshift variants, MANE Select not fs       : "
        + str(sum(
            v["frameshift_in_any_transcript"] == "Y"
            and v["mane_select_class"] not in ("frameshift", "no_mane_select")
            for v in var_out
        )),
        f"Per-gene matrices written                     : {n_mat}",
    ]
    if args.vep_check:
        qc.append("VEP cross-check: " + ", ".join(f"{k}={v}" for k, v in sorted(vep_qc.items())))
    (OUT_DIR / "phase4_qc.txt").write_text("\n".join(qc) + "\n", encoding="utf-8")
    print("\n" + "\n".join(qc))
    print(f"\n  outputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()