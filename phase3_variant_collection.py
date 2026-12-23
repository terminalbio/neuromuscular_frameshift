#!/usr/bin/env python3
"""
Phase 3 - Deduplicated frameshift variant database
==================================================
Collects frameshift variants per Phase 2 gene from:
  1. ClinVar (NCBI E-utilities): splits by CLNSIG class if a gene exceeds 9,999
     hits; reads germline_classification (falling back to clinical_significance);
     maps exact significance tokens without substring collisions; caches raw
     coordinate fields (canonical_spdi, variation_loc, hgvs_cands); normalizes
     canonical_spdi into left-aligned parsimonious VCF coordinates matching
     gnomAD v4 (using Ensembl POST /sequence/region/human for pure-indel left
     anchoring, cached locally in cache/spdi_flanks.json).
  2. gnomAD v4 (GraphQL): computes exact pooled AC/AN/AF from genome + exome,
     records per-cohort filters, skips AC=0 rows, and validates chr:pos:ref:alt.
     Note: gnomAD Gene.variants returns a single gene-level transcript_consequence
     (worst/prioritized), so variants that are frameshift only on minor isoforms
     may be absent from the gnomAD pull.

Usage:
    python phase3_variant_collection.py --source clinvar --refetch  # rebuild ClinVar only
    python phase3_variant_collection.py --source gnomad --resume    # fetch missed gnomAD genes
    python phase3_variant_collection.py --reparse                   # re-parse cached ClinVar/gnomAD
    python phase3_variant_collection.py --genes DMD,NEB             # subset
    python phase3_variant_collection.py --test                      # API connectivity check
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path

try:
    import requests
    from requests.adapters import HTTPAdapter, Retry
except ImportError:
    sys.exit("The 'requests' package is required: pip install requests")

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENSEMBL_REST = "https://rest.ensembl.org"
GNOMAD_API = "https://gnomad.broadinstitute.org/api"
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")
EUTILS_PAUSE = 0.11 if NCBI_API_KEY else 0.35
ENSEMBL_PAUSE = 0.14
GNOMAD_PAUSE = 1.0
REQUEST_TIMEOUT = 90
ESUMMARY_BATCH = 100
ESEARCH_HARD_CAP = 9999
REGION_BATCH_SIZE = 50
FLANK_BP = 16
WIDE_FLANK_BP = 200
BISECT_HTTP_CODES = {400, 404, 422}

PROJECT = Path(__file__).resolve().parent
TX_CSV = PROJECT / "phase2_output" / "transcript_reference.csv"
OUT_DIR = PROJECT / "phase3_output"
CACHE_DIR = OUT_DIR / "cache"
PROGRESS_FILE = OUT_DIR / "phase3_progress.json"
FLANKS_CACHE = CACHE_DIR / "spdi_flanks.json"

PRIMARY_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}
ACGT_RE = re.compile(r"^[ACGT]+$")
VALID_KEY_RE = re.compile(r"^(?:[1-9]|1[0-9]|2[0-2]|X|Y):\d+:[ACGT]+:[ACGT]+$")
SPDI_RE = re.compile(r"^(NC_\d+\.\d+):(\d+):([ACGT]*):([ACGT]*)$")
GENOMIC_HGVS_SUB = re.compile(r"^(NC_\d+\.\d+):g\.(\d+)([ACGT]+)>([ACGT]+)$")
ENSEMBL_ID_REGION_RE = re.compile(r"^chromosome:[^:]+:([^:]+):(\d+):(\d+):(-?1)$")

# Exact NCBI RefSeq chromosome accessions per assembly.
NC_TO_CHR = {
    "NC_000001.11": "1",  "NC_000002.12": "2",  "NC_000003.12": "3",
    "NC_000004.12": "4",  "NC_000005.10": "5",  "NC_000006.12": "6",
    "NC_000007.14": "7",  "NC_000008.11": "8",  "NC_000009.12": "9",
    "NC_000010.11": "10", "NC_000011.10": "11", "NC_000012.12": "12",
    "NC_000013.11": "13", "NC_000014.9":  "14", "NC_000015.10": "15",
    "NC_000016.10": "16", "NC_000017.11": "17", "NC_000018.10": "18",
    "NC_000019.10": "19", "NC_000020.11": "20", "NC_000021.9":  "21",
    "NC_000022.11": "22", "NC_000023.11": "X",  "NC_000024.10": "Y",
}
NC37_TO_CHR = {
    "NC_000001.10": "1",  "NC_000002.11": "2",  "NC_000003.11": "3",
    "NC_000004.11": "4",  "NC_000005.9":  "5",  "NC_000006.11": "6",
    "NC_000007.13": "7",  "NC_000008.10": "8",  "NC_000009.11": "9",
    "NC_000010.10": "10", "NC_000011.9":  "11", "NC_000012.11": "12",
    "NC_000013.10": "13", "NC_000014.8":  "14", "NC_000015.9":  "15",
    "NC_000016.9":  "16", "NC_000017.10": "17", "NC_000018.9":  "18",
    "NC_000019.9":  "19", "NC_000020.10": "20", "NC_000021.8":  "21",
    "NC_000022.10": "22", "NC_000023.10": "X",  "NC_000024.9":  "Y",
}

CLNSIG_TOKEN_MAP = {
    "pathogenic": "P",
    "likely pathogenic": "LP",
    "uncertain significance": "VUS",
    "likely benign": "LB",
    "benign": "B",
}

CLNSIG_SUBTERMS = [
    '"pathogenic"[CLNSIG]',
    '"likely pathogenic"[CLNSIG]',
    '"uncertain significance"[CLNSIG]',
    '"benign"[CLNSIG]',
    '"likely benign"[CLNSIG]',
    '"conflicting classifications of pathogenicity"[CLNSIG]',
    '"conflicting interpretations of pathogenicity"[CLNSIG]',
]

CLINVAR_FIELDS = [
    "source", "gene_symbol", "queried_gene", "variation_id", "variant_key",
    "assembly", "class", "raw_significance", "review_status", "key_source",
    "parse_reason", "variant_type", "canonical_spdi", "title",
]
UNPARSED_FIELDS = [
    "gene_symbol", "queried_gene", "variation_id", "class", "raw_significance",
    "variant_type", "canonical_spdi", "parse_reason", "hgvs_sample", "title",
]
GNOMAD_FIELDS = [
    "source", "gene_symbol", "variant_id", "variant_key", "assembly",
    "ac_total", "an_total", "ac_hom_total", "af_estimate",
    "genome_ac", "genome_an", "genome_filters",
    "exome_ac", "exome_an", "exome_filters",
    "flags", "pass_any",
]
REG_FIELDS = [
    "variant_key", "assembly", "sources", "gene_symbols",
    "clinvar_ids", "significance_classes", "review_statuses",
]

GNOMAD_QUERY = """
query GenepLoF($geneId: String!) {
  gene(gene_id: $geneId, reference_genome: GRCh38) {
    gene_id
    variants(dataset: gnomad_r4) {
      variant_id
      transcript_consequence {
        consequence_terms
      }
      genome { ac an af ac_hom filters }
      exome { ac an af ac_hom filters }
      flags
    }
  }
}
"""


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
    s.headers.update({"User-Agent": "nm-frameshift-phase3/3.0"})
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


def write_json_atomic(path: Path, data) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, path)


def write_csv_atomic(path: Path, rows: list[dict], fields: list[str]) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def _scalar(val):
    if isinstance(val, list):
        return val[0] if val else None
    return val


def _http_status(exc: requests.RequestException) -> int | None:
    resp = getattr(exc, "response", None)
    return resp.status_code if resp is not None else None


def normalize_assembly(asm: str) -> str:
    low = (asm or "").strip().lower()
    if low.startswith(("grch38", "hg38")):
        return "GRCh38"
    if low.startswith(("grch37", "hg19")):
        return "GRCh37"
    return (asm or "").strip()


def classify_clinsig(desc: str) -> str:
    raw = (desc or "").replace("_", " ").strip()
    low = raw.lower()
    if not low:
        return "other"
    if "conflicting" in low:
        return "conflicting"
    tokens: set[str] = set()
    for chunk in re.split(r"[,;|]", low):
        for piece in chunk.split("/"):
            p = piece.strip()
            if p in CLNSIG_TOKEN_MAP:
                tokens.add(CLNSIG_TOKEN_MAP[p])
    if not tokens:
        return "not_provided" if "not provided" in low else "other"
    if tokens == {"P"}:
        return "pathogenic"
    if tokens == {"LP"}:
        return "likely_pathogenic"
    if tokens == {"P", "LP"}:
        return "pathogenic_likely_pathogenic"
    if tokens == {"VUS"}:
        return "vus"
    if tokens == {"LB"}:
        return "likely_benign"
    if tokens == {"B"}:
        return "benign"
    if tokens == {"B", "LB"}:
        return "benign_likely_benign"
    if (tokens & {"P", "LP"}) and (tokens & {"B", "LB"}):
        return "conflicting"
    return "other"


# --------------------------------------------------------------------------
# ClinVar E-utilities
# --------------------------------------------------------------------------

def _esearch_once(session: requests.Session, term: str, retstart: int = 0, retmax: int = 9999) -> tuple[int, list[str], dict]:
    params = {
        "db": "clinvar",
        "term": term,
        "retmode": "json",
        "retstart": retstart,
        "retmax": retmax,
    }
    if NCBI_API_KEY:
        params["api_key"] = NCBI_API_KEY
    resp = session.get(f"{EUTILS}/esearch.fcgi", params=params, timeout=REQUEST_TIMEOUT)
    time.sleep(EUTILS_PAUSE)
    resp.raise_for_status()
    res = resp.json().get("esearchresult") or {}
    return int(res.get("count") or 0), list(res.get("idlist") or []), (res.get("warninglist") or {})


def clinvar_search_gene(session: requests.Session, gene: str) -> tuple[list[str], bool, bool]:
    base = f'{gene}[gene] AND "frameshift variant"[molecular consequence]'
    full_term = f"{base} AND ({' OR '.join(CLNSIG_SUBTERMS)})"
    count, uids, warn = _esearch_once(session, full_term, 0, ESEARCH_HARD_CAP)
    warned = bool(warn.get("phrasesignored") or warn.get("quotedphrasesnotfound"))
    if warned:
        print(f"    ! ClinVar esearch warning for {gene}: {warn}", file=sys.stderr)
    if count <= len(uids):
        return list(dict.fromkeys(uids)), False, warned

    collected: list[str] = []
    capped = False
    for sub in CLNSIG_SUBTERMS:
        sub_term = f"{base} AND {sub}"
        sc, suids, _ = _esearch_once(session, sub_term, 0, ESEARCH_HARD_CAP)
        collected.extend(suids)
        if sc > len(suids):
            capped = True
            print(f"    ! ClinVar CAPPED for {gene} {sub}: {sc} total, {len(suids)} returned", file=sys.stderr)
    return list(dict.fromkeys(collected)), capped, warned


def clinvar_summaries(session: requests.Session, uids: list[str]) -> tuple[list[dict], int]:
    out: list[dict] = []
    err_count = 0
    for i in range(0, len(uids), ESUMMARY_BATCH):
        chunk = uids[i: i + ESUMMARY_BATCH]
        data = {"db": "clinvar", "id": ",".join(chunk), "retmode": "json"}
        if NCBI_API_KEY:
            data["api_key"] = NCBI_API_KEY
        resp = session.post(f"{EUTILS}/esummary.fcgi", data=data, timeout=REQUEST_TIMEOUT)
        time.sleep(EUTILS_PAUSE)
        resp.raise_for_status()
        result = resp.json().get("result") or {}
        for uid in chunk:
            rec = result.get(str(uid))
            if not isinstance(rec, dict) or rec.get("error"):
                err_count += 1
                continue
            out.append(rec)
    return out, err_count


def _collect_hgvs(node, out: list[str]) -> None:
    if isinstance(node, str):
        s = node.strip()
        if s.startswith("NC_") and ":g." in s:
            out.append(s)
    elif isinstance(node, dict):
        acc = node.get("accession_version") or node.get("accession")
        h = node.get("hgvs")
        if isinstance(acc, str) and acc.startswith("NC_") and isinstance(h, str) and h.startswith("g."):
            out.append(f"{acc.strip()}:{h.strip()}")
        for k, v in node.items():
            if k == "title":
                continue
            _collect_hgvs(v, out)
    elif isinstance(node, list):
        for v in node:
            _collect_hgvs(v, out)


def _extract_clinvar_genes(rec: dict, fallback: str) -> str:
    gfield = rec.get("genes")
    syms: list[str] = []
    if isinstance(gfield, list):
        for item in gfield:
            if isinstance(item, dict) and item.get("symbol"):
                syms.append(str(item["symbol"]).strip())
            elif isinstance(item, str) and item.strip():
                syms.append(item.strip())
    elif isinstance(gfield, str) and gfield.strip():
        syms.extend(x.strip() for x in re.split(r"[;,|]", gfield) if x.strip())
    syms = list(dict.fromkeys(syms))
    return ";".join(syms) if syms else fallback


def _extract_raw_coords(rec: dict) -> tuple[str, str, list[dict], list[str]]:
    canonical_spdi = ""
    variant_type = ""
    locs: list[dict] = []

    top_loc = rec.get("variation_loc")
    if isinstance(top_loc, list):
        locs.extend(x for x in top_loc if isinstance(x, dict))

    for vs in rec.get("variation_set") or []:
        if not isinstance(vs, dict):
            continue
        if not canonical_spdi and vs.get("canonical_spdi"):
            canonical_spdi = str(vs["canonical_spdi"]).strip()
        if not variant_type and vs.get("variant_type"):
            variant_type = str(vs["variant_type"]).strip()
        if isinstance(vs.get("variation_loc"), list):
            locs.extend(x for x in vs["variation_loc"] if isinstance(x, dict))

    compact_locs: list[dict] = []
    for loc in locs:
        compact_locs.append({
            "assembly_name": str(_scalar(loc.get("assembly_name")) or ""),
            "chr": str(_scalar(loc.get("chr")) or ""),
            "position_vcf": str(_scalar(loc.get("position_vcf")) or ""),
            "ref": str(
                _scalar(
                    loc.get("reference_allele_vcf")
                    or loc.get("reference_allele")
                    or loc.get("reference")
                    or loc.get("ref")
                ) or ""
            ),
            "alt": str(
                _scalar(
                    loc.get("alternate_allele_vcf")
                    or loc.get("alternate_allele")
                    or loc.get("alt")
                    or loc.get("variant")
                ) or ""
            ),
        })

    hgvs_cands: list[str] = []
    if rec.get("variation_set"):
        _collect_hgvs(rec["variation_set"], hgvs_cands)
    if rec.get("hgvs"):
        _collect_hgvs(rec["hgvs"], hgvs_cands)
    hgvs_cands = list(dict.fromkeys(hgvs_cands))[:10]
    return canonical_spdi, variant_type, compact_locs, hgvs_cands


def collect_clinvar(session: requests.Session, gene: str) -> tuple[list[dict], dict]:
    uids, capped, warned = clinvar_search_gene(session, gene)
    meta = {"n_uids": len(uids), "summary_errors": 0, "capped": capped, "warned": warned}
    if not uids:
        return [], meta
    recs, err_count = clinvar_summaries(session, uids)
    meta["summary_errors"] = err_count
    rows: list[dict] = []
    for rec in recs:
        sigs = rec.get("germline_classification") or rec.get("clinical_significance") or {}
        if isinstance(sigs, dict):
            raw_desc = str(sigs.get("description") or "")
            review = str(sigs.get("review_status") or "")
        else:
            raw_desc = str(sigs or "")
            review = ""
        cls = classify_clinsig(raw_desc)
        spdi, vtype, compact_locs, hgvs_cands = _extract_raw_coords(rec)
        rows.append({
            "source": "clinvar",
            "gene_symbol": _extract_clinvar_genes(rec, gene),
            "queried_gene": gene,
            "variation_id": str(rec.get("uid") or rec.get("accession") or ""),
            "variant_key": "",
            "assembly": "",
            "class": cls,
            "raw_significance": raw_desc,
            "review_status": review,
            "key_source": "",
            "parse_reason": "",
            "variant_type": vtype,
            "canonical_spdi": spdi,
            "variation_loc": compact_locs,
            "hgvs_cands": hgvs_cands,
            "hgvs_sample": hgvs_cands[0][:120] if hgvs_cands else "",
            "title": str(rec.get("title") or "")[:300],
        })
    return rows, meta


# --------------------------------------------------------------------------
# SPDI -> left-aligned parsimonious VCF normalization
# --------------------------------------------------------------------------

def parse_spdi(spdi: str) -> tuple[tuple[str, str, int, str, str] | None, str]:
    s = (spdi or "").strip()
    if not s:
        return None, ""
    m = SPDI_RE.match(s)
    if not m:
        return None, "spdi_non_acgt_or_sv"
    acc, pos0_s, del_seq, ins_seq = m.groups()
    if acc in NC_TO_CHR:
        chrom, asm = NC_TO_CHR[acc], "GRCh38"
    elif acc in NC37_TO_CHR:
        chrom, asm = NC37_TO_CHR[acc], "GRCh37"
    else:
        return None, "spdi_unknown_contig"
    return (chrom, asm, int(pos0_s), del_seq, ins_seq), ""


def flank_region_str(chrom: str, pos0: int, width: int = FLANK_BP) -> str:
    start = max(1, pos0 - width + 1)
    return f"{chrom}:{start}..{pos0}:1"


def load_flanks() -> dict[str, str]:
    if FLANKS_CACHE.exists():
        data = json.loads(FLANKS_CACHE.read_text(encoding="utf-8"))
        if isinstance(data, dict):
            return data
    return {}


def _extract_region_key(entry: dict) -> str:
    q = entry.get("query")
    if isinstance(q, str) and ".." in q:
        return q
    eid = entry.get("id")
    if isinstance(eid, str):
        m = ENSEMBL_ID_REGION_RE.match(eid)
        if m:
            c, s, e, st = m.groups()
            return f"{c}:{s}..{e}:{st}"
    return ""


def fetch_ensembl_flanks(
    session: requests.Session, regions: list[str], flanks: dict[str, str]
) -> int:
    missing = list(dict.fromkeys(r for r in regions if r and r not in flanks))
    if not missing:
        return 0
    print(f"Fetching {len(missing)} GRCh38 flank windows from Ensembl REST for SPDI left-anchoring...")
    fetched = 0
    failed = 0
    batch_num = 0

    def run_batch(batch: list[str]) -> None:
        nonlocal fetched, failed
        try:
            resp = session.post(
                f"{ENSEMBL_REST}/sequence/region/human",
                headers={"Accept": "application/json", "Content-Type": "application/json"},
                json={"regions": batch},
                timeout=REQUEST_TIMEOUT,
            )
            time.sleep(ENSEMBL_PAUSE)
            resp.raise_for_status()
            payload = resp.json()
            if not isinstance(payload, list):
                failed += len(batch)
                return
            matched = 0
            for entry in payload:
                if not isinstance(entry, dict):
                    continue
                rk = _extract_region_key(entry)
                seq = str(entry.get("seq") or "").upper()
                if rk and seq and ACGT_RE.match(seq):
                    flanks[rk] = seq
                    fetched += 1
                    matched += 1
            if matched == 0 and len(payload) == len(batch):
                for rk, entry in zip(batch, payload):
                    seq = str((entry or {}).get("seq") or "").upper()
                    if seq and ACGT_RE.match(seq):
                        flanks[rk] = seq
                        fetched += 1
        except requests.RequestException as exc:
            if len(batch) > 1 and _http_status(exc) in BISECT_HTTP_CODES:
                mid = len(batch) // 2
                run_batch(batch[:mid])
                run_batch(batch[mid:])
            else:
                failed += len(batch)
                print(f"    ! /sequence/region/human failed ({exc.__class__.__name__}: {exc})", file=sys.stderr)

    try:
        total_batches = (len(missing) + REGION_BATCH_SIZE - 1) // REGION_BATCH_SIZE
        for start in range(0, len(missing), REGION_BATCH_SIZE):
            batch_num += 1
            run_batch(missing[start: start + REGION_BATCH_SIZE])
            if batch_num % 20 == 0 or batch_num == total_batches:
                write_json_atomic(FLANKS_CACHE, flanks)
                print(f"  [flanks {batch_num}/{total_batches}] fetched={fetched}, failed={failed}")
    finally:
        write_json_atomic(FLANKS_CACHE, flanks)
    return failed


def _fetch_wide_flank(session: requests.Session, chrom: str, end_pos1: int, flanks: dict[str, str]) -> str:
    if end_pos1 < 1:
        return ""
    rk = flank_region_str(chrom, end_pos1, WIDE_FLANK_BP)
    if rk in flanks:
        return flanks[rk]
    try:
        resp = session.get(
            f"{ENSEMBL_REST}/sequence/region/human/{rk}",
            headers={"Accept": "application/json"},
            timeout=REQUEST_TIMEOUT,
        )
        time.sleep(ENSEMBL_PAUSE)
        if resp.status_code == 200:
            seq = str((resp.json() or {}).get("seq") or "").upper()
            if seq and ACGT_RE.match(seq):
                flanks[rk] = seq
                return seq
    except (requests.RequestException, ValueError):
        pass
    return ""


def _normalize_pure_indel(
    chrom: str,
    pos0: int,
    ref: str,
    alt: str,
    flank: str,
    session: requests.Session | None,
    flanks: dict[str, str],
) -> tuple[int, str, str] | None:
    """Tan et al. (2015) parsimonious left-alignment for a pure indel."""
    if not flank:
        return None
    anchor_pos1 = pos0 + 1
    buf = flank
    # Prepend immediate left-anchor base (1-based pos0).
    anchor_pos1 -= 1
    b = buf[-1]
    buf = buf[:-1]
    ref = b + ref
    alt = b + alt

    widened = False
    while ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
        if not ref or not alt:
            if not buf:
                if anchor_pos1 <= 1 or widened or session is None:
                    return None
                wide = _fetch_wide_flank(session, chrom, anchor_pos1 - 1, flanks)
                widened = True
                if not wide:
                    return None
                buf = wide
            anchor_pos1 -= 1
            b = buf[-1]
            buf = buf[:-1]
            ref = b + ref
            alt = b + alt

    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        anchor_pos1 += 1

    if anchor_pos1 < 1 or ref == alt or not (ACGT_RE.match(ref) and ACGT_RE.match(alt)):
        return None
    return anchor_pos1, ref, alt


def _fallback_key(rec: dict) -> tuple[str, str, str, str]:
    """Fallback when SPDI is missing or cannot be left-anchored."""
    vcf_hits: list[tuple[int, str, str]] = []
    for loc in rec.get("variation_loc") or []:
        if not isinstance(loc, dict):
            continue
        asm = normalize_assembly(str(loc.get("assembly_name") or ""))
        if asm not in ("GRCh38", "GRCh37"):
            continue
        chrom = str(loc.get("chr") or "").strip()
        if chrom.lower().startswith("chr"):
            chrom = chrom[3:]
        if chrom not in PRIMARY_CHROMS:
            continue
        pos_s = str(loc.get("position_vcf") or "").strip()
        ref = str(loc.get("ref") or "").strip().upper()
        alt = str(loc.get("alt") or "").strip().upper()
        if not pos_s.isdigit() or int(pos_s) <= 0:
            continue
        if not (ACGT_RE.match(ref) and ACGT_RE.match(alt)) or ref == alt:
            continue
        key = f"{chrom}:{int(pos_s)}:{ref}:{alt}"
        if VALID_KEY_RE.match(key):
            vcf_hits.append((0 if asm == "GRCh38" else 1, key, asm))
    if vcf_hits:
        vcf_hits.sort(key=lambda t: t[0])
        _, key, asm = vcf_hits[0]
        return key, asm, "variation_loc", ""

    sub_hits: list[tuple[int, str, str]] = []
    for text in rec.get("hgvs_cands") or []:
        m = GENOMIC_HGVS_SUB.match(str(text).strip())
        if not m:
            continue
        acc, pos_s, ref, alt = m.groups()
        if int(pos_s) <= 0 or ref == alt:
            continue
        if acc in NC_TO_CHR:
            chrom, asm = NC_TO_CHR[acc], "GRCh38"
        elif acc in NC37_TO_CHR:
            chrom, asm = NC37_TO_CHR[acc], "GRCh37"
        else:
            continue
        key = f"{chrom}:{int(pos_s)}:{ref}:{alt}"
        if VALID_KEY_RE.match(key):
            sub_hits.append((0 if asm == "GRCh38" else 1, key, asm))
    if sub_hits:
        sub_hits.sort(key=lambda t: t[0])
        _, key, asm = sub_hits[0]
        return key, asm, "hgvs_sub", ""

    if rec.get("hgvs_cands"):
        return "", "", "", "hgvs_no_vcf_alleles"
    return "", "", "", "no_parseable_genomic_coord"


def resolve_clinvar_keys(clinvar_rows: list[dict], session: requests.Session | None) -> int:
    flanks = load_flanks()
    needed_regions: list[str] = []
    parsed_cache: list[tuple[tuple[str, str, int, str, str] | None, str, str, str]] = []

    for r in clinvar_rows:
        spdi_parsed, spdi_err = parse_spdi(r.get("canonical_spdi", ""))
        if spdi_parsed is None:
            parsed_cache.append((None, spdi_err, "", ""))
            continue
        chrom, asm, pos0, raw_del, raw_ins = spdi_parsed
        d, i = raw_del, raw_ins
        while d and i and d[-1] == i[-1]:
            d = d[:-1]
            i = i[:-1]
        if not d and not i:
            parsed_cache.append((None, "spdi_noop", "", ""))
            continue
        if (not d or not i) and asm == "GRCh38" and pos0 >= 1:
            needed_regions.append(flank_region_str(chrom, pos0, FLANK_BP))
        parsed_cache.append((spdi_parsed, "", d, i))

    flank_failures = 0
    if session is not None and needed_regions:
        flank_failures = fetch_ensembl_flanks(session, needed_regions, flanks)

    flanks_dirty = False
    for r, (spdi_parsed, spdi_err, d, i) in zip(clinvar_rows, parsed_cache):
        if spdi_parsed is not None:
            chrom, asm, pos0, raw_del, raw_ins = spdi_parsed
            if d and i:
                while len(d) > 1 and len(i) > 1 and d[0] == i[0]:
                    d = d[1:]
                    i = i[1:]
                    pos0 += 1
                key = f"{chrom}:{pos0 + 1}:{d}:{i}"
                if VALID_KEY_RE.match(key):
                    r["variant_key"] = key
                    r["assembly"] = asm
                    r["key_source"] = "spdi_exact"
                    r["parse_reason"] = ""
                    continue
            else:
                if asm == "GRCh38" and pos0 >= 1:
                    rk = flank_region_str(chrom, pos0, FLANK_BP)
                    flank = flanks.get(rk, "")
                    if flank:
                        prev_len = len(flanks)
                        norm = _normalize_pure_indel(chrom, pos0, d, i, flank, session, flanks)
                        if len(flanks) != prev_len:
                            flanks_dirty = True
                        if norm is not None:
                            p1, ref_n, alt_n = norm
                            key = f"{chrom}:{p1}:{ref_n}:{alt_n}"
                            if VALID_KEY_RE.match(key):
                                r["variant_key"] = key
                                r["assembly"] = "GRCh38"
                                r["key_source"] = "spdi_left_anchored"
                                r["parse_reason"] = ""
                                continue
                # Fallback if flank unavailable (or GRCh37 SPDI) and raw alleles are non-empty.
                if raw_del and raw_ins and raw_del != raw_ins:
                    key = f"{chrom}:{pos0 + 1}:{raw_del}:{raw_ins}"
                    if VALID_KEY_RE.match(key):
                        r["variant_key"] = key
                        r["assembly"] = asm
                        r["key_source"] = "spdi_unanchored"
                        r["parse_reason"] = ""
                        continue
                spdi_err = "spdi_flank_missing" if asm == "GRCh38" else "spdi_grch37_indel"

        key, asm, ksrc, fb_reason = _fallback_key(r)
        if key:
            r["variant_key"] = key
            r["assembly"] = asm
            r["key_source"] = ksrc
            r["parse_reason"] = ""
        else:
            r["variant_key"] = ""
            r["assembly"] = ""
            r["key_source"] = ""
            r["parse_reason"] = spdi_err or fb_reason

    if flanks_dirty:
        write_json_atomic(FLANKS_CACHE, flanks)
    return flank_failures


# --------------------------------------------------------------------------
# gnomAD v4
# --------------------------------------------------------------------------

def normalize_gnomad_variant_id(vid: str) -> str:
    s = (vid or "").strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    parts = s.split("-")
    if len(parts) != 4:
        return ""
    chrom, pos_s, ref, alt = parts[0], parts[1], parts[2].upper(), parts[3].upper()
    if not pos_s.isdigit() or int(pos_s) <= 0:
        return ""
    key = f"{chrom}:{int(pos_s)}:{ref}:{alt}"
    return key if VALID_KEY_RE.match(key) else ""


def collect_gnomad(session: requests.Session, ensembl_gene_id: str, sym: str) -> tuple[list[dict], dict]:
    meta = {"gene_null": False, "zero_ac_skipped": 0, "bad_variant_id": 0}
    if not ensembl_gene_id:
        meta["gene_null"] = True
        return [], meta
    resp = session.post(
        GNOMAD_API,
        json={"query": GNOMAD_QUERY, "variables": {"geneId": ensembl_gene_id}},
        timeout=REQUEST_TIMEOUT,
    )
    time.sleep(GNOMAD_PAUSE)
    if resp.status_code != 200:
        raise requests.HTTPError(f"gnomAD HTTP {resp.status_code}: {resp.text[:200]}", response=resp)
    try:
        payload = resp.json()
    except ValueError as exc:
        raise requests.HTTPError(f"gnomAD non-JSON response: {resp.text[:200]}") from exc
    if payload.get("errors"):
        raise requests.HTTPError(f"gnomAD GraphQL errors: {payload['errors'][:2]}")

    gene = (payload.get("data") or {}).get("gene")
    if gene is None:
        meta["gene_null"] = True
        print(f"    ! gnomAD returned gene=null for {sym} ({ensembl_gene_id})", file=sys.stderr)
        return [], meta

    rows: list[dict] = []
    for v in gene.get("variants") or []:
        tc = v.get("transcript_consequence") or {}
        if "frameshift_variant" not in set(tc.get("consequence_terms") or []):
            continue
        vid = str(v.get("variant_id") or "")
        vkey = normalize_gnomad_variant_id(vid)
        if not vkey:
            meta["bad_variant_id"] += 1
            continue

        g = v.get("genome") or {}
        e = v.get("exome") or {}
        g_ac = int(g.get("ac") or 0)
        g_an = int(g.get("an") or 0)
        e_ac = int(e.get("ac") or 0)
        e_an = int(e.get("an") or 0)
        ac_total = g_ac + e_ac
        an_total = g_an + e_an
        if ac_total <= 0:
            meta["zero_ac_skipped"] += 1
            continue
        af_est = round(ac_total / an_total, 10) if an_total > 0 else ""

        g_filt = list(g.get("filters") or [])
        e_filt = list(e.get("filters") or [])
        pass_any = "Y" if ((g_ac > 0 and not g_filt) or (e_ac > 0 and not e_filt)) else "N"

        rows.append({
            "source": "gnomad",
            "gene_symbol": sym,
            "variant_id": vid,
            "variant_key": vkey,
            "assembly": "GRCh38",
            "ac_total": ac_total,
            "an_total": an_total,
            "ac_hom_total": int(g.get("ac_hom") or 0) + int(e.get("ac_hom") or 0),
            "af_estimate": af_est,
            "genome_ac": g_ac,
            "genome_an": g_an,
            "genome_filters": ";".join(g_filt),
            "exome_ac": e_ac,
            "exome_an": e_an,
            "exome_filters": ";".join(e_filt),
            "flags": ";".join(v.get("flags") or []),
            "pass_any": pass_any,
        })
    return rows, meta


# --------------------------------------------------------------------------
# Deduplication & registry assembly
# --------------------------------------------------------------------------

def dedup_clinvar(rows: list[dict]) -> list[dict]:
    by_id: dict[str, dict] = {}
    no_id: list[dict] = []
    for r in rows:
        vid = r.get("variation_id", "")
        if not vid:
            no_id.append(r)
            continue
        if vid not in by_id:
            cp = dict(r)
            cp["_genes"] = {g.strip() for g in re.split(r"[;,|]", r.get("gene_symbol", "")) if g.strip()}
            cp["_qgenes"] = {g.strip() for g in re.split(r"[;,|]", r.get("queried_gene", "")) if g.strip()}
            by_id[vid] = cp
        else:
            e = by_id[vid]
            e["_genes"].update(g.strip() for g in re.split(r"[;,|]", r.get("gene_symbol", "")) if g.strip())
            e["_qgenes"].update(g.strip() for g in re.split(r"[;,|]", r.get("queried_gene", "")) if g.strip())
            if not e.get("canonical_spdi") and r.get("canonical_spdi"):
                e["canonical_spdi"] = r["canonical_spdi"]
            if not e.get("variation_loc") and r.get("variation_loc"):
                e["variation_loc"] = r["variation_loc"]
            if not e.get("hgvs_cands") and r.get("hgvs_cands"):
                e["hgvs_cands"] = r["hgvs_cands"]
    out: list[dict] = []
    for e in by_id.values():
        e["gene_symbol"] = ";".join(sorted(e.pop("_genes")))
        e["queried_gene"] = ";".join(sorted(e.pop("_qgenes")))
        out.append(e)
    out.extend(no_id)
    return out


def dedup_gnomad(rows: list[dict]) -> list[dict]:
    seen: dict[tuple[str, str], dict] = {}
    for r in rows:
        k = (r.get("variant_key", ""), r.get("gene_symbol", ""))
        if not k[0]:
            continue
        cur = seen.get(k)
        if cur is None or int(r.get("ac_total") or 0) > int(cur.get("ac_total") or 0):
            seen[k] = r
    return sorted(seen.values(), key=lambda r: (r["variant_key"], r["gene_symbol"]))


def build_registry(clinvar_rows: list[dict], gnomad_rows: list[dict]) -> list[dict]:
    reg: dict[tuple[str, str], dict] = {}
    for r in clinvar_rows + gnomad_rows:
        key = r.get("variant_key", "")
        asm = r.get("assembly", "")
        if not key or asm not in ("GRCh38", "GRCh37"):
            continue
        e = reg.setdefault(
            (key, asm),
            {
                "variant_key": key,
                "assembly": asm,
                "sources": set(),
                "genes": set(),
                "clinvar_ids": set(),
                "classes": set(),
                "reviews": set(),
            },
        )
        e["sources"].add(r["source"])
        e["genes"].update(g.strip() for g in re.split(r"[;,|]", r.get("gene_symbol", "")) if g.strip())
        if r["source"] == "clinvar":
            if r.get("variation_id"):
                e["clinvar_ids"].add(r["variation_id"])
            if r.get("class"):
                e["classes"].add(r["class"])
            if r.get("review_status"):
                e["reviews"].add(r["review_status"])

    out = [
        {
            "variant_key": e["variant_key"],
            "assembly": e["assembly"],
            "sources": ";".join(sorted(e["sources"])),
            "gene_symbols": ";".join(sorted(e["genes"])),
            "clinvar_ids": ";".join(sorted(e["clinvar_ids"])),
            "significance_classes": ";".join(sorted(e["classes"])),
            "review_statuses": ";".join(sorted(e["reviews"])),
        }
        for e in reg.values()
    ]
    out.sort(key=lambda r: (r["variant_key"], r["assembly"]))
    return out


def load_genes(gene_filter: list[str] | None) -> tuple[list[dict], list[dict]]:
    if not TX_CSV.exists():
        sys.exit(f"Phase 2 transcript database not found at {TX_CSV}. Run phase2 first.")
    genes: dict[str, dict] = {}
    with TX_CSV.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            sym = (r.get("gene_symbol") or "").strip()
            if sym:
                genes.setdefault(
                    sym,
                    {"symbol": sym, "group": r.get("group", ""), "ensembl_gene_id": r.get("ensembl_gene_id", "")},
                )
    all_genes = [g for _, g in sorted(genes.items())]
    if gene_filter:
        wanted = {g.strip().upper() for g in gene_filter if g.strip()}
        return [g for g in all_genes if g["symbol"].upper() in wanted], all_genes
    return all_genes, all_genes


def load_progress() -> dict:
    if PROGRESS_FILE.exists():
        raw = json.loads(PROGRESS_FILE.read_text(encoding="utf-8"))
        return {
            "clinvar_done": list(dict.fromkeys(raw.get("clinvar_done") or [])),
            "gnomad_done": list(dict.fromkeys(raw.get("gnomad_done") or [])),
        }
    return {"clinvar_done": [], "gnomad_done": []}


def is_stale_clinvar_cache(rows: list[dict]) -> bool:
    return bool(rows) and "canonical_spdi" not in rows[0]


def is_stale_gnomad_cache(rows: list[dict]) -> bool:
    return bool(rows) and "an_total" not in rows[0]


def main() -> None:
    raise_csv_field_limit()
    ap = argparse.ArgumentParser(description="Phase 3 frameshift variant collection")
    ap.add_argument("--genes", help="comma-separated gene symbols (default: all Phase 2 genes)")
    ap.add_argument("--source", choices=["clinvar", "gnomad", "both"], default="both")
    ap.add_argument("--resume", action="store_true", help="skip sources already cached (current schema) and marked done")
    ap.add_argument("--refetch", action="store_true", help="ignore cache and re-fetch ONLY the selected --source")
    ap.add_argument("--reparse", action="store_true", help="skip ClinVar/gnomAD fetching; re-parse cache and rebuild CSVs")
    ap.add_argument("--test", action="store_true", help="API connectivity check")
    args = ap.parse_args()

    if args.test:
        session = make_session()
        print("Test 1: ClinVar esummary for RINT1 variation 1005692 ...")
        r = session.get(f"{EUTILS}/esummary.fcgi", params={"db": "clinvar", "id": "1005692", "retmode": "json"}, timeout=60)
        print(f"  HTTP {r.status_code}; canonical_spdi = {r.json()['result']['1005692']['variation_set'][0].get('canonical_spdi')}")
        print("Test 2: Ensembl POST /sequence/region/human for 7:105563826..105563841:1 ...")
        r2 = session.post(
            f"{ENSEMBL_REST}/sequence/region/human",
            headers={"Accept": "application/json", "Content-Type": "application/json"},
            json={"regions": ["7:105563826..105563841:1"]},
            timeout=60,
        )
        print(f"  HTTP {r2.status_code}; body[:300] = {r2.text[:300]}")
        print("Test 3: gnomAD GraphQL gene query for DMD (ENSG00000198947) ...")
        r3 = session.post(GNOMAD_API, json={"query": GNOMAD_QUERY, "variables": {"geneId": "ENSG00000198947"}}, timeout=REQUEST_TIMEOUT)
        print(f"  HTTP {r3.status_code}; body[:300] = {r3.text[:300]}")
        return

    OUT_DIR.mkdir(exist_ok=True)
    CACHE_DIR.mkdir(exist_ok=True)
    progress = load_progress()
    cv_done = set(progress["clinvar_done"])
    gn_done = set(progress["gnomad_done"])
    if args.refetch and not args.reparse:
        if args.source in ("clinvar", "both"):
            cv_done = set()
        if args.source in ("gnomad", "both"):
            gn_done = set()

    target_genes, all_genes = load_genes(args.genes.split(",") if args.genes else None)
    print(f"{len(target_genes)} gene(s) targeted ({len(all_genes)} total in Phase 2 db).")

    session = make_session()
    cv_capped: list[str] = []
    cv_warned: list[str] = []
    cv_sum_errs = 0
    cv_fetch_errs: list[str] = []
    gn_nulls: list[str] = []
    gn_zero_ac = 0
    gn_bad_id = 0
    gn_fetch_errs: list[str] = []

    if not args.reparse:
        for i, g in enumerate(target_genes, 1):
            sym = g["symbol"]
            cv_file = CACHE_DIR / f"{sym}_clinvar.json"
            gn_file = CACHE_DIR / f"{sym}_gnomad.json"

            if args.source in ("clinvar", "both"):
                cached_cv = None
                if cv_file.exists() and not args.refetch:
                    try:
                        cached_cv = json.loads(cv_file.read_text(encoding="utf-8"))
                    except ValueError:
                        cached_cv = None
                stale_cv = cached_cv is not None and is_stale_clinvar_cache(cached_cv)
                skip_cv = args.resume and not args.refetch and sym in cv_done and cached_cv is not None and not stale_cv
                if not skip_cv:
                    if cached_cv is not None and not args.refetch and not stale_cv:
                        cv_done.add(sym)
                    else:
                        try:
                            rows, meta = collect_clinvar(session, sym)
                            write_json_atomic(cv_file, rows)
                            cv_done.add(sym)
                            cv_sum_errs += meta["summary_errors"]
                            if meta["capped"]:
                                cv_capped.append(sym)
                            if meta["warned"]:
                                cv_warned.append(sym)
                        except requests.RequestException as exc:
                            cv_fetch_errs.append(f"{sym}:{exc.__class__.__name__}")
                            print(f"  [{i}] {sym}: ClinVar error ({exc.__class__.__name__}: {exc}); will retry", file=sys.stderr)

            if args.source in ("gnomad", "both"):
                cached_gn = None
                if gn_file.exists() and not args.refetch:
                    try:
                        cached_gn = json.loads(gn_file.read_text(encoding="utf-8"))
                    except ValueError:
                        cached_gn = None
                stale_gn = cached_gn is not None and is_stale_gnomad_cache(cached_gn)
                skip_gn = args.resume and not args.refetch and sym in gn_done and cached_gn is not None and not stale_gn
                if not skip_gn:
                    if cached_gn is not None and not args.refetch and not stale_gn:
                        gn_done.add(sym)
                    else:
                        try:
                            rows, meta = collect_gnomad(session, g["ensembl_gene_id"], sym)
                            gn_zero_ac += meta["zero_ac_skipped"]
                            gn_bad_id += meta["bad_variant_id"]
                            if meta["gene_null"]:
                                gn_nulls.append(sym)
                            else:
                                write_json_atomic(gn_file, rows)
                                gn_done.add(sym)
                        except requests.RequestException as exc:
                            gn_fetch_errs.append(f"{sym}:{exc.__class__.__name__}")
                            print(f"  [{i}] {sym}: gnomAD error ({exc.__class__.__name__}: {exc}); will retry", file=sys.stderr)

            progress["clinvar_done"] = sorted(cv_done)
            progress["gnomad_done"] = sorted(gn_done)
            write_json_atomic(PROGRESS_FILE, progress)
            if i % 25 == 0 or i == len(target_genes):
                print(f"  [{i}/{len(target_genes)}] processed (cv_done={len(cv_done)}, gn_done={len(gn_done)})")

    build_genes = target_genes if (args.genes and not args.resume and not args.reparse) else all_genes
    cv_raw: list[dict] = []
    gn_raw: list[dict] = []
    stale_cv_genes: list[str] = []
    stale_gn_genes: list[str] = []
    for g in build_genes:
        sym = g["symbol"]
        cv_file = CACHE_DIR / f"{sym}_clinvar.json"
        gn_file = CACHE_DIR / f"{sym}_gnomad.json"
        if cv_file.exists():
            d = json.loads(cv_file.read_text(encoding="utf-8"))
            if is_stale_clinvar_cache(d):
                stale_cv_genes.append(sym)
            cv_raw.extend(d)
        if gn_file.exists():
            d = json.loads(gn_file.read_text(encoding="utf-8"))
            if is_stale_gnomad_cache(d):
                stale_gn_genes.append(sym)
            gn_raw.extend(d)

    clinvar_all = dedup_clinvar(cv_raw)
    flank_failures = resolve_clinvar_keys(clinvar_all, session)
    clinvar_all.sort(key=lambda r: (r.get("variant_key") == "", r.get("variant_key", ""), r.get("variation_id", "")))

    gnomad_all = dedup_gnomad(gn_raw)
    unparsed = [r for r in clinvar_all if not r.get("variant_key")]
    registry = build_registry(clinvar_all, gnomad_all)

    write_csv_atomic(OUT_DIR / "clinvar_frameshift.csv", clinvar_all, CLINVAR_FIELDS)
    write_csv_atomic(OUT_DIR / "clinvar_unparsed.csv", unparsed, UNPARSED_FIELDS)
    write_csv_atomic(OUT_DIR / "gnomad_frameshift.csv", gnomad_all, GNOMAD_FIELDS)
    write_csv_atomic(OUT_DIR / "variant_registry.csv", registry, REG_FIELDS)

    cv_classes = Counter(r.get("class", "") for r in clinvar_all)
    cv_asm = Counter(r.get("assembly", "") or "(empty)" for r in clinvar_all)
    cv_ksrc = Counter(r.get("key_source", "") or "(unparsed)" for r in clinvar_all)
    unp_reason = Counter(r.get("parse_reason", "") or "unknown" for r in unparsed)
    reg_asm = Counter(r["assembly"] for r in registry)
    reg_src = Counter(r["sources"] for r in registry)
    gn_pass = sum(r.get("pass_any") == "Y" for r in gnomad_all)
    key_collisions = len(registry) - len({r["variant_key"] for r in registry})

    qc = [
        "Phase 3 QC report",
        "=================",
        f"Genes included in output CSVs         : {len(build_genes)}",
        f"ClinVar unique records (by var_id)    : {len(clinvar_all)}",
        f"  keyed                               : {len(clinvar_all) - len(unparsed)}",
        f"  unparsed (see clinvar_unparsed.csv) : {len(unparsed)}",
        "  by assembly                         : " + (", ".join(f"{k}={v}" for k, v in sorted(cv_asm.items())) or "none"),
        "  by key_source                       : " + (", ".join(f"{k}={v}" for k, v in sorted(cv_ksrc.items())) or "none"),
        "  by class                            : " + (", ".join(f"{k}={v}" for k, v in cv_classes.most_common()) or "none"),
        "  unparsed reasons                    : " + (", ".join(f"{k}={v}" for k, v in unp_reason.most_common()) or "none"),
        f"  SPDI flank fetch failures           : {flank_failures}",
        f"  stale ClinVar caches remaining      : {len(stale_cv_genes)} {stale_cv_genes[:10] if stale_cv_genes else ''}",
        f"  ClinVar summary errors this run     : {cv_sum_errs}",
        f"  ClinVar capped genes this run       : {len(cv_capped)} {cv_capped[:10] if cv_capped else ''}",
        f"  ClinVar warning genes this run      : {len(cv_warned)} {cv_warned[:10] if cv_warned else ''}",
        f"  ClinVar fetch errors this run       : {len(cv_fetch_errs)} {cv_fetch_errs[:10] if cv_fetch_errs else ''}",
        f"gnomAD rows (unique var x gene)       : {len(gnomad_all)}",
        f"  pass_any=Y (PASS in >=1 cohort)     : {gn_pass}",
        f"  AC=0 skipped this run               : {gn_zero_ac}",
        f"  bad variant_id skipped this run     : {gn_bad_id}",
        f"  gene=null this run                  : {len(gn_nulls)} {gn_nulls[:10] if gn_nulls else ''}",
        f"  stale gnomAD caches remaining       : {len(stale_gn_genes)} {stale_gn_genes[:10] if stale_gn_genes else ''}",
        f"  gnomAD fetch errors this run        : {len(gn_fetch_errs)} {gn_fetch_errs[:10] if gn_fetch_errs else ''}",
        f"Registry entries (key x assembly)     : {len(registry)}",
        "  by assembly                         : " + (", ".join(f"{k}={v}" for k, v in sorted(reg_asm.items())) or "none"),
        "  by source                           : " + (", ".join(f"{k}={v}" for k, v in sorted(reg_src.items())) or "none"),
        f"  cross-assembly identical key pairs  : {key_collisions}",
    ]
    (OUT_DIR / "phase3_qc.txt").write_text("\n".join(qc) + "\n", encoding="utf-8")
    print("\n" + "\n".join(qc))
    print(f"\n  outputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()