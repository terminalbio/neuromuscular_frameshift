import difflib
import pathlib
import shutil

path = pathlib.Path("synthesize_pipeline.py")
bak = pathlib.Path("synthesize_pipeline.py.bak")

raw = path.read_bytes()
has_bom = raw.startswith(b"\xef\xbb\xbf")
src = raw.decode("utf-8-sig" if has_bom else "utf-8")
updated = src

patches = [
    (
        "Stage 3 ClinVar bucketing (line 797)",
        'sig_b = clinvar_sig_bucket(reg.get("significance_classes") or vra.get("clinvar_class", ""))',
        'sig_b = clinvar_sig_bucket(reg.get("significance_classes", ""))',
    ),
    (
        "Stage 7 pre-write drop label (line 857)",
        "Stage 7 not_entirely_in_ref   : {len(p7_dropped_rows)} ",
        "Stage 7 not_entirely_in_ref   : {len(p7_dropped_rows)} in CSV / {len(l2p_mfs_missing_in_p7)} pre-write missing ",
    ),
]

for label, old, new in patches:
    if new in updated:
        print(f"[SKIP - already patched] {label}")
        continue
    count = updated.count(old)
    if count != 1:
        raise RuntimeError(f"Expected 1 match for {label}, found {count}. No file modified.")
    updated = updated.replace(old, new, 1)
    print(f"[PATCHED] {label}")

# Verify Python syntax before writing
compile(updated, str(path), "exec")

if updated != src:
    if not bak.exists():
        shutil.copy2(path, bak)
        print(f"[BACKUP] Saved original to {bak}")
    out_bytes = (b"\xef\xbb\xbf" if has_bom else b"") + updated.encode("utf-8")
    path.write_bytes(out_bytes)
    print(f"[SAVED] {path} (syntax verified)")
    for line in difflib.unified_diff(
        src.splitlines(), updated.splitlines(), fromfile=str(bak), tofile=str(path), lineterm="", n=1
    ):
        print(line)
else:
    print("[NO CHANGES] File already up to date.")