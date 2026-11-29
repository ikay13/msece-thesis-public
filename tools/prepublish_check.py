"""Pre-publication checks for msece-thesis-public. Read-only: reports, changes nothing.

Usage (from the repository root):
    python -I tools/prepublish_check.py .            # exit code 1 if any FAIL

Checks
  1. file sizes against GitHub's limits (warn > 50 MiB, fail >= 100 MiB) and the total size
     against GitHub's guidance (ideally < 1 GB);
  2. Git LFS pointer files and a .gitattributes 'filter=lfs' line (fail: Zenodo would archive
     pointers, not data, unless 'Include Git LFS objects in archives' is enabled);
  3. image metadata: EXIF (any tag, GPS in particular) in JPEG/TIFF and text chunks in PNG
     (needs Pillow; skipped with a WARN otherwise);
  4. PDF metadata keys that can carry local paths or user names (/Author, /PTEX.FileName, ...);
  5. MATLAB .mat headers (platform and creation date are informational) -- variables that hold
     file names must be checked in MATLAB itself: see the note printed at the end;
  6. required files: LICENSE, LICENSE-DATA, LICENSES/{MIT,CC-BY-4.0,Apache-2.0}.txt, REUSE.toml,
     CITATION.cff, .zenodo.json, THIRD-PARTY-NOTICES.md; .zenodo.json must parse as JSON.
Run gitleaks separately (secrets and privacy configs), see .gitleaks.toml.
"""
import json
import os
import re
import sys

MiB = 1024 * 1024
WARN_MB, FAIL_MB, REPO_GUIDE = 50 * MiB, 100 * MiB, 1000 * 1000 * 1000
REQUIRED = ["LICENSE", "LICENSE-DATA", "LICENSES/MIT.txt", "LICENSES/CC-BY-4.0.txt",
            "LICENSES/Apache-2.0.txt", "REUSE.toml", "CITATION.cff", ".zenodo.json",
            "THIRD-PARTY-NOTICES.md"]
PDF_KEYS = [b"/Author", b"/Creator", b"/PTEX.FileName", b"/PTEX.Fullbanner", b"/Title", b"/Subject"]
LOCAL = re.compile(rb"(?i)([A-Z]:[\\/]+Users[\\/]+[^\\/\s)]+|OneDrive|/home/[a-z0-9_-]+)")

fails, warns = [], []


def rel(root, p):
    return os.path.relpath(p, root).replace(os.sep, "/")


def main(root):
    total = 0
    files = []
    for dp, dn, fn in os.walk(root):
        dn[:] = [d for d in dn if d not in (".git", "__pycache__")]
        for f in fn:
            files.append(os.path.join(dp, f))
    for p in files:
        s = os.path.getsize(p)
        total += s
        r = rel(root, p)
        if s >= FAIL_MB:
            fails.append(f"size {s / MiB:.1f} MiB >= 100 MiB (GitHub blocks it): {r}")
        elif s > WARN_MB:
            warns.append(f"size {s / MiB:.1f} MiB > 50 MiB (git warns): {r}")
        if s < 1024:
            with open(p, "rb") as fh:
                if fh.read(48).startswith(b"version https://git-lfs.github.com/spec/v1"):
                    fails.append(f"Git LFS pointer file: {r}")
    print(f"files: {len(files)}, total {total / MiB:.1f} MiB")
    if total > REPO_GUIDE:
        warns.append(f"working tree {total / 1e9:.2f} GB > 1 GB (GitHub: ideally < 1 GB)")
    ga = os.path.join(root, ".gitattributes")
    if os.path.exists(ga) and "filter=lfs" in open(ga, encoding="utf-8", errors="replace").read():
        fails.append(".gitattributes routes files through Git LFS")

    try:
        from PIL import Image, ExifTags
    except ImportError:
        Image = None
        warns.append("Pillow not installed: image metadata not checked")
    if Image is not None:
        n_img = 0
        for p in files:
            if not p.lower().endswith((".jpg", ".jpeg", ".png", ".tif", ".tiff")):
                continue
            n_img += 1
            try:
                with Image.open(p) as im:
                    ex = im.getexif()
                    if ex:
                        tags = sorted(ExifTags.TAGS.get(k, str(k)) for k in ex.keys())
                        gps = 34853 in ex and bool(ex.get_ifd(34853))
                        (fails if gps else warns).append(
                            f"EXIF{' WITH GPS' if gps else ''} {tags[:8]}: {rel(root, p)}")
                    text = getattr(im, "text", None) or {}
                    if text:
                        warns.append(f"PNG text chunks {sorted(text)}: {rel(root, p)}")
            except Exception as e:  # noqa: BLE001
                warns.append(f"cannot open image {rel(root, p)}: {e!r}")
        print(f"images checked: {n_img}")

    for p in files:
        if p.lower().endswith(".pdf"):
            b = open(p, "rb").read()
            keys = [k.decode() for k in PDF_KEYS if k in b]
            loc = sorted({m.group(0).decode("latin-1") for m in LOCAL.finditer(b)})[:3]
            if loc:
                fails.append(f"PDF contains local path/user strings {loc}: {rel(root, p)}")
            elif keys:
                warns.append(f"PDF info keys present {keys} (check values): {rel(root, p)}")
        elif p.lower().endswith(".mat"):
            head = open(p, "rb").read(116).decode("latin-1", errors="replace").strip()
            print(f"MAT header: {rel(root, p)}: {head}")
            loc = sorted({m.group(0).decode("latin-1") for m in LOCAL.finditer(open(p, "rb").read())})[:3]
            if loc:
                fails.append(f"MAT file contains uncompressed local path strings {loc}: {rel(root, p)}")

    for r in REQUIRED:
        if not os.path.exists(os.path.join(root, r)):
            fails.append(f"missing {r}")
    zj = os.path.join(root, ".zenodo.json")
    if os.path.exists(zj):
        try:
            json.load(open(zj, encoding="utf-8"))
        except ValueError as e:
            fails.append(f".zenodo.json does not parse: {e}")

    for w in warns:
        print("WARN", w)
    for f in fails:
        print("FAIL", f)
    print("NOTE .mat variables are usually compressed, so a byte search cannot see file names in "
          "them: in MATLAB run `whos -file X.mat`, load it, and check every char/string/cell "
          "variable (e.g. imageFileNames) for absolute paths before publishing.")
    print(f"{len(fails)} FAIL, {len(warns)} WARN")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "."))
