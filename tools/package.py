"""Build the paper and source distribution from a checked-out release, offline."""
from hashlib import sha256
from pathlib import Path, PurePosixPath
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo
import re

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "supplement"
OUT = ROOT / "dist"
PAPER = "Nine_Points_Thresholds.pdf"
ARCHIVE = "Nine_Points_Source.zip"
MANIFEST = "SHA256SUMS"


def sources():
    """Include only files named and verified in the supplement manifest."""
    manifest = (SRC / MANIFEST).read_bytes()
    files = {MANIFEST: manifest}
    for line in manifest.decode("utf-8").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  ([a-zA-Z0-9_.\-/]+)", line)
        if not match:
            raise SystemExit("Malformed checksum entry")
        wanted, name = match.groups()
        path = PurePosixPath(name)
        if (path.is_absolute() or ".." in path.parts or str(path) != name
                or name in files or not (SRC / path).resolve().is_relative_to(SRC)):
            raise SystemExit(f"Invalid archive path {name}")
        data = (SRC / path).read_bytes()
        if sha256(data).hexdigest() != wanted:
            raise SystemExit(f"Checksum mismatch for {name}")
        files[name] = data
    required = {"Nine_Points_Thresholds.tex", "README.md", "verify.py", "audit.cpp",
                "check.py", "check_comparison.py", "stability/replay.py"}
    if not required.issubset(files):
        raise SystemExit("Incomplete manifest")
    return files


def main():
    files = sources()
    paper = (ROOT / PAPER).read_bytes()
    if not paper.startswith(b"%PDF-"):
        raise SystemExit("Missing PDF header")
    OUT.mkdir(exist_ok=True)
    with ZipFile(OUT / ARCHIVE, "w") as archive:
        for name, data in sorted(files.items()):
            info = ZipInfo(name, (2026, 12, 27, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(OUT / ARCHIVE) as archive:
        if archive.namelist() != sorted(files) or any(
                archive.read(name) != data for name, data in files.items()):
            raise SystemExit("Archive verification failed")
    (OUT / PAPER).write_bytes(paper)
    checks = "".join(f"{sha256((OUT / name).read_bytes()).hexdigest()}  {name}\n"
                     for name in (PAPER, ARCHIVE))
    (OUT / MANIFEST).write_bytes(checks.encode("ascii"))
    print(f"Verified {len(files)} files in {ARCHIVE}")
    print(checks, end="")


if __name__ == "__main__":
    main()
