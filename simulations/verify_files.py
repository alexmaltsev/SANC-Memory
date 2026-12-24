"""Verify the file checksums before generating new results."""
import hashlib
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
lines = (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
for line in lines:
    expected, name = line.split("  ", 1)
    path = root / name
    if not path.is_file():
        sys.exit(f"Missing file: {name}")
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            sys.exit(f"Changed file: {name}")
print(f"Verified {len(lines)} files.")
