"""Verify the listed release files against SHA256SUMS, without modifying them."""
from hashlib import sha256
from pathlib import Path, PurePosixPath

root = Path(__file__).resolve().parent
seen = set()
for line in (root/'SHA256SUMS').read_text('ascii').splitlines():
    digest, name = line.split('  ', 1)
    path = root / PurePosixPath(name)
    if name in seen or not path.resolve().is_relative_to(root) or path.is_symlink():
        raise SystemExit('Invalid entry: '+name)
    seen.add(name)
    if not path.is_file() or sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit('Missing file or digest mismatch: '+name)
if not seen:
    raise SystemExit('Empty manifest')
print(f'All {len(seen)} listed files match SHA256SUMS.')
