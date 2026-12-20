#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "$#" -ne 1 ]; then echo "usage: ./verify.sh quick|full" >&2; exit 2; fi
case "$1" in quick|full) ;; *) echo "usage: ./verify.sh quick|full" >&2; exit 2;; esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
py=${PYTHON:-}
if [ -z "$py" ]; then
    for cmd in python3 python3.14 python3.13 python3.12 python3.11 python3.10; do
        if "$cmd" -B -E -s -c 'import sys;sys.exit(sys.version_info < (3,10))' >/dev/null 2>&1; then
            py=$cmd
            break
        fi
    done
    if [ -z "$py" ]; then echo "Set PYTHON to Python 3.10 or newer" >&2; exit 2; fi
fi
"$py" -B -E -s -c '
from pathlib import Path
from hashlib import sha256
import sys
if sys.version_info < (3, 10):
    sys.exit("Requires Python 3.10 or newer")
seen = set()
for line in Path("SHA256SUMS").read_text(encoding="ascii").splitlines():
    digest, name = line.split("  ")
    if name in seen or Path(name).name != name or sha256(Path(name).read_bytes()).hexdigest() != digest:
        sys.exit("FAIL digest: "+name)
    seen.add(name)
required = set("brackets.json center.json example.json uniform.json bounds.txt forms.py enclosure.py endpoint.py brackets.py uniform.py witness.py verify.py verify.sh test_controls.py crosscheck.py requirements.txt README.md".split())
if seen != required:
    sys.exit("FAIL manifest inventory")
print("PASS: verifier manifest", len(seen), "files")
'
"$py" -B -E -s -O verify.py
if [ "$1" = full ]; then
    "$py" -B -E -s verify.py
    "$py" -B -E -s -O crosscheck.py
    "$py" -B -E -s -O test_controls.py
fi
echo "PASS: $1"
