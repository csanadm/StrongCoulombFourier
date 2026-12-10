#!/usr/bin/env python3
"""Compare two regression CSV dumps column by column; exit 1 on any mismatch above tolerance."""
import csv, sys
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-10
a = list(csv.reader(open(sys.argv[1]))); b = list(csv.reader(open(sys.argv[2])))
if len(a) != len(b):
    print(f"FAIL: {len(a)} vs {len(b)} rows"); sys.exit(1)
worst = 0.0; nbad = 0
for ra, rb in zip(a[1:], b[1:]):
    if ra[:4] != rb[:4]:
        print("FAIL: row keys differ", ra[:4], rb[:4]); sys.exit(1)
    for x, y in zip(ra[4:], rb[4:]):
        x, y = float(x), float(y)
        d = abs(x - y) / max(1.0, abs(x))
        worst = max(worst, d)
        if d > tol: nbad += 1
print(f"{'PASS' if nbad == 0 else 'FAIL'}: {len(a)-1} rows, max rel. diff {worst:.2e} (tol {tol:.0e}), {nbad} above tol")
sys.exit(0 if nbad == 0 else 1)
