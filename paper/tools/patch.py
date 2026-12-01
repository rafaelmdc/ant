"""Apply exact, asserted replacements to a file: patch.py FILE < pairs (old<TAB>new per record, records split by a line '@@')."""

import sys

path = sys.argv[1]
t = open(path, encoding="utf-8").read()
recs = [r for r in sys.stdin.read().split("\n@@\n") if r.strip()]
for r in recs:
    old, new = r.split("\n=>\n")
    old = old.strip("\n")
    new = new.strip("\n")
    n = t.count(old)
    if n != 1:
        sys.exit(f"FAILED ({n} matches): {old[:80]!r}")
    t = t.replace(old, new)
open(path, "w", encoding="utf-8").write(t)
print(f"{len(recs)} replacements in {path}")
