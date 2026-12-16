#!/usr/bin/env python3
"""
Normalizes the contig names of the reference FASTA so that the
rest of the pipeline never has to deal with special characters.

Why: contig names end up inside bash commands (quotes), samtools regions ("name:start-end")
and file names. Each laboratory names its references differently (gb|K02718|HPV16 ,
HPV16/K02718.1 , 'HPV 16 (lineage A)' ...). Here every name is reduced to [A-Za-z0-9_-],
made unique (also ignoring upper/lower case, for case-insensitive file systems such as
macOS) and the original name is kept in a map file for traceability.

Only the first word of each FASTA header is used (this is what samtools/minimap2 use too).
Standard library only.
"""
import argparse
import os
import re
import sys


def fail(msg):
    sys.exit(f"[ERROR] sanitize_reference: {msg}")


def safe_name(name, taken):
    s = re.sub(r"[^A-Za-z0-9_-]", "_", name)
    if not s or s[0] == "-":
        s = "_" + s
    base, k = s, 1
    while s.lower() in taken:
        k += 1
        s = f"{base}_{k}"
    taken.add(s.lower())
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-map", required=True)
    a = ap.parse_args()
    if os.path.realpath(a.fasta) == os.path.realpath(a.out_fasta):
        fail(f"the output '{a.out_fasta}' would overwrite the input file")

    taken, name_map, order = set(), {}, []
    n_rec = 0
    with open(a.fasta, encoding="utf-8", errors="replace") as fin, open(a.out_fasta, "w") as fout:
        seq, cur = [], None

        def flush():
            if cur is None:
                return
            s = "".join(seq)
            if not s:
                fail(f"reference '{cur[0]}' has an empty sequence")
            fout.write(f">{cur[1]}\n")
            for i in range(0, len(s), 80):
                fout.write(s[i:i + 80] + "\n")

        for line in fin:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                seq = []
                parts = line[1:].split()
                orig = parts[0] if parts else ""
                if not orig:
                    fail("a FASTA header has no name")
                if orig in name_map:
                    fail(f"duplicate reference name '{orig}'")
                name_map[orig] = safe_name(orig, taken)
                order.append(orig)
                cur = (orig, name_map[orig])
                n_rec += 1
            else:
                if cur is None:
                    fail("the FASTA does not start with a '>' header")
                seq.append(line)
        flush()
    if n_rec == 0:
        fail("the reference FASTA has no sequences")

    with open(a.out_map, "w") as fm:
        fm.write("safe_name\toriginal_name\n")
        for o in order:
            fm.write(f"{name_map[o]}\t{o}\n")

    changed = sum(1 for o in order if name_map[o] != o)
    print(f"[INFO] {n_rec} references ({changed} renamed)", file=sys.stderr)


if __name__ == "__main__":
    main()
