'''
This is a small helper we run once per family. Pfam's full alignment downloads as a Stockholm file,
with gaps and alignment formatting, but benchmark.py needs plain FASTA sequences for the member proteins.
This script strips the gaps, keeps a random subset, and writes members.fasta.
'''
import sys, gzip, random

src, dst = sys.argv[1], sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv) > 3 else None
opener = gzip.open if src.endswith(".gz") else open

seqs = {}
with opener(src, "rt") as f:
    for line in f:
        if not line.strip() or line[0] in "#/":
            continue
        name, s = line.split()
        seqs[name] = seqs.get(name, "") + s

names = list(seqs)
random.Random(0).shuffle(names)
if n:
    names = names[:n]

with open(dst, "w") as out:
    for name in names:
        s = seqs[name].replace("-", "").replace(".", "").upper()
        out.write(f">{name}\n{s}\n")