#!/usr/bin/env python3
"""Per-region and per-genome summary of the antiSMASH regions (results/regions.tar.gz).
Writes results/regions.tsv (genome, region file, contig, products, length, contig edge) and results/regions_per_genome.tsv."""
import tarfile, re, sys, collections
from pathlib import Path
RES = Path(__file__).resolve().parents[1] / "results"
rows = []
with tarfile.open(RES / "regions.tar.gz") as tf:
    for m in tf:
        if not m.name.endswith(".gbk"): continue
        genome = m.name.split("/")[1]; txt = tf.extractfile(m).read().decode()
        reg = txt[txt.index("     region "):]; reg = reg[:reg.index("\n     ", 10) if False else len(reg)]
        block = re.search(r"     region +(\S+)\n((?: {21}.*\n)+)", txt)
        prods = sorted(set(re.findall(r'/product="([^"]+)"', block.group(2))))
        edge = re.search(r'/contig_edge="(\w+)"', block.group(2)).group(1)
        a, b = re.findall(r"\d+", block.group(1))[:2]
        contig = re.search(r"Orig\. start|LOCUS +(\S+)", txt).group(1)
        rows.append((genome, Path(m.name).name, contig, "+".join(prods), str(int(b) - int(a) + 1 if int(a) > 0 else int(b)), edge))
rows.sort()
with open(RES / "regions.tsv", "w") as f:
    f.write("catalog_key\tregion_file\tlocus\tproducts\tlength\tcontig_edge\n"); f.writelines("\t".join(r) + "\n" for r in rows)
c = collections.Counter(r[0] for r in rows)
keys = [l.split("\t")[0] for l in open(RES.parents[2] / "data/genome_files.tsv")][1:]
with open(RES / "regions_per_genome.tsv", "w") as f:
    f.write("catalog_key\tregions\n"); f.writelines(f"{k}\t{c.get(k, 0)}\n" for k in keys)
print(len(rows), "regions in", len(c), "genomes;", sum(1 for k in keys if c.get(k, 0) == 0), "genomes without a region")
