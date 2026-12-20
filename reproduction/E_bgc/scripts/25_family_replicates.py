"""Repeat the family assignment step of BiG-SCAPE 2.0.0 with different random seeds
and write the family of every region for every seed (one column per seed)."""
import sqlite3, sys, collections
import numpy as np
from big_scape.network.utility import edge_list_to_sim_matrix
from big_scape.network.families import aff_sim_matrix

db, cutoff, nseed, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
name = {rid: path.split("/")[-1][:-4] for rid, path in c.execute(
    "select r.id,g.path from bgc_record r join gbk g on g.id=r.gbk_id where r.record_type='region'")}
ccs = collections.defaultdict(list)
for cc, rid in c.execute("select id,record_id from connected_component where bin_label='mix' and cutoff=?", (cutoff,)):
    ccs[cc].append(rid)
edges = {}
for cc, members in ccs.items():
    q = ",".join(map(str, members))
    edges[cc] = list(c.execute(
        f"select record_a_id,record_b_id,distance,jaccard,adjacency,dss,edge_param_id from distance "
        f"where record_a_id in ({q}) and record_b_id in ({q}) and distance<?", (cutoff,)))
mats = {cc: edge_list_to_sim_matrix(e) for cc, e in edges.items() if e}
cols = []
for seed in range(nseed):
    np.random.seed(seed)
    fam = {r: r for r in name}            # a region without a family is its own family
    for cc in sorted(mats):
        sim, ids = mats[cc]
        labels, centers = aff_sim_matrix(sim.copy())
        for i, l in enumerate(labels):
            if l != -1:
                fam[ids[i]] = ids[centers[l]]
    cols.append(fam)
with open(out, "w") as f:
    f.write("GBK\t" + "\t".join(f"seed{s}" for s in range(nseed)) + "\n")
    for r in sorted(name, key=name.get):
        f.write(name[r] + "\t" + "\t".join(f"FAM_{col[r]:05d}" for col in cols) + "\n")
tot = collections.Counter(len(set(col.values())) for col in cols)
print("families over", nseed, "seeds:", dict(sorted(tot.items())))
