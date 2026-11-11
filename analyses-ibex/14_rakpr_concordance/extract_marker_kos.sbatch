#!/bin/bash
#SBATCH --job-name=aqko
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=%x-%j.out
: "${EQ_RAKPR_DIR:?set EQ_RAKPR_DIR; see analyses-ibex/env.example.sh}"
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
W=${EQ_WORK_DIR}/reproducibility/package-20261110
cd $W
python3 - <<'PY'
import csv,os,re
KOS=['K06720','K01547','K11180','K11181','K03119','K03502','K03199','K03205','K00368','K15864','K01601','K01602','K00855','K06281','K06282','K02588','K02586','K02591','K17222','K17223','K17224','K17226','K17227','K06718','K06719','K01546','K01548']
E=os.environ["EQ_RAKPR_DIR"]+"/results/annotation/eggnog"
ids=sorted({r['rakpr_genome_id'] for r in csv.DictReader(open('xw.tsv'),delimiter='\t') if r['rakpr_genome_id']})
o=open('rakpr_eggnog_ko.tsv','w');print('rakpr_genome_id','eggnog_found',*KOS,sep='\t',file=o)
for g in ids:
    f=f'{E}/{g}/{g}.emapper.annotations'
    if not os.path.exists(f): print(g,0,*['NA']*len(KOS),sep='\t',file=o);continue
    c=dict.fromkeys(KOS,0);col=None
    for l in open(f):
        if l.startswith('#query'): col=l.rstrip('\n').split('\t').index('KEGG_ko');continue
        if l[0]=='#' or col is None: continue
        for k in re.findall(r'K\d{5}',l.split('\t')[col]):
            if k in c:c[k]+=1
    print(g,1,*[c[k] for k in KOS],sep='\t',file=o)
PY
