#!/bin/bash
# (1) re-run the package structural-output QC (scripts/structural_output_qc.py) on the archived outputs,
# (2) recount representative lengths with and without a terminal stop symbol '*',
# (3) draw the documented random sample for the ProstT5 + Foldseek re-run (21_struct_sample.py).
#SBATCH --job-name=C_struct_prep
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/struct_prep_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_STRUCT_ORIG:?set EQ_STRUCT_ORIG, see reproduction/env.example.sh}"; : "${EQ_TOOLS:?set EQ_TOOLS, see reproduction/env.example.sh}"
PY=${COBRA_PY:-$EQ_TOOLS/cobra-venv/bin/python}
O=$C_WORK/struct
mkdir -p "$O/qc"
$PY "$C_WORK/inputs/pkg_scripts/structural_output_qc.py" --input "$EQ_STRUCT_ORIG" --output "$O/qc"
$PY - "$EQ_STRUCT_ORIG" > "$O/qc/length_stop_check.tsv" <<'EOF'
import sys, statistics, os
d = sys.argv[1]
print("subset\trecords\tend_with_stop\tmedian_incl_stop\tmedian_excl_stop\tbelow100_incl\tbelow100_excl")
for s in ("iso_any_unmapped", "iso_stru_only_mapped", "mag_any_unmapped", "mag_stru_only_mapped"):
    L = []; cur = None
    for ln in open(os.path.join(d, f"tn_{s}_top1.fasta")):
        ln = ln.strip()
        if ln.startswith(">"):
            if cur is not None: L.append(cur)
            cur = ""
        else: cur += ln
    L.append(cur)
    a = [len(x) for x in L]; b = [len(x.rstrip("*")) for x in L]
    print(s, len(L), sum(x.endswith("*") for x in L), statistics.median(a), statistics.median(b),
          sum(x < 100 for x in a), sum(x < 100 for x in b), sep="\t")
EOF
$PY "$C_WORK/scripts/21_struct_sample.py" "$EQ_STRUCT_ORIG" "$C_WORK/inputs/proteins" "$C_WORK/inputs/keys.txt" "$O/sample" 20261111
ls -la "$O/qc" "$O/sample"
