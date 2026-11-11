#!/bin/bash
# Translate the sampled representatives into 3Di with ProstT5 (Foldseek 10.941cd33 module, CPU, 16 threads; a GPU
# variant was queued but cancelled unrun because the GPU partition was saturated). Writes struct/qdb_cpu/.
# structure-prediction step of Text S2 (ProstT5 3Di states queried with Foldseek).
#SBATCH --job-name=C_prostt5_cpu
#SBATCH --partition=debug
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/prostt5_cpu_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${PROSTT5_WEIGHTS:?set PROSTT5_WEIGHTS, see reproduction/env.example.sh}"
module purge
module load rl9-gpustack
module load ${FOLDSEEK_MODULE:-foldseek/10-941cd33}
module load cuda/12.1
export LD_LIBRARY_PATH=/usr/local/nvidia/lib64:${LD_LIBRARY_PATH:-}
export TMPDIR=$C_WORK/tmp
foldseek version
nvidia-smi -L || true
O=$C_WORK/struct
mkdir -p "$O/qdb_cpu"
W=$PROSTT5_WEIGHTS; [ -d "$W" ] && W=$W/prostt5-f16.gguf
sha256sum "$W"
foldseek createdb "$O/sample/sample.fasta" "$O/qdb_cpu/sample" --prostt5-model "$W" --threads 16
ls -la "$O/qdb_cpu"
