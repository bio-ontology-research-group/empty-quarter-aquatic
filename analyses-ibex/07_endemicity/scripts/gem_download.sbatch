#!/bin/bash
#SBATCH --job-name=eq07_gemdl
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/gem_dl_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/gem_dl_%j.err
set -e
WD=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity
GEM=$WD/gem
mkdir -p $GEM
cd $GEM
echo "=== download GEM fna.tar (~39.5 GB) ==="; date
wget -q -c https://portal.nersc.gov/GEM/genomes/fna.tar -O fna.tar
wget -q -c https://portal.nersc.gov/GEM/genomes/genome_metadata.tsv -O genome_metadata.tsv
echo "downloaded size: $(du -sh fna.tar)"
echo "=== extract ==="; date
mkdir -p fna
tar -xf fna.tar -C fna
echo "extracted genomes: $(find fna -name '*.fna.gz' | wc -l) gz + $(find fna -name '*.fna' | wc -l) plain"
echo "=== build ref path list ==="; date
find $GEM/fna -type f \( -name '*.fna.gz' -o -name '*.fna' \) > $WD/scripts/gem_ref_paths.txt
echo "GEM ref genomes: $(wc -l < $WD/scripts/gem_ref_paths.txt)"
echo "=== DONE download ==="; date
