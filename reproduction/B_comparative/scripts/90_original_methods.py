#!/usr/bin/env python3
"""Record the tool / model actually used by the original analyses, read from the original scripts and logs
shipped in analyses-ibex/ (and the original FastTree log copied to results/phylogeny/original_fasttree.log),
for comparison with the Methods text.
Usage: 90_original_methods.py RESULTS_DIR [PKG_ROOT]"""
import json, re, sys
from pathlib import Path
R = Path(sys.argv[1]); PKG = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[3]
A = PKG / "analyses-ibex"
log = (R / "phylogeny/original_fasttree.log").read_text()
model = re.search(r"ML Model: ([^,\n]+), CAT approximation with (\d+) rate categories", log)
gamma = "Gamma(20)" in log
orig_model = {"Le-Gascuel 2008": "LG", "Whelan-And-Goldman": "WAG", "Jones-Taylor-Thorton": "JTT"}.get(model.group(1), model.group(1))
orig_model = f"{orig_model}+CAT{model.group(2)}" + (" with Gamma20 rescaling" if gamma else "")
(R / "phylogeny").mkdir(parents=True, exist_ok=True)
roary = (A / "05_strain_pangenome/03_roary.sbatch").read_text()
m = re.search(r"module load (roary/\S+).*\n(?:.*\n)*?roary (.*)", roary)
(R / "pangenome").mkdir(parents=True, exist_ok=True)
(R / "pangenome/pangenome_tool.json").write_text(json.dumps({"original_tool": "Roary 3.13.0 -i 95 -cd 95" if "roary -e --mafft -p 16 -i 95 -cd 95" in roary else "unknown",
    "panaroo_in_original_scripts": "panaroo" in "".join(p.read_text() for p in (A / "05_strain_pangenome").glob("*.s*"))}, indent=1) + "\n")
sk = (A / "07_endemicity/scripts/search_gtdb.sh").read_text()
(R / "endemicity").mkdir(parents=True, exist_ok=True)
(R / "endemicity/endemicity_tool.json").write_text(json.dumps({"original_tool": "skani 0.3.1 --qi" if "search --qi" in sk else "skani",
    "fastani_in_original_scripts": any("fastANI" in p.read_text() or "fastani" in p.read_text() for p in (A / "07_endemicity/scripts").glob("*"))}, indent=1) + "\n")
ps = R / "phylogeny/phylogeny_summary.json"
d = json.loads(ps.read_text()) if ps.exists() else {}
d["original_model"] = orig_model
ps.write_text(json.dumps(d, indent=1) + "\n")
print(orig_model, (R / "pangenome/pangenome_tool.json").read_text(), (R / "endemicity/endemicity_tool.json").read_text())
