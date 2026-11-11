#!/usr/bin/env python3
"""Intersect target HGT-relevant genes (Sox/Nif/RuBisCO) with geNomad plasmid vs
chromosome contig calls for the 211 aquatic cultured genomes.

For each genome we read geNomad's per-gene annotation table (annotate/*_genes.tsv),
find genes matching the target gene families by KO/TIGR accession or description,
recover the contig each gene sits on, and classify that contig as plasmid / virus /
chromosome using geNomad's summary tables. Contig length and circularity (terminal
repeats) come from the summary table for plasmids/viruses and from the input
assembly for chromosomal contigs.
"""
import os
import re
import sys
import glob

import os
for _v in ('EQ_WORK_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
BASE = os.path.expandvars("${EQ_WORK_DIR}/04_plasmid_hgt")
GENOMAD = os.path.join(BASE, "genomad_out")
MANIFEST = os.path.join(BASE, "manifest.tsv")
OUT = os.path.join(BASE, "target_gene_contig_class.tsv")

# Target gene families. KO numbers are the primary, specific discriminator.
# TIGRFAM accessions in geNomad gene tables are noisy (a gene row can carry markers
# from several models), so a TIGRFAM-only hit is only accepted when the gene
# DESCRIPTION also matches the family regex. A KO hit is accepted on its own.
# soxC optional; core Sox = A,B,X,Y,Z. Nif = H,D,K. RuBisCO large subunit = rbcL/cbbL.
TARGETS = {
    "soxA": {"ko": {"K17222"}, "tigr": {"TIGR04484"}, "re": r"\bsox[\s_-]?A\b|sulfur[- ]oxidizing protein SoxA|L-cysteine S-thiosulfotransferase SoxA"},
    "soxB": {"ko": {"K17224"}, "tigr": {"TIGR04486"}, "re": r"\bsox[\s_-]?B\b|S-sulfosulfanyl-L-cysteine sulfohydrolase|sulfur[- ]oxidizing protein SoxB"},
    "soxX": {"ko": {"K17223"}, "tigr": set(), "re": r"\bsox[\s_-]?X\b|L-cysteine S-thiosulfotransferase SoxX"},
    "soxY": {"ko": {"K17226"}, "tigr": {"TIGR04488"}, "re": r"\bsox[\s_-]?Y\b|sulfur[- ]oxidizing protein SoxY"},
    "soxZ": {"ko": {"K17227"}, "tigr": {"TIGR04490"}, "re": r"\bsox[\s_-]?Z\b|sulfur[- ]oxidizing protein SoxZ"},
    "soxC": {"ko": {"K17225"}, "tigr": set(), "re": r"\bsox[\s_-]?C\b|sulfane dehydrogenase subunit SoxC"},
    "nifH": {"ko": {"K02588"}, "tigr": {"TIGR01287"}, "re": r"\bnif[\s_-]?H\b|nitrogenase iron protein|nitrogenase[- ]reductase"},
    "nifD": {"ko": {"K02586"}, "tigr": {"TIGR01282"}, "re": r"\bnif[\s_-]?D\b|nitrogenase molybdenum-iron protein alpha|nitrogenase alpha"},
    "nifK": {"ko": {"K02591"}, "tigr": {"TIGR01286"}, "re": r"\bnif[\s_-]?K\b|nitrogenase molybdenum-iron protein beta|nitrogenase beta"},
    # RuBisCO large subunit (form I rbcL/cbbL, form II cbbM, and form-III/IV RLPs).
    # geNomad's marker DB labels the large subunit with KO K08965 and Pfam PF02788
    # / TIGR03326 (RuBisCO_large_N domain), NOT KEGG's K01601. Accept both naming
    # schemes plus the canonical KOs, with description confirmation for Pfam/TIGRFAM.
    "rbcL": {"ko": {"K01601", "K01602", "K08965"},
             "tigr": {"TIGR01108", "TIGR02788", "TIGR02789", "TIGR03326"},
             "pf": {"PF00016", "PF02788"},
             "re": r"\b(rbcL|cbbL|cbbM)\b|ribulose[- ]bisphosphate carboxylase large|ribulose bisphosphate carboxylase large chain|RuBisCO[- ]like|ribulose[- ]1,5[- ]bisphosphate carboxylase"},
    # RuBisCO small subunit (rbcS) reported separately for context, not as the
    # autotrophy marker; large subunit is the functional/catalytic call.
    "rbcS": {"ko": {"K01602"}, "tigr": set(), "pf": {"PF00101", "PF12338"},
             "re": r"\b(rbcS|cbbS)\b|ribulose[- ]bisphosphate carboxylase small|ribulose bisphosphate carboxylase small subunit"},
}
# Backfill an empty 'pf' set for families that do not declare one.
for _t in TARGETS.values():
    _t.setdefault("pf", set())
TARGET_RES = {k: re.compile(v["re"], re.IGNORECASE) for k, v in TARGETS.items()}


def load_manifest():
    rows = []
    with open(MANIFEST) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 5:
                rows.append({"key": p[0], "genome": p[1], "source": p[2],
                             "site": p[3], "fasta": p[4]})
    return rows


def contig_lengths_from_fasta(path):
    lengths, name, n = {}, None, 0
    if not os.path.exists(path):
        return lengths
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lengths[name] = n
    return lengths


def parse_summary(path):
    """Return dict seq_name -> (length, topology) from a geNomad summary tsv."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_name = header.index("seq_name")
            i_len = header.index("length")
            i_top = header.index("topology")
        except ValueError:
            return out
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) > max(i_name, i_len, i_top):
                out[p[i_name]] = (p[i_len], p[i_top])
    return out


def gene_to_contig(gene_id):
    # geNomad/prodigal gene ids are <contig>_<n>; strip trailing _<n>.
    return gene_id.rsplit("_", 1)[0]


def classify_genome(row):
    key = row["key"]
    gdir = os.path.join(GENOMAD, key)
    genes_tsv = glob.glob(os.path.join(gdir, "*_annotate", "*_genes.tsv"))
    sumdir = glob.glob(os.path.join(gdir, "*_summary"))
    results = []
    status = "ok"
    if not genes_tsv or not sumdir:
        return [], "missing_genomad_output"
    genes_tsv = genes_tsv[0]
    sumdir = sumdir[0]
    plasmids = parse_summary(glob.glob(os.path.join(sumdir, "*_plasmid_summary.tsv"))[0]) \
        if glob.glob(os.path.join(sumdir, "*_plasmid_summary.tsv")) else {}
    viruses = parse_summary(glob.glob(os.path.join(sumdir, "*_virus_summary.tsv"))[0]) \
        if glob.glob(os.path.join(sumdir, "*_virus_summary.tsv")) else {}
    fasta_lens = contig_lengths_from_fasta(row["fasta"])

    with open(genes_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(header):
                continue
            gene = p[idx["gene"]]
            acc = p[idx["annotation_accessions"]] if "annotation_accessions" in idx else "NA"
            desc = p[idx["annotation_description"]] if "annotation_description" in idx else "NA"
            acc_set = set(re.split(r"[;, ]+", acc)) if acc and acc != "NA" else set()
            desc_match = {t: bool(desc and desc != "NA" and TARGET_RES[t].search(desc)) for t in TARGETS}
            for tgt, spec in TARGETS.items():
                ko_hit = bool(spec["ko"] & acc_set)
                tigr_hit = bool(spec["tigr"] & acc_set)
                pf_hit = bool(spec["pf"] & acc_set)
                hit, ev = False, None
                if ko_hit:
                    hit, ev = True, "KO"
                elif (tigr_hit or pf_hit) and desc_match[tgt]:
                    parts = []
                    if pf_hit:
                        parts.append("Pfam")
                    if tigr_hit:
                        parts.append("TIGRFAM")
                    hit, ev = True, "+".join(parts) + "+description"
                elif desc_match[tgt] and not acc_set:
                    # Unannotated-accession gene whose description names the gene.
                    hit, ev = True, "description"
                if not hit:
                    continue
                contig = gene_to_contig(gene)
                if contig in plasmids:
                    cls, (length, topo) = "plasmid", plasmids[contig]
                elif contig in viruses:
                    cls, (length, topo) = "virus", viruses[contig]
                else:
                    cls = "chromosome"
                    length = str(fasta_lens.get(contig, "NA"))
                    topo = "NA"
                # geNomad topology is one of: "DTR" (direct terminal repeat ->
                # circular), "ITR" (inverted terminal repeat), "No terminal repeats",
                # "Provirus". Only DTR/ITR/explicit "circular" indicate circularity;
                # "No terminal repeats" must NOT match (it contains "terminal repeat").
                if not topo or topo == "NA":
                    circular = "NA"
                elif re.search(r"\bDTR\b|\bITR\b|circular", topo, re.IGNORECASE):
                    circular = "yes"
                else:
                    circular = "no"
                results.append({
                    "genome": row["genome"], "key": key, "source": row["source"],
                    "site": row["site"], "target_gene": tgt, "gene_id": gene,
                    "contig_id": contig, "contig_class": cls, "contig_len": length,
                    "circular": circular, "topology": topo,
                    "annotation_accessions": acc, "annotation_description": desc,
                    "match_evidence": ev,
                })
    return results, status


def main():
    rows = load_manifest()
    all_res = []
    missing = []
    for row in rows:
        res, status = classify_genome(row)
        if status != "ok":
            missing.append((row["key"], row["genome"], status))
        all_res.extend(res)
    cols = ["genome", "key", "source", "site", "target_gene", "gene_id", "contig_id",
            "contig_class", "contig_len", "circular", "topology",
            "annotation_accessions", "annotation_description", "match_evidence"]
    with open(OUT, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in all_res:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("Wrote", OUT, "with", len(all_res), "target-gene records")
    print("Genomes missing geNomad output:", len(missing))
    for m in missing[:20]:
        print("  MISSING", m)
    # Quick summary
    from collections import Counter
    fam = Counter((r["target_gene"], r["contig_class"]) for r in all_res)
    print("--- family x class counts ---")
    for (f, c), n in sorted(fam.items()):
        print(f"{f}\t{c}\t{n}")


if __name__ == "__main__":
    main()
