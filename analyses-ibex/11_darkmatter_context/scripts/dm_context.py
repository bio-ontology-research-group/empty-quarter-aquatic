#!/usr/bin/env python3
"""Dark-matter genomic-context linkage + scoring for the 211 aquatic genomes.

Reuses the all2npfam novel-protein-family clustering (prokka-keyed), maps
family members to genomes -> prokka gene order, derives per-genome gap pathway
themes from gapsmith Reactions.tbl, and tests dark-family proximity to genome
genes annotated to a gap-flagged theme. Checkpoints every stage.
"""
import os, sys, glob, re, json, collections

import os
for _v in ('EQ_METAGENOMICS_SCRATCH', 'EQ_WORK_DIR', 'IBEX_SCRATCH'):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
BASE = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025")
HYPO = os.path.join(BASE, "hypo_proteins")
PROKKA = os.path.join(BASE, "WGS_assembly_data_final/prokka")
GAPDIR = os.path.expandvars("${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/gapsmith_models")
CROSSWALK = os.path.expandvars("${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv")
OUT = os.path.expandvars("${EQ_WORK_DIR}/11_darkmatter_context")
MCL = os.path.join(HYPO, "mcl_clusters_all2npfam2.0.txt")

os.makedirs(OUT, exist_ok=True)

# ---- pathway theme keyword map (over gapsmith pathway IDs and prokka gene/product) ----
THEMES = {
    "osmolyte": [
        "ECTOINE", "BETAINE", "CHOLINE-BETAINE", "GLYCINEBETAINE", "TREHALOSE",
        "GLUCOSYLGLYCEROL", "PROLINE", "OSMOPROT", "TAURINE-TRANS", "DMSP", "SUCROSE-SYN",
        "GLUTAMATE-SYN", "GLUTAMATE-DEG",
    ],
    "sulfur": [
        "SULF", "SULPH", "THIOSULF", "SOX", "DESULFON", "DISSULF", "FESULFOX",
        "TAURINEDEG", "TOLSULFDEG", "DMSP", "CYSTEINE", "METHIONINE-DEG", "ASSIM-SULFRED",
    ],
    "carbon_fixation": [
        "CALVIN", "CBB", "RUBISCO", "CO2", "REDUCTIVE-TCA", "WOOD-LJUNGDAHL",
        "3-HYDROXYPROPIONATE", "CARBON-FIX", "RIBULOSE-BISPHOSPHATE",
    ],
    "nitrogen": [
        "NITROGEN-FIX", "NIF", "N2FIX", "AMMONIA-ASSIM", "NITRATE-RED", "NITRITE",
        "DENITR", "NITRIF", "GLUTAMINE-SYN", "NITROGEN-ASSIM",
    ],
}
# prokka gene-name / product anchors per theme (genome's own annotated genes)
GENE_ANCHORS = {
    "osmolyte": [
        "ectA", "ectB", "ectC", "ectD", "betA", "betB", "betI", "betT", "proV", "proW", "proX",
        "opuA", "opuB", "opuC", "opuD", "otsA", "otsB", "treS", "treY", "treZ", "ggpS", "ggpP",
        "ectoine", "glycine betaine", "trehalose", "osmoprotect", "choline dehydrogenase",
        "compatible solute",
    ],
    "sulfur": [
        "soxA", "soxB", "soxC", "soxX", "soxY", "soxZ", "dsrA", "dsrB", "aprA", "aprB", "sat",
        "cysD", "cysN", "cysC", "cysH", "cysI", "cysJ", "cysK", "cysM", "phsA", "ssuA", "ssuB",
        "ssuC", "ssuD", "ssuE", "tauA", "tauB", "tauC", "tauD", "sulfite", "thiosulfate",
        "sulfate adenylyl", "sulfur", "sulfonate", "alkanesulfonate", "sulfatase",
    ],
    "carbon_fixation": [
        "cbbL", "cbbS", "cbbM", "rbcL", "rbcS", "prkB", "prk", "ribulose-bisphosphate",
        "ribulose bisphosphate", "rubisco", "phosphoribulokinase", "carbon dioxide",
    ],
    "nitrogen": [
        "nifH", "nifD", "nifK", "nifE", "nifN", "nifB", "nifA", "nifS", "nifU", "nifV",
        "narG", "narH", "narI", "napA", "napB", "nirK", "nirS", "nirB", "nirD", "norB", "nosZ",
        "nasA", "nasB", "glnA", "gltB", "gltD", "nitrogenase", "nitrate reductase",
        "nitrite reductase", "glutamine synthetase", "ammonium",
    ],
}

def log(*a):
    print(*a, flush=True)

# ----------------------------------------------------------------------
# helpers for genome-key normalization
# ----------------------------------------------------------------------
prokka_keys = [d for d in os.listdir(PROKKA) if os.path.isdir(os.path.join(PROKKA, d))]
gap_keys = [d for d in os.listdir(GAPDIR) if os.path.isdir(os.path.join(GAPDIR, d))]

def norm(k):
    return k.lower().replace("-", "").replace("_", "")

prokka_norm = {norm(k): k for k in prokka_keys}
gap_norm = {norm(k): k for k in gap_keys}

def resolve_prokka(gkey):
    if gkey in prokka_keys:
        return gkey
    n = norm(gkey)
    if n in prokka_norm:
        return prokka_norm[n]
    # try stripping trailing -flye / variants
    for cand in prokka_keys:
        if norm(cand) == n:
            return cand
    return None

def resolve_gap(gkey):
    if gkey in gap_keys:
        return gkey
    n = norm(gkey)
    if n in gap_norm:
        return gap_norm[n]
    for cand in gap_keys:
        if norm(cand) == n:
            return cand
    return None

# ----------------------------------------------------------------------
# STAGE 1: load all2npfam families, keep recurring (>=3 distinct genomes)
# ----------------------------------------------------------------------
def stage1_families():
    fam_members = []  # list of (fam_id, [member proteins])
    with open(MCL) as f:
        for i, line in enumerate(f):
            parts = line.rstrip("\n").split("\t")
            # keep only EQ query members (those with '_MR' genome prefix)
            eqmem = [p for p in parts if re.match(r"^\d+_MR\d+", p) and "|" in p]
            fam_members.append((f"NPF{i:04d}", eqmem))
    # build family table
    rows = []
    member_index = {}  # protein -> fam_id
    for fam_id, mems in fam_members:
        genomes = collections.Counter()
        for m in mems:
            g = m.split("|", 1)[0]
            genomes[g] += 1
        ng = len(genomes)
        if ng >= 3:
            for m in mems:
                member_index[m] = fam_id
            rows.append({
                "family_id": fam_id,
                "n_members": len(mems),
                "n_genomes": ng,
                "genomes": dict(genomes),
            })
    # site breakdown
    cw = {}
    with open(CROSSWALK) as f:
        h = f.readline().rstrip("\n").split("\t")
        ci = h.index("site")
        for line in f:
            c = line.rstrip("\n").split("\t")
            cw[c[0]] = c[ci]
    for r in rows:
        s59 = sum(1 for g in r["genomes"] if cw.get(resolve_to_catalog(g, cw), "") == "S59" or "MR59" in g)
        s60 = sum(1 for g in r["genomes"] if "MR60" in g)
        r["s59_genomes"] = s59
        r["s60_genomes"] = s60
    with open(os.path.join(OUT, "stage1_families.tsv"), "w") as o:
        o.write("family_id\tn_members\tn_genomes\ts59_genomes\ts60_genomes\tgenomes\n")
        for r in sorted(rows, key=lambda x: -x["n_genomes"]):
            o.write("\t".join([
                r["family_id"], str(r["n_members"]), str(r["n_genomes"]),
                str(r["s59_genomes"]), str(r["s60_genomes"]),
                ";".join(f"{g}:{c}" for g, c in r["genomes"].items()),
            ]) + "\n")
    json.dump(member_index, open(os.path.join(OUT, "stage1_member_index.json"), "w"))
    log(f"STAGE1: {len(fam_members)} raw families; {len(rows)} recurring (>=3 genomes); "
        f"{len(member_index)} member proteins indexed")
    return rows, member_index

def resolve_to_catalog(genome_key, cw):
    if genome_key in cw:
        return genome_key
    return genome_key

# ----------------------------------------------------------------------
# STAGE 2: gap pathway themes per genome from gapsmith Reactions.tbl
# ----------------------------------------------------------------------
def theme_of_pathway(pw):
    pwu = pw.upper().strip("|")
    for theme, kws in THEMES.items():
        for kw in kws:
            if kw in pwu:
                return theme
    return None

def stage2_gaps(genome_keys):
    # genome -> set of gap-flagged themes
    genome_gap_themes = collections.defaultdict(set)
    genome_theme_detail = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
    for gkey in genome_keys:
        gk = resolve_gap(gkey)
        if not gk:
            continue
        rtbl = glob.glob(os.path.join(GAPDIR, gk, "*-all-Reactions.tbl"))
        if not rtbl:
            continue
        # for each theme pathway: count steps with vs without good_blast support
        pw_theme_status = collections.defaultdict(lambda: [0, 0])  # theme -> [good, gap]
        with open(rtbl[0]) as f:
            h = f.readline().rstrip("\n").split("\t")
            pi, si = h.index("pathway"), h.index("status")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(pi, si):
                    continue
                th = theme_of_pathway(c[pi])
                if not th:
                    continue
                status = c[si].strip()
                if status == "good_blast":
                    pw_theme_status[th][0] += 1
                elif status in ("no_blast", "bad_blast", "no_seq_data"):
                    pw_theme_status[th][1] += 1
        for th, (good, gap) in pw_theme_status.items():
            genome_theme_detail[gkey][th] = [good, gap]
            # gap-flagged: theme is present but POORLY supported in this genome.
            # Require the theme to be incompletely covered: no good_blast support,
            # or unsupported steps outnumber supported ones. A broad theme almost
            # always has SOME unsupported reaction, so a bare gap>0 test does not
            # discriminate; this tighter rule marks genuine metabolic gaps.
            if (good == 0 and gap > 0) or (gap > good and gap > 0):
                genome_gap_themes[gkey].add(th)
    with open(os.path.join(OUT, "stage2_genome_gap_themes.tsv"), "w") as o:
        o.write("genome\ttheme\tgood_steps\tgap_steps\tgap_flagged\n")
        for g in sorted(genome_theme_detail):
            for th, (good, gap) in genome_theme_detail[g].items():
                flagged = 1 if ((good == 0 and gap > 0) or (gap > good and gap > 0)) else 0
                o.write(f"{g}\t{th}\t{good}\t{gap}\t{flagged}\n")
    json.dump({g: sorted(v) for g, v in genome_gap_themes.items()},
              open(os.path.join(OUT, "stage2_gap_themes.json"), "w"))
    n_flagged = sum(1 for g in genome_gap_themes if genome_gap_themes[g])
    log(f"STAGE2: {len(genome_theme_detail)} genomes parsed; "
        f"{n_flagged} have >=1 gap-flagged theme")
    return genome_gap_themes

# ----------------------------------------------------------------------
# STAGE 3: gene order per genome + theme anchor genes from prokka GFF
# ----------------------------------------------------------------------
def parse_gff(gff):
    """return ordered list per contig: [(locus_tag, start, theme_or_None)] and
    a dict locus_tag -> (contig, order_index)."""
    contig_genes = collections.defaultdict(list)
    with open(gff) as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or "\tCDS\t" not in line:
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "CDS":
                continue
            contig = c[0]
            start = int(c[3])
            attr = c[8]
            mid = re.search(r"ID=([^;]+)", attr)
            if not mid:
                continue
            lt = mid.group(1)
            gene = ""
            mg = re.search(r"gene=([^;]+)", attr)
            if mg:
                gene = mg.group(1)
            prod = ""
            mp = re.search(r"product=([^;]+)", attr)
            if mp:
                prod = mp.group(1)
            theme = annotate_theme(gene, prod)
            contig_genes[contig].append((start, lt, theme))
    pos = {}
    ordered = collections.defaultdict(list)
    for contig, genes in contig_genes.items():
        genes.sort()
        for idx, (start, lt, theme) in enumerate(genes):
            pos[lt] = (contig, idx)
            ordered[contig].append((lt, theme))
    return ordered, pos

def annotate_theme(gene, prod):
    text = (gene + " " + prod).lower()
    for theme, anchors in GENE_ANCHORS.items():
        for a in anchors:
            al = a.lower()
            # gene-symbol style: match as whole token; product phrase: substring
            if " " in al:
                if al in text:
                    return theme
            else:
                if re.search(r"\b" + re.escape(al) + r"\b", text):
                    return theme
    return None

def stage3_context(rows, member_index, genome_gap_themes, window=10):
    # genomes we need
    needed = set()
    for r in rows:
        needed.update(r["genomes"].keys())
    # parse GFFs once
    genome_pos = {}
    genome_ordered = {}
    genome_anchor_count = {}
    for g in needed:
        pk = resolve_prokka(g)
        if not pk:
            continue
        gffs = glob.glob(os.path.join(PROKKA, pk, "*.gff"))
        if not gffs:
            continue
        ordered, pos = parse_gff(gffs[0])
        genome_ordered[g] = ordered
        genome_pos[g] = pos
        ac = collections.Counter()
        for contig, glist in ordered.items():
            for lt, th in glist:
                if th:
                    ac[th] += 1
        genome_anchor_count[g] = dict(ac)
    json.dump(genome_anchor_count, open(os.path.join(OUT, "stage3_anchor_counts.json"), "w"))

    # for each family member, determine nearest theme anchor within window on same contig,
    # restricted to themes that are gap-flagged in that member's genome
    member_links = []  # (fam_id, protein, genome, theme, dist)
    for protein, fam_id in member_index.items():
        genome = protein.split("|", 1)[0]
        lt = protein.split("|", 1)[1]
        if genome not in genome_pos:
            continue
        if lt not in genome_pos[genome]:
            continue
        contig, idx = genome_pos[genome][lt]
        glist = genome_ordered[genome][contig]
        gapthemes = genome_gap_themes.get(resolve_gap(genome) or genome, set())
        # scan window
        best = {}  # theme -> min dist
        lo = max(0, idx - window)
        hi = min(len(glist), idx + window + 1)
        for j in range(lo, hi):
            if j == idx:
                continue
            _, th = glist[j]
            if th and th in gapthemes:
                d = abs(j - idx)
                if th not in best or d < best[th]:
                    best[th] = d
        for th, d in best.items():
            member_links.append((fam_id, protein, genome, th, d))
    with open(os.path.join(OUT, "stage3_member_links.tsv"), "w") as o:
        o.write("family_id\tprotein\tgenome\tlinked_theme\tdistance_genes\n")
        for fam_id, protein, genome, th, d in member_links:
            o.write(f"{fam_id}\t{protein}\t{genome}\t{th}\t{d}\n")
    log(f"STAGE3: parsed {len(genome_pos)} genome GFFs; "
        f"{len(member_links)} (member,theme) proximity links within {window} genes")
    return member_links, genome_anchor_count

# ----------------------------------------------------------------------
# STAGE 4: score families
# ----------------------------------------------------------------------
def stage4_score(rows, member_index, member_links):
    fam = {r["family_id"]: r for r in rows}
    # per-family: members linked to each theme
    fam_theme = collections.defaultdict(lambda: collections.defaultdict(set))
    for fam_id, protein, genome, th, d in member_links:
        fam_theme[fam_id][th].add(protein)
    # total testable members per family (members with a resolvable genome position)
    fam_testable = collections.Counter()
    member_genome = {}
    for protein, fam_id in member_index.items():
        member_genome[protein] = protein.split("|", 1)[0]
    # site baseline: distinct genomes by site across the recurring-family universe
    universe = set()
    for r in rows:
        universe.update(r["genomes"].keys())
    base_s59 = sum(1 for g in universe if "MR59" in g)
    base_s60 = sum(1 for g in universe if "MR60" in g)
    base_frac59 = base_s59 / (base_s59 + base_s60) if (base_s59 + base_s60) else 0.5
    results = []
    for fam_id, r in fam.items():
        n_genomes = r["n_genomes"]
        s59 = r["s59_genomes"]; s60 = r["s60_genomes"]
        tot = s59 + s60
        # baseline-corrected site enrichment: deviation of this family's S59 fraction
        # from the universe S59 fraction (77:24), rescaled to 0..1.
        frac59 = s59 / tot if tot else base_frac59
        denom = max(base_frac59, 1 - base_frac59)
        site_spec = abs(frac59 - base_frac59) / denom if denom else 0.0
        themes = fam_theme.get(fam_id, {})
        if not themes:
            results.append((fam_id, n_genomes, r["n_members"], s59, s60,
                            "none", 0.0, 0.0, 0))
            continue
        # dominant theme = theme with most linked members
        best_theme = max(themes, key=lambda t: len(themes[t]))
        n_linked_best = len(themes[best_theme])
        # proximity consistency: fraction of linked members sharing dominant theme
        all_linked = set()
        for t in themes:
            all_linked |= themes[t]
        prox_consistency = n_linked_best / len(all_linked) if all_linked else 0.0
        score = n_genomes * prox_consistency * (0.25 + site_spec)  # site floor so non-specific still scores
        results.append((fam_id, n_genomes, r["n_members"], s59, s60,
                        best_theme, round(prox_consistency, 3),
                        round(score, 3), n_linked_best))
    results.sort(key=lambda x: -x[7])
    with open(os.path.join(OUT, "stage4_ranked_families.tsv"), "w") as o:
        o.write("family_id\tn_genomes\tn_members\ts59_genomes\ts60_genomes\t"
                "linked_pathway_theme\tproximity_consistency\tscore\tn_members_linked_best\n")
        for row in results:
            o.write("\t".join(str(x) for x in row) + "\n")
    # per-theme rollup
    theme_roll = collections.Counter()
    theme_fam = collections.Counter()
    for fam_id, n_genomes, n_members, s59, s60, th, pc, sc, nlb in results:
        if th != "none":
            theme_fam[th] += 1
            theme_roll[th] += nlb
    with open(os.path.join(OUT, "stage4_theme_rollup.tsv"), "w") as o:
        o.write("theme\tn_families_linked\tn_member_links\n")
        for th in sorted(theme_fam, key=lambda t: -theme_fam[t]):
            o.write(f"{th}\t{theme_fam[th]}\t{theme_roll[th]}\n")
    n_linked = sum(1 for x in results if x[5] != "none")
    log(f"STAGE4: {len(results)} families scored; {n_linked} got a gap-theme link")
    return results

# ----------------------------------------------------------------------
def main():
    rows, member_index = stage1_families()
    genome_keys = set()
    for r in rows:
        genome_keys.update(r["genomes"].keys())
    genome_gap_themes = stage2_gaps(genome_keys)
    member_links, anchor_counts = stage3_context(rows, member_index, genome_gap_themes)
    results = stage4_score(rows, member_index, member_links)
    log("DONE")

if __name__ == "__main__":
    main()
