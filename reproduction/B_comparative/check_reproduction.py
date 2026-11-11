#!/usr/bin/env python3
"""Recompute comparison.tsv for the part-B (comparative) re-execution from results/.

Reads
  quantities.tsv            one row per manuscript quantity: id, quantity, location, manuscript_value,
                            original_value, selector (where the reproduced value lives in results/),
                            compare (how it is compared with the manuscript value), note
  expected_differences.tsv  ids whose status is expected to be "differs" or "not re-run", with the cause
Writes
  comparison.tsv            quantity, manuscript location, manuscript value, original-output value,
                            reproduced value, status, note (plus the id)
Exits 1 if a status is "differs" (or a reproduced value is missing) for an id not listed in
expected_differences.tsv, or if a listed difference no longer differs (the list is then stale).

--run-r  additionally re-executes provenance/review-loop/05-revision-round2/reproduction/fit_traits.R on
         the shipped tree and trait table (needs Rscript with ape, caper, phylolm, phangorn; set R_LIBS)
         in a fresh directory and compares every coefficient and P value with the shipped
         diagnostic-tests.tsv (|difference| <= 1e-6 for converged fits; boundary fits for nitrogenase and
         RuBisCO, whose estimates are numerically zero, only need P > 0.99).

Selectors
  tsv:<file>:<col>=<val>[&<col>=<val>]:<column>    value of <column> in the first matching row
  json:<file>:<key>[.<key>...]                      value in a JSON file (integer keys index lists)
  prev:<trait table>:<trait>:<site>                 fraction of genomes with trait = 1 (NA excluded)
  range:<seed_ranges.tsv>:<trait>:<statistic>       "min..max" over seeds
  bh:<tests tsv>:<p column>:<trait>:<family size>   Benjamini-Hochberg q of one trait (family size 0 = number of finite P)
  none                                              not re-run
Compare
  str        string equality                 round      numeric equality at the manuscript's decimals
  sig        equal at the manuscript's significant digits (for 4.3e-8 style values)
  abs:<t>    |reproduced - manuscript| <= t (status "reproduced within tolerance")
  inrange    manuscript value inside the reproduced "min..max" (within tolerance: seed range)
  lt:<x>     reproduced < x  (the statement "P < x" holds)        gt:<x> reproduced > x
  zero       reproduced prevalence is 0 (the manuscript states complete separation)
  info       value not stated in the manuscript; reported as "informational (not stated in manuscript)"
  none       not re-run
"""
import argparse, csv, json, math, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parents[1]

def num(x):
    x = str(x).strip().replace("−", "-").replace(",", "")
    m = re.fullmatch(r"(-?[\d.]+)\s*(?:x|\\times|×)\s*10\^?\{?(-?\d+)\}?", x)
    if m:
        return float(m.group(1)) * 10 ** int(m.group(2))
    return float(x.rstrip("%"))

def decimals(s):
    s = str(s).strip().rstrip("%")
    if "e" in s.lower() or "10^" in s or "times" in s:
        return None
    return len(s.split(".")[1]) if "." in s else 0

def sigdigits(s):
    mant = re.split(r"e|x|\\times|×", str(s).strip(), flags=re.I)[0].strip().lstrip("-").replace(".", "").lstrip("0")
    return max(len(mant), 1)

def select(sel):
    if sel == "none":
        return None
    kind, rest = sel.split(":", 1)
    if kind == "tsv":
        f, cond, col = rest.rsplit(":", 2)
        conds = [c.split("=", 1) for c in cond.split("&")] if cond else []
        with open(HERE / f, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if all(r.get(k) == v for k, v in conds):
                    return r[col]
        return None
    if kind == "json":
        f, path = rest.split(":", 1)
        v = json.loads((HERE / f).read_text())
        for k in path.split("."):
            v = v[int(k)] if isinstance(v, list) else v[k]
        return v
    if kind == "prev":
        f, trait, site = rest.split(":")
        rows = [r for r in csv.DictReader(open(HERE / f), delimiter="\t") if r["site"] == site and r[trait].strip() not in ("NA", "")]
        return f"{sum(float(r[trait]) for r in rows) / len(rows):.6f}"
    if kind == "range":
        f, trait, stat = rest.split(":")
        for r in csv.DictReader(open(HERE / f), delimiter="\t"):
            if r["trait"] == trait and r["statistic"] == stat:
                return f"{r['min']}..{r['max']}"
        return None
    if kind == "bh":
        f, col, trait, fam = rest.split(":")
        ps = {}
        with open(HERE / f, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    p = float(r[col])
                except ValueError:
                    continue
                if math.isfinite(p):
                    ps[r["trait"]] = p
        m = int(fam) or len(ps)
        order = sorted(ps, key=ps.get); q = {}; run = 1.0
        for i in range(len(order), 0, -1):
            run = min(run, ps[order[i - 1]] * m / i); q[order[i - 1]] = run
        return f"{q[trait]:.6g}" if trait in q else None
    raise ValueError(sel)

def compare(man, rep, how):
    if how == "info":
        return ("informational (not stated in manuscript)" if rep is not None else "differs"), ""
    if how == "none" or rep is None:
        return "not re-run" if how == "none" else "differs", ""
    try:
        if how == "str":
            return ("reproduced" if str(rep).strip() == str(man).strip() else "differs"), ""
        if how == "zero":
            return ("reproduced" if abs(float(rep)) < 1e-12 else "differs"), ""
        if how.startswith("lt:") or how.startswith("gt:"):
            x = float(how[3:]); v = float(rep)
            ok = v < x if how.startswith("lt:") else v > x
            return ("reproduced" if ok else "differs"), ""
        if how == "inrange":
            lo, hi = (float(v) for v in str(rep).split(".."))
            m = num(man)
            if lo <= m <= hi:
                return ("reproduced" if lo == hi else "reproduced within tolerance"), f"tolerance: range over seeds {lo:g} to {hi:g}"
            return "differs", f"outside seed range {lo:g} to {hi:g}"
        m, v = num(man), float(rep)
        if how == "round":
            d = decimals(man)
            if d is None:
                how = "sig"
            else:
                return ("reproduced" if round(v, d) == round(m, d) or f"{v:.{d}f}" == f"{m:.{d}f}" else "differs"), ""
        if how == "sig":
            s = sigdigits(man)
            return ("reproduced" if float(f"{v:.{s - 1}e}") == float(f"{m:.{s - 1}e}") else "differs"), ""
        if how.startswith("abs:"):
            t = float(how[4:])
            if abs(v - m) <= 1e-15:
                return "reproduced", ""
            return ("reproduced within tolerance" if abs(v - m) <= t else "differs"), f"tolerance: |difference| <= {t:g}"
    except (ValueError, TypeError) as e:
        return "differs", f"comparison failed: {e}"
    raise ValueError(how)

def run_fit_traits():
    """Exact re-execution of fit_traits.R on shipped inputs; returns list of (id, quantity, rep, status, note)."""
    src = PKG / "provenance/review-loop/05-revision-round2/reproduction"
    if not shutil.which("Rscript"):
        return [("R-exec", "fit_traits.R re-execution", None, "not re-run", "Rscript not found")]
    base = Path(os.environ.get("TMPDIR", HERE)) if os.environ.get("TMPDIR") else HERE / "results"
    d = Path(tempfile.mkdtemp(prefix="fit_traits_check_", dir=base))
    shutil.copy(src / "trait_table.tsv", d); shutil.copy(PKG / "analyses-ibex/12_phylo_trait/aquatic_bac120.tree", d)
    p = subprocess.run(["Rscript", str(src / "fit_traits.R"), str(d)], capture_output=True, text=True)
    if p.returncode != 0:
        return [("R-exec", "fit_traits.R re-execution", None, "differs", p.stderr[-300:].replace("\n", " "))]
    rd = lambda f: {r["trait"]: r for r in csv.DictReader(open(f, newline=""), delimiter="\t")}
    new, old = rd(d / "diagnostic-tests.tsv"), rd(src / "diagnostic-tests.tsv")
    out = []
    for t, o in old.items():
        n = new[t]
        for col in ("coef", "p", "class_p", "q_finite"):
            if o[col] in ("NA", ""):
                ok = n[col] in ("NA", ""); diff = 0.0
            else:
                nv, ov = float(n[col]), float(o[col]); diff = abs(nv - ov)
                boundary = t in ("nif_nitrogenase", "rubisco_cbb")
                if diff <= 1e-6:
                    ok = True
                elif boundary and col == "coef":
                    ok = abs(nv) < 1e-3 and abs(ov) < 1e-3
                elif (boundary and col == "p") or col == "q_finite":
                    ok = nv > 0.99 and ov > 0.99
                else:
                    ok = False
            out.append((f"R-exec:{t}:{col}", f"fit_traits.R re-execution, {t} {col}", n[col],
                        "reproduced" if diff == 0 else ("reproduced within tolerance" if ok else "differs"),
                        f"shipped {o[col]}; |difference| {diff:.2g}" + ("" if diff == 0 else "; tolerance 1e-6 (boundary fits: P > 0.99)")))
    shutil.rmtree(d, ignore_errors=True)
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-r", action="store_true")
    a = ap.parse_args()
    expected = {r["id"]: r for r in csv.DictReader(open(HERE / "expected_differences.tsv"), delimiter="\t")}
    rows, problems = [], []
    for q in csv.DictReader(open(HERE / "quantities.tsv"), delimiter="\t"):
        try:
            rep = select(q["selector"])
        except (OSError, KeyError, IndexError, ValueError) as e:
            rep, err = None, f"result missing ({type(e).__name__}: {e})"
        else:
            err = ""
        if isinstance(rep, float):
            rep = f"{rep:.6g}"
        status, cnote = compare(q["manuscript_value"], rep, q["compare"])
        if err and q["compare"] != "none":
            status = "differs"; cnote = err
        note = "; ".join(x for x in (q["note"], cnote) if x)
        rows.append([q["id"], q["quantity"], q["location"], q["manuscript_value"], q["original_value"],
                     "" if rep is None else str(rep), status, note])
        exp = expected.get(q["id"], {}).get("expected_status")
        if status in ("differs", "not re-run") and exp != status:
            problems.append(f"{q['id']}: {status} but not listed as expected ({cnote or q['note']})")
        if exp and exp != status:
            problems.append(f"{q['id']}: listed as expected '{exp}' but status is '{status}'")
    if a.run_r:
        for i, quantity, rep, status, note in run_fit_traits():
            rows.append([i, quantity, "provenance/review-loop/05-revision-round2/reproduction/diagnostic-tests.tsv", "", "", rep or "", status, note])
            if status == "differs":
                problems.append(f"{i}: {note}")
    with open(HERE / "comparison.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "quantity", "manuscript_location", "manuscript_value", "original_output_value", "reproduced_value", "status", "note"])
        w.writerows(rows)
    counts = {}
    for r in rows:
        counts[r[6]] = counts.get(r[6], 0) + 1
    print("comparison.tsv:", len(rows), "rows;", ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())))
    if problems:
        print("UNEXPECTED:", *problems, sep="\n  ")
        sys.exit(1)
    print("All statuses match expected_differences.tsv.")

if __name__ == "__main__":
    main()
