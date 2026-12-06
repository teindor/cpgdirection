#!/usr/bin/env python3
"""The component-adjusted nasal pairs of CAAPA and URECA as an add file for the measured layer of cpgdirection,
in the format of tools/out/measured_eqtms_add_nov2026_sources.csv.gz (one row per cohort and pair).

Ruling of 2 Dec 2026: only pairs that survive adjustment for five components count (kept_by "B only" or "both").
The sign is the sign of the adjusted correlation (r_B). A pair kept by both analyses with opposite signs is dropped.

Reads the kept pairs written by nasal_eqtm_cis.py / nasal_eqtm_cis_v2.py and, for the report only, the package's
measured table. Writes
  measured_eqtms_add_nasal_geo2026.csv.gz   cpg_id, target_gene, tissue, direction, tss_dist, n_cohorts,
                                            cohort_agreement, cohorts, source, r_adjusted, p_min, kept_by
  measured_eqtms_add_nasal_geo2026.md       counts, agreement between the cohorts and with EVA-PR
Changes nothing else.

Usage
  python3 nasal_geo_add_file.py --out ~/cpgd_local/nasal_yardstick/out --ref ~/cpgd_local/nasal_yardstick/ref \
      [--caapa <caapa_eqtm_pooled.csv.gz>] [--ureca <ureca_v2_eqtm_pooled.csv.gz>]
"""
import argparse, datetime, math, os, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True); ap.add_argument("--ref", required=True)
ap.add_argument("--caapa", default=None); ap.add_argument("--ureca", default=None)
a = ap.parse_args()
OUT, REF = os.path.expanduser(a.out), os.path.expanduser(a.ref)
files = {"CAAPA_nasal": (os.path.expanduser(a.caapa) if a.caapa else os.path.join(OUT, "caapa_eqtm_pooled.csv.gz"), "caapa_nasal_geo"),
         "URECA_nasal": (os.path.expanduser(a.ureca) if a.ureca else os.path.join(OUT, "ureca_v2_eqtm_pooled.csv.gz"), "ureca_nasal_geo")}
L = []
def say(s=""):
    print(s, flush=True); L.append(s)
def wil(k, n, z=1.96):
    if n == 0: return float("nan"), float("nan")
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h
def agree(x, cx, cy):
    k = int((x[cx] == x[cy]).sum()); lo, hi = wil(k, len(x)); return f"{len(x):,} | {k / max(len(x), 1):.3f} | [{lo:.3f}, {hi:.3f}]"

say("# Add file: component-adjusted nasal pairs of CAAPA and URECA"); say()
say(f"Run {datetime.datetime.now():%Y-%m-%d %H:%M}. Pairs kept after adjustment for five components (kept by B only or by both); sign of the adjusted correlation; "
    "pairs kept by both analyses with opposite signs dropped."); say()
say("| cohort | file | kept pairs | adjusted class | opposite signs, dropped | in the add file | negative | CpGs | genes |"); say("|---|---|---|---|---|---|---|---|---|")
parts = []
for cohort, (f, src) in files.items():
    if not os.path.exists(f): sys.exit(f"file not found: {f}")
    T = pd.read_csv(f); T["target_gene"] = T.target_gene.astype(str).str.upper().str.strip()
    B = T[T.kept_by.isin(["B only", "both"]) & (T.r_B != 0)].copy(); B["direction"] = np.sign(B.r_B).astype(int)
    conflict = (B.kept_by == "both") & (np.sign(B.r_A) != np.sign(B.r_B)); n_conf = int(conflict.sum()); B = B[~conflict]
    B = B[B.tss_dist.abs() <= 250000].drop_duplicates(["cpg_id", "target_gene"])
    say(f"| {cohort} | {os.path.basename(f)} | {len(T):,} | {len(B) + n_conf:,} | {n_conf:,} | {len(B):,} | {float((B.direction == -1).mean()):.3f} | {B.cpg_id.nunique():,} | {B.target_gene.nunique():,} |")
    parts.append(pd.DataFrame({"cpg_id": B.cpg_id.values, "target_gene": B.target_gene.values, "tissue": "nasal_epithelium", "direction": B.direction.values,
                               "tss_dist": B.tss_dist.values.astype(int), "n_cohorts": 1, "cohort_agreement": 1.0, "cohorts": cohort, "source": src,
                               "r_adjusted": B.r_B.values, "p_min": B.p_min.values, "kept_by": B.kept_by.values}))
add = pd.concat(parts, ignore_index=True).sort_values(["source", "cpg_id", "target_gene"])
assert add.direction.isin([-1, 1]).all() and not add.duplicated(["source", "cpg_id", "target_gene"]).any()
fo = os.path.join(OUT, "measured_eqtms_add_nasal_geo2026.csv.gz"); add.to_csv(fo, index=False)
say(); say(f"Written: {os.path.basename(fo)}, {len(add):,} rows."); say()

c, u = (add[add.cohorts == k][["cpg_id", "target_gene", "direction"]] for k in ("CAAPA_nasal", "URECA_nasal"))
cu = c.merge(u, on=["cpg_id", "target_gene"], suffixes=("_c", "_u")); same = cu[cu.direction_c == cu.direction_u]
say("## The two cohorts against each other"); say()
say("| pairs in both add sets | same sign | 95% CI |"); say("|---|---|---|"); say(f"| {agree(cu, 'direction_c', 'direction_u')} |"); say()
say(f"Pairs in both with the same sign (two independent donor groups): {len(same):,}. Pairs in both with opposite signs (a tie, dropped by the build): {len(cu) - len(same):,}."); say()

fm = os.path.join(REF, "measured_eqtms.csv.gz")
if os.path.exists(fm):
    Me = pd.read_csv(fm); Me["target_gene"] = Me.target_gene.astype(str).str.upper().str.strip(); Me = Me[Me.direction.isin([-1, 1])]
    say("## Against the package's measured pairs (the evidence bar is sign agreement of .85 or more)"); say()
    say("| cohort | measured tissue | shared pairs | same sign | 95% CI |"); say("|---|---|---|---|---|")
    for cohort, x in (("CAAPA_nasal", c), ("URECA_nasal", u), ("both, same sign", same.rename(columns={"direction_c": "direction"})[["cpg_id", "target_gene", "direction"]])):
        for tis in ("nasal_epithelium", "blood", "solid_tissue"):
            r = Me[Me.tissue == tis].drop_duplicates(["cpg_id", "target_gene"])[["cpg_id", "target_gene", "direction"]].rename(columns={"direction": "d_ref"})
            say(f"| {cohort} | {tis} | {agree(x.merge(r, on=['cpg_id', 'target_gene']), 'direction', 'd_ref')} |")
    say()
    ev = Me[Me.tissue == "nasal_epithelium"].drop_duplicates(["cpg_id", "target_gene"])[["cpg_id", "target_gene", "direction"]].rename(columns={"direction": "d_ev"})
    al = c.rename(columns={"direction": "d_c"}).merge(u.rename(columns={"direction": "d_u"}), on=["cpg_id", "target_gene"], how="outer").merge(ev, on=["cpg_id", "target_gene"], how="outer")
    d = al[["d_c", "d_u", "d_ev"]]; ngrp = d.notna().sum(axis=1); unan = d.max(axis=1) == d.min(axis=1)
    say("## What the nasal measured layer would hold (EVA-PR as in the package now, plus the two cohorts)"); say()
    say("| | pairs |"); say("|---|---|")
    say(f"| measured nasal pairs in the package now | {len(ev):,} |")
    say(f"| pairs in the union of the three | {len(al):,} |")
    say(f"| measured by one donor group | {int((ngrp == 1).sum()):,} |")
    say(f"| measured by two or three donor groups | {int((ngrp >= 2).sum()):,} |")
    say(f"| of which all agree (candidates for a replicated nasal rung) | {int(((ngrp >= 2) & unan).sum()):,} |")
    say(f"| of which they disagree | {int(((ngrp >= 2) & ~unan).sum()):,} |")
    say(f"| measured by all three, all agree | {int(((ngrp == 3) & unan).sum()):,} |"); say()
    say("EVA-PR counts here as one donor group; its own cohort structure is the package's.")
else:
    say("measured_eqtms.csv.gz not found in --ref: agreement with the package's measured pairs not computed.")
open(os.path.join(OUT, "measured_eqtms_add_nasal_geo2026.md"), "w").write("\n".join(L) + "\n")
