#!/usr/bin/env python3
"""Nasal-epithelium cis eQTMs from public GEO data, by the recipe of the BLUEPRINT build
(tools/blueprint_eqtm_cis.py + tools/build_blueprint_yardstick.py), for an independent nasal yardstick.

Cohorts
  caapa  GSE250513 (EPIC, average beta) + GSE240567 (RNA-seq, voom log2 CPM). Samples are paired through the
         methylation series matrix: array ID = first word of the title, RandomID = source name.
  ureca  GSE217337 (EPIC, SWAN beta) + GSE145505 (RNA-seq raw counts). GEO gives no shared sample ID, so the
         pairing is rebuilt in two steps and checked against itself:
         1. anchors: a methylation sample and an RNA library are paired when sex, collection site and the
            ciliated-cell fraction (4 decimals) match one-to-one;
         2. the data: DNA and RNA came from the same brush, so a person's methylation predicts that person's
            expression at strong cis eQTMs. Pairs of CpG and gene are chosen on the anchors, every methylation
            sample is scored against every library, and
            - each anchor is tested out of fold (five folds): is its library the best-scoring of all libraries?
            - a sample without a one-to-one match is paired only when the best-scoring free library of ALL is one
              of the libraries that share its sex, site and ciliated-cell fraction, with a z-score of 4 or more.
         Version 2 scores the anchors under several settings and prints one line for each: components removed
         before scoring (--id-k, default 5,10,20), where the CpG-gene pairs come from (chosen on the training
         anchors, or, with --panel, the component-adjusted pairs kept in ANOTHER cohort, which need no folds),
         and the z-score (along each methylation sample, or also along each library). Two figures per line:
           recall     the anchor's own library is the best-scoring of all libraries;
           precision  of the anchors whose best-scoring library reaches z >= 4, the share where it is their own.
         Rule, written before the run: step 2 is trusted under the setting with the most correct accepted anchors,
         if its precision is 0.99 or more with at least 50 accepted anchors, or its recall is 0.90 or more. Then
         an anchor is dropped only when the data contradict it (another library is best with z >= 4), and samples
         are added as above. Otherwise: anchors only, none added.
         With --key <csv: meth_id,lib_id> (a key from the authors) that file is used and nothing is inferred.

Recipe (same as BLUEPRINT): every CpG within 250 kb of a gene's hg19 TSS; residual Pearson correlation under
  A  the design covariates (sex, age where it varies, collection site)
  B  A plus the first 5 principal components of methylation and of expression
two-sided p from the t distribution, one Benjamini-Hochberg pass at 5% over both sets of p-values, a pair is kept
when either analysis survives, sign from the analysis with the smaller p.
Methylation: probes failing detection (p > 0.01) in more than 5% of the samples read are dropped, a failed value is
set to the probe mean, beta is turned into an M-value (clipped to 0.001-0.999).

Reads only. Writes into --out:
  <cohort>_eqtm_all_tested.npz   every tested pair: cpg and gene index, strand-oriented distance, r_A, r_B
  <cohort>_eqtm_pooled.csv.gz    the kept pairs (cpg_id, target_gene, direction, tss_dist, r_A, r_B, p_min, analysis, kept_by)
  <cohort>_pairing.csv           which methylation sample was paired with which expression sample, and how
  <cohort>_eqtm_report.md        counts and sign agreement with the package's measured pairs

Usage
  python3 nasal_eqtm_cis.py --cohort caapa --dir ~/cpgd_local/nasal_yardstick --ref ~/cpgd_local/nasal_yardstick/ref \
      --out ~/cpgd_local/nasal_yardstick/out
--ref holds gene_tss_hg19.csv (gene, chr, tss, strand), cpg_pos_hg19.csv (cpg_id, chr, pos) and, optionally,
measured_eqtms.csv.gz (the package's measured table), all exported from the installed cpgdirection.
"""
import argparse, datetime, glob, gzip, math, os, re, sys, time
try:
    import numpy as np, pandas as pd
except ImportError as e:
    sys.exit(f"This script needs numpy and pandas ({e}). Install with: python3 -m pip install numpy pandas scipy")
try:
    from scipy import stats
    def p_from_r(r, df):
        return 2 * stats.t.sf(np.abs(r * np.sqrt(df / np.maximum(1 - r * r, 1e-12))), df)
except ImportError:                                     # normal approximation, fine at df > 100
    def p_from_r(r, df):
        t = np.abs(r * np.sqrt(df / np.maximum(1 - r * r, 1e-12)))
        return np.vectorize(lambda x: math.erfc(x / math.sqrt(2)))(t)

W, K, DETP, MAXFAIL = 250000, 5, 0.01, 0.05
ID_MAX, ID_MINR, ID_Z, ID_FOLDS, ID_TRUST = 3000, 0.30, 4.0, 5, 0.90      # pairing by the data (ureca)
ID_PREC, ID_MINACC = 0.99, 50
ap = argparse.ArgumentParser()
ap.add_argument("--cohort", required=True, choices=["caapa", "ureca"])
ap.add_argument("--dir", required=True); ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--key", default=None, help="ureca only: csv with columns meth_id,lib_id")
ap.add_argument("--anchors-only", action="store_true", help="ureca only: do not add pairs from the data")
ap.add_argument("--scale", default="m", choices=["m", "beta"])
ap.add_argument("--panel", default=None, help="ureca only: <cohort>_eqtm_pooled.csv.gz of another cohort, as a source of CpG-gene pairs for the identity score")
ap.add_argument("--id-k", default="5,10,20", help="ureca only: numbers of components removed before the identity score")
ap.add_argument("--tag", default=None, help="prefix of the output files (default: the cohort)")
ap.add_argument("--chunk", type=int, default=20000)
a = ap.parse_args()
D, REF, OUT = (os.path.expanduser(x) for x in (a.dir, a.ref, a.out)); os.makedirs(OUT, exist_ok=True)
TAG = a.tag or a.cohort; ID_KS = sorted({int(x) for x in a.id_k.split(",") if x.strip()})
t0 = time.time(); L = []
def say(s=""):
    print(s, flush=True); L.append(s)
def one(pattern):
    f = sorted(glob.glob(os.path.join(D, "**", pattern), recursive=True))
    if len(f) != 1: sys.exit(f"expected exactly one file matching {pattern} under {D}, found {len(f)}: {f}")
    return f[0]
def series_matrix(path):
    """One dict per sample; characteristics are parsed by their key, because GEO shifts them between rows."""
    S = None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line.startswith("!Sample_"): continue
            p = line.rstrip("\n").split("\t"); key = p[0][8:]; vals = [v.strip('"') for v in p[1:]]
            if S is None: S = [dict() for _ in vals]
            for i, v in enumerate(vals):
                if key == "characteristics_ch1":
                    if ":" in v:
                        k, x = v.split(":", 1); S[i][k.strip().lower()] = x.strip()
                else: S[i].setdefault(key, v)
    return S
def num(x):
    try: return float(x)
    except (TypeError, ValueError): return float("nan")
def wil(k, n, z=1.96):
    if n == 0: return float("nan"), float("nan")
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1)
def zrow(X):
    X = X - X.mean(axis=1, keepdims=True); s = np.sqrt((X * X).sum(axis=1, keepdims=True)); s[s == 0] = 1; return X / s
def design(sex, age, site):
    cov = [np.ones(len(sex)), (np.asarray(sex) == "Male").astype(float)]; names = ["sex"]
    if np.nanstd(age) > 0: cov.append(np.asarray(age, float)); names.append("age")
    for s in sorted(set(site))[1:]: cov.append((np.asarray(site) == s).astype(float)); names.append(f"site {s}")
    C = np.column_stack(cov); Q, _ = np.linalg.qr(C); return Q, C.shape[1] - 1, names
def residualize(X, Q, k=K):
    """Rows are features. Returns the residual matrix (float32) and its first k sample-space components."""
    n = X.shape[1]; R = np.empty(X.shape, dtype=np.float32); S = np.zeros((n, n))
    for i in range(0, len(X), 50000):
        b = X[i:i + 50000].astype(np.float64); b = b - (b @ Q) @ Q.T; R[i:i + 50000] = b; bc = b - b.mean(axis=1, keepdims=True); S += bc.T @ bc
    w, v = np.linalg.eigh(S); o = np.argsort(w)[::-1][:k]; return R, v[:, o], w[o] / w.sum()
def remove(Rm, pc, rows=None):
    b = (Rm if rows is None else Rm[rows]).astype(np.float64); return b - (b @ pc) @ pc.T

say(f"# Nasal cis eQTMs: {a.cohort}"); say(); say(f"Run {datetime.datetime.now():%Y-%m-%d %H:%M}. Window {W:,} bp, {K} components in analysis B, methylation scale: {a.scale}."); say()

# ---------------------------------------------------------------- reference tables
rg = pd.read_csv(os.path.join(REF, "gene_tss_hg19.csv")); rg["gene"] = rg.gene.astype(str).str.upper(); rg = rg.dropna(subset=["chr", "tss"]).drop_duplicates("gene").set_index("gene")
rg["sgn"] = np.where(rg.strand.astype(str).isin(["-", "-1"]), -1, 1)
rc = pd.read_csv(os.path.join(REF, "cpg_pos_hg19.csv")).dropna(subset=["chr", "pos"]).drop_duplicates("cpg_id").set_index("cpg_id")

# ---------------------------------------------------------------- loaders
def load_expr(f_expr, cols, counts):
    E = pd.read_csv(f_expr, index_col=0); E.columns = E.columns.astype(str); E = E[list(cols)]
    if not counts:
        sym = pd.Series(E.index.astype(str).str.split("-", n=1).str[1], index=E.index).str.upper(); G = E.values.astype(np.float64)
    else:
        mapf = glob.glob(os.path.join(D, "**", "GSE240567_*voom_norm_counts*.csv.gz"), recursive=True)
        if not mapf: sys.exit("ureca needs the CAAPA voom file for the Ensembl-to-symbol map (its row names are ENSG-SYMBOL)")
        ids = pd.read_csv(mapf[0], usecols=[0]).iloc[:, 0].astype(str); e2s = dict(zip(ids.str.split("-", n=1).str[0], ids.str.split("-", n=1).str[1].str.upper()))
        cnt = E.values.astype(np.float64); lib = cnt.sum(axis=0); ok = ((cnt / lib * 1e6) > 1).mean(axis=1) >= 0.2
        E = E[ok]; G = np.log2((cnt[ok] + 0.5) / (lib + 1) * 1e6); sym = pd.Series([e2s.get(str(x).split(".")[0]) for x in E.index], index=E.index)
    gmin = G.min(axis=1, keepdims=True)
    gk = (G.std(axis=1) > 0) & ((G == gmin).mean(axis=1) < 0.2) & sym.notna().values & sym.isin(rg.index).values & ~sym.duplicated().values
    say(f"Expression: {len(sym):,} genes in the file, {int(gk.sum()):,} kept (variable, expressed, named, with an hg19 TSS in the package table); {len(cols)} samples read.")
    return G[gk], sym.values[gk]
def load_meth(f_meth, want):
    with gzip.open(f_meth, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t"); first = fh.readline().rstrip("\n").split("\t")
    head = [h.strip('"') for h in head]
    names = (["CpG"] + head) if len(first) == len(head) + 1 else (["CpG"] + head[1:])
    want = list(want); miss = [m for m in want if m not in names]
    if miss: sys.exit(f"{len(miss)} methylation IDs are not columns of the matrix, e.g. {miss[:3]}")
    dcol = [m + "_Detection_Pval" for m in want]; has_det = all(d in names for d in dcol)
    blocks, ids, n_read, n_fail = [], [], 0, 0
    for ch in pd.read_csv(f_meth, sep="\t", header=None, skiprows=1, names=names, usecols=["CpG"] + want + (dcol if has_det else []),
                          chunksize=a.chunk, na_values=["NA", "NaN", ""], low_memory=False):
        cid = ch["CpG"].astype(str).str.strip('"'); n_read += len(ch); keep = cid.isin(rc.index).values
        b = ch[want].to_numpy(dtype=np.float64)[keep]; cid = cid.values[keep]
        bad = ((ch[dcol].to_numpy(dtype=np.float64)[keep] > DETP) | np.isnan(b)) if has_det else np.isnan(b)
        okp = bad.mean(axis=1) <= MAXFAIL; n_fail += int((~okp).sum()); b, bad, cid = b[okp], bad[okp], cid[okp]
        b[bad] = np.nan; mu = np.nanmean(b, axis=1, keepdims=True); b = np.where(np.isnan(b), mu, b)
        if a.scale == "m":
            b = np.clip(b, 0.001, 0.999); b = np.log2(b / (1 - b))
        blocks.append(b.astype(np.float32)); ids.append(cid)
        if n_read % (a.chunk * 10) == 0: print(f"  methylation rows read: {n_read:,} ({time.time() - t0:.0f} s)", flush=True)
    Mx = np.vstack(blocks); cid = np.concatenate(ids); del blocks
    ck = (Mx.std(axis=1) > 0) & ~pd.Series(cid).duplicated().values
    say(f"Methylation: {n_read:,} probes in the file, {n_fail:,} dropped for detection, {int(ck.sum()):,} kept with an hg19 position"
        f"{'' if has_det else ' (no detection columns found)'}; {len(want)} samples read.")
    return Mx[ck], cid[ck]
def cis_scan(Zm_fun, Zg_list, cid, gid):
    """Zm_fun(row index array) -> list of standardized methylation blocks, one per analysis; Zg_list: standardized expression, one per analysis."""
    gchr, gtss, gsg = rg.loc[gid, "chr"].astype(str).values, rg.loc[gid, "tss"].values.astype(np.int64), rg.loc[gid, "sgn"].values
    cchr, cpos = rc.loc[cid, "chr"].astype(str).values, rc.loc[cid, "pos"].values.astype(np.int64)
    CI, GI, DI, RR = [], [], [], [[] for _ in Zg_list]
    for chrom in sorted(set(gchr) & set(cchr)):
        ci = np.where(cchr == chrom)[0]; ci = ci[np.argsort(cpos[ci])]; p = cpos[ci]; Zm = Zm_fun(ci)
        for gi in np.where(gchr == chrom)[0]:
            lo, hi = np.searchsorted(p, gtss[gi] - W), np.searchsorted(p, gtss[gi] + W, side="right")
            if hi > lo:
                CI.append(ci[lo:hi]); GI.append(np.full(hi - lo, gi, np.int32)); DI.append((p[lo:hi] - gtss[gi]) * gsg[gi])
                for k, Zg in enumerate(Zg_list): RR[k].append(Zm[k][lo:hi] @ Zg[gi])
    return np.concatenate(CI), np.concatenate(GI), np.concatenate(DI), [np.concatenate(r) for r in RR]

# ---------------------------------------------------------------- samples, data, pairing
if a.cohort == "caapa":
    f_meth = one("GSE250513_Final_methylation_matrix_processed.txt.gz"); f_expr = one("GSE240567_*voom_norm_counts*.csv.gz")
    M = series_matrix(one("GSE250513_series_matrix.txt.gz")); ecols = set(pd.read_csv(f_expr, nrows=0).columns[1:].astype(str)); rows = []
    for s in M:
        src = s.get("source_name_ch1", "")
        if src.startswith("nasal epithelium,") and src.split(",", 1)[1].strip() in ecols:
            rows.append(dict(meth_id=s["title"].split()[0], expr_id=src.split(",", 1)[1].strip(), sex=s.get("sex"), age=num(s.get("age")), site=s.get("site"), asthma=s.get("asthma"), paired_by="GEO record"))
    P = pd.DataFrame(rows); P = P[P.sex.isin(["Male", "Female"]) & P.age.notna() & P.site.notna()].drop_duplicates("expr_id").drop_duplicates("meth_id").reset_index(drop=True)
    say(f"Pairing: {len(M)} methylation records, {len(P)} nasal samples with an expression column (RandomID), sex, age and site."); say()
    G, gid = load_expr(f_expr, P.expr_id.values, counts=False); Mx, cid = load_meth(f_meth, P.meth_id.values)
else:
    f_meth = one("GSE217337_ProcessedBetas_EPIC.txt.gz"); f_expr = one("GSE145505_*combined_counts.csv.gz")
    M = series_matrix(one("GSE217337_series_matrix.txt.gz")); R = series_matrix(one("GSE145505_series_matrix.txt.gz"))
    ecols = set(pd.read_csv(f_expr, nrows=0).columns[1:].astype(str))
    site_map = {"1": "UNBS4", "2": "UNBS2", "3": "UNBS3", "4": "UNBS1"}     # read off the one-to-one matches (71 of 72 agree)
    Mt = pd.DataFrame([dict(meth_id=re.search(r"\[(.+?)\]", s.get("title", "[]")).group(1), sex=s.get("sex"), site=site_map.get(s.get("collection_site")),
                            cil=round(num(s.get("percentciliatedepicells")), 4)) for s in M])
    Rt = pd.DataFrame([dict(expr_id=s.get("description"), sex=s.get("sex"), site=s.get("site"), cil=round(num(s.get("percent ciliated epithelial cells")), 4),
                            subject=s.get("title", "").split()[0]) for s in R if s.get("description") in ecols])
    Mt = Mt[Mt.sex.isin(["Male", "Female"]) & Mt.site.notna()].drop_duplicates("meth_id").reset_index(drop=True)
    Rt = Rt[Rt.sex.isin(["Male", "Female"]) & Rt.site.notna()].drop_duplicates("expr_id").reset_index(drop=True)
    cand = Mt.merge(Rt[Rt.cil.notna()], on=["sex", "site", "cil"])                 # every library sharing a sample's sex, site and ciliated fraction
    anch = cand[~cand.meth_id.duplicated(keep=False) & ~cand.expr_id.duplicated(keep=False)].copy(); anch["paired_by"] = "sex, site, ciliated fraction"
    say(f"Pairing: {len(Mt)} methylation samples, {len(Rt)} RNA libraries. One-to-one matches on sex, site and ciliated-cell fraction (anchors): {len(anch)}.")
    if a.key:
        key = pd.read_csv(os.path.expanduser(a.key), dtype=str); P = key.merge(Mt, on="meth_id").merge(Rt[["expr_id", "subject"]], left_on="lib_id", right_on="expr_id")
        P["paired_by"] = "key file"; say(f"Pairing from the key file: {len(P)} pairs."); say()
        G, gid = load_expr(f_expr, P.expr_id.values, counts=True); Mx, cid = load_meth(f_meth, P.meth_id.values)
    elif a.anchors_only:
        P = anch; say("Anchors only (--anchors-only). PROVISIONAL pairing."); say()
        G, gid = load_expr(f_expr, P.expr_id.values, counts=True); Mx, cid = load_meth(f_meth, P.meth_id.values)
    else:
        say(); Gall, gid = load_expr(f_expr, Rt.expr_id.values, counts=True); Mall, cid = load_meth(f_meth, Mt.meth_id.values)
        Qm, _, _ = design(Mt.sex.values, np.full(len(Mt), 11.0), Mt.site.values); Qe, _, _ = design(Rt.sex.values, np.full(len(Rt), 11.0), Rt.site.values)
        KM = max(ID_KS); MR, pcm, _ = residualize(Mall, Qm, KM); GR, pce, _ = residualize(Gall, Qe, KM)
        GBk = {k: remove(GR, pce[:, :k]) for k in ID_KS}       # components removed: identity, not cell mix, should carry the score
        mi = {m: i for i, m in enumerate(Mt.meth_id.values)}; ei = {e: i for i, e in enumerate(Rt.expr_id.values)}
        am, ae = np.array([mi[m] for m in anch.meth_id]), np.array([ei[e] for e in anch.expr_id]); na = len(anch)
        def greedy(ci, gi):                               # in the order given: one pair per CpG, at most two per gene
            seen_c, per_g, pick = set(), {}, []
            for j in range(len(ci)):
                if ci[j] in seen_c or per_g.get(gi[j], 0) >= 2: continue
                seen_c.add(ci[j]); per_g[gi[j]] = per_g.get(gi[j], 0) + 1; pick.append(j)
                if len(pick) >= ID_MAX: break
            return np.array(pick, dtype=int)
        def choose(tr, k):                                # strong cis pairs on the training anchors
            ci, gi, _, (r,) = cis_scan(lambda rows: [zrow(remove(MR, pcm[:, :k], rows)[:, am[tr]])], [zrow(GBk[k][:, ae[tr]])], cid, gid)
            o = np.argsort(-np.abs(r)); o = o[np.abs(r[o]) >= ID_MINR]; pick = o[greedy(ci[o], gi[o])]; return ci[pick], gi[pick], np.sign(r[pick])
        def from_panel():                                 # component-adjusted pairs kept in another cohort, strongest first
            Pn = pd.read_csv(os.path.expanduser(a.panel)); Pn["target_gene"] = Pn.target_gene.astype(str).str.upper()
            Pn = Pn[Pn.kept_by.isin(["both", "B only"]) & (Pn.r_B != 0)]; Pn = Pn.reindex(Pn.r_B.abs().sort_values(ascending=False).index)
            cx = pd.Series(np.arange(len(cid)), index=cid); gx = pd.Series(np.arange(len(gid)), index=gid)
            ci = Pn.cpg_id.map(cx).values; gi = Pn.target_gene.map(gx).values; ok = ~np.isnan(ci.astype(float)) & ~np.isnan(gi.astype(float))
            ci, gi, sg = ci[ok].astype(int), gi[ok].astype(int), np.sign(Pn.r_B.values[ok]); pick = greedy(ci, gi); return ci[pick], gi[pick], sg[pick]
        def raw(ci, gi, sg, k):                           # methylation samples x libraries
            return (zrow(remove(MR, pcm[:, :k], ci)) * sg[:, None]).T @ zrow(GBk[k][gi])
        def zs(S, both):                                  # z-score along each library first (both), then along each methylation sample
            if both: S = (S - S.mean(axis=0, keepdims=True)) / S.std(axis=0, keepdims=True)
            return (S - S.mean(axis=1, keepdims=True)) / S.std(axis=1, keepdims=True)
        rng = np.random.default_rng(1); fold = rng.permutation(na) % ID_FOLDS; pan = from_panel() if a.panel else None
        if a.panel: say(f"Pairs from the other cohort ({os.path.basename(a.panel)}) present here: {len(pan[0]):,}.")
        res = []                                          # one entry per setting: the anchors' best library, its z, the z of their own library
        for k in ID_KS:
            used = []
            for f in range(ID_FOLDS):
                ci, gi, sg = choose(np.where(fold != f)[0], k); used.append(len(ci))
                if len(ci) < 50: continue
                S = raw(ci, gi, sg, k); te = np.where(fold == f)[0]
                for both in (False, True):
                    Z = zs(S, both); r_ = next((x for x in res if x["k"] == k and x["src"] == "anchors" and x["both"] == both), None)
                    if r_ is None: r_ = dict(k=k, src="anchors", both=both, top=np.full(na, -1), ztop=np.zeros(na), ztrue=np.zeros(na), npairs=0); res.append(r_)
                    r_["top"][te] = Z[am[te]].argmax(axis=1); r_["ztop"][te] = Z[am[te]].max(axis=1); r_["ztrue"][te] = Z[am[te], ae[te]]
            for x in res:
                if x["k"] == k and x["src"] == "anchors": x["npairs"] = f"{min(used):,}-{max(used):,}"
            if pan is not None and len(pan[0]) >= 50:
                S = raw(*pan, k)
                for both in (False, True):
                    Z = zs(S, both); res.append(dict(k=k, src="other cohort", both=both, top=Z[am].argmax(axis=1), ztop=Z[am].max(axis=1), ztrue=Z[am, ae], npairs=f"{len(pan[0]):,}"))
        say(); say(f"Check of the anchors by the data ({na} anchors, {len(Rt)} libraries; pairs chosen on the anchors are tested out of fold, {ID_FOLDS} folds):"); say()
        say("| components removed | pairs from | pairs | z-score | recall | accepted (z >= 4) | of which correct | precision | z of the own library, median (5th percentile) |"); say("|---|---|---|---|---|---|---|---|---|")
        for x in res:
            x["hit"] = x["top"] == ae; x["acc"] = x["ztop"] >= ID_Z; x["recall"] = float(x["hit"].mean()); x["nacc"] = int(x["acc"].sum()); x["ok"] = int((x["hit"] & x["acc"]).sum())
            x["prec"] = x["ok"] / x["nacc"] if x["nacc"] else float("nan")
            say(f"| {x['k']} | {x['src']} | {x['npairs']} | {'sample and library' if x['both'] else 'sample'} | {x['recall']:.3f} | {x['nacc']} | {x['ok']} | {x['prec']:.3f} | {np.median(x['ztrue']):.1f} ({np.percentile(x['ztrue'], 5):.1f}) |")
        good = [x for x in res if (x["nacc"] >= ID_MINACC and x["prec"] >= ID_PREC) or x["recall"] >= ID_TRUST]
        P = anch.copy(); say()
        if good:
            b = max(good, key=lambda x: (x["ok"], x["recall"]))
            say(f"Setting used: {b['k']} components removed, pairs from {b['src']}, z-score along the {'sample and the library' if b['both'] else 'sample'} "
                f"(recall {b['recall']:.3f}, precision {b['prec']:.3f} on {b['nacc']} accepted anchors). It was picked among {len(res)} settings on these same anchors, so its figures are slightly favourable.")
            contra = ~b["hit"] & b["acc"]; P = anch[~contra].copy()
            ci, gi, sg = pan if b["src"] == "other cohort" else choose(np.arange(na), b["k"]); Z = zs(raw(ci, gi, sg, b["k"]), b["both"])
            free_e = np.array([e not in set(P.expr_id) for e in Rt.expr_id.values]); cands = cand.groupby("meth_id").expr_id.apply(set).to_dict(); new = []; chance = 0.0
            for m in Mt.meth_id.values:
                if m in set(P.meth_id): continue
                zr = np.where(free_e, Z[mi[m]], -np.inf); j = int(zr.argmax()); e = Rt.expr_id.values[j]
                if zr[j] >= ID_Z and e in cands.get(m, set()): new.append((zr[j], m, e, sum(free_e[ei[c]] for c in cands[m]) / free_e.sum()))
            taken, add = set(), []
            for zval, m, e, pc_ in sorted(new, reverse=True):
                if e in taken: continue
                taken.add(e); chance += pc_; r_ = Rt[Rt.expr_id == e].iloc[0]; add.append(dict(meth_id=m, sex=r_.sex, site=r_.site, cil=r_.cil, expr_id=e, subject=r_.subject, paired_by=f"data, z {zval:.1f}"))
            say(f"Anchors kept: {len(P)} of {na} ({int(contra.sum())} contradicted by the data: another library is best with z >= {ID_Z:g}). Added by the data: {len(add)} of {len(Mt) - na} samples without a one-to-one match "
                f"(the best free library of all is one that shares sex, site and ciliated fraction, z >= {ID_Z:g}). If a wrong best library fell at random among the free libraries, "
                f"{chance:.2f} of these additions would be expected by chance.")
            P = pd.concat([P, pd.DataFrame(add)], ignore_index=True)
        else:
            say(f"No setting reaches precision {ID_PREC:g} on {ID_MINACC} accepted anchors or recall {ID_TRUST:g}: the data are not used to add or drop pairs. PROVISIONAL pairing, anchors only.")
        say(); G = Gall[:, [ei[e] for e in P.expr_id]]; Mx = Mall[:, [mi[m] for m in P.meth_id]]; del Mall, MR, Gall, GR, GBk
        gk = G.std(axis=1) > 0; G, gid = G[gk], gid[gk]; ck = Mx.std(axis=1) > 0; Mx, cid = Mx[ck], cid[ck]
    P = P.reset_index(drop=True); P["age"] = 11.0
n = len(P)
if n < 40: sys.exit(f"only {n} paired samples: stopping")
P.to_csv(os.path.join(OUT, f"{TAG}_pairing.csv"), index=False)
Q, q, covn = design(P.sex.values, P.age.values, P.site.values)
say(); say(f"Paired samples n = {n}. Covariates of analysis A: {', '.join(covn)}."); say()

# ---------------------------------------------------------------- residuals, components, cis scan (as in blueprint_eqtm_cis.py)
GA = G - (G @ Q) @ Q.T; Gc = GA - GA.mean(axis=1, keepdims=True); wg, vg = np.linalg.eigh(Gc.T @ Gc); og = np.argsort(wg)[::-1][:K]; pg = vg[:, og]
MA, pm, varm = residualize(Mx, Q); del Mx
say(f"Variance in the first {K} components after the covariates: methylation {np.round(varm, 3).tolist()}, expression {np.round(wg[og] / wg.sum(), 3).tolist()}.")
if "cil" in P and P.cil.notna().all():
    say("Largest |correlation| of a component with the ciliated-cell fraction: methylation "
        f"{max(abs(np.corrcoef(pm[:, k], P.cil.values)[0, 1]) for k in range(K)):.2f}, expression {max(abs(np.corrcoef(pg[:, k], P.cil.values)[0, 1]) for k in range(K)):.2f}.")
say()
ci, gi, dist, (rA, rB) = cis_scan(lambda rows: [zrow(MA[rows].astype(np.float64)), zrow(remove(MA, pm, rows))], [zrow(GA), zrow(GA - (GA @ pg) @ pg.T)], cid, gid)
say(f"Correlations that are not finite numbers: r_A {int((~np.isfinite(rA)).sum()):,}, r_B {int((~np.isfinite(rB)).sum()):,} of {len(rA):,}."); say()
np.savez_compressed(os.path.join(OUT, f"{TAG}_eqtm_all_tested.npz"), cpg=ci.astype(np.int32), gene=gi, dist=dist.astype(np.int32),
                    r_A=rA.astype(np.float32), r_B=rB.astype(np.float32), cpg_ids=cid, gene_ids=gid, n=n, q=q, k=K)
pA, pB = p_from_r(rA, n - 2 - q), p_from_r(rB, n - 2 - q - 2 * K); qq = bh(np.concatenate([pA, pB])); qA, qB = qq[:len(pA)], qq[len(pA):]
keep = (qA < 0.05) | (qB < 0.05); both = (qA < 0.05) & (qB < 0.05)
T = pd.DataFrame({"cpg_id": cid[ci], "target_gene": gid[gi], "direction": np.where(pA <= pB, np.sign(rA), np.sign(rB)).astype(int), "tss_dist": dist,
                  "r_A": np.round(rA, 4), "r_B": np.round(rB, 4), "p_min": np.minimum(pA, pB), "analysis": np.where(pA <= pB, "A", "B")})
T["kept_by"] = np.where(both, "both", np.where(qA < 0.05, "A only", np.where(qB < 0.05, "B only", "")))
Kp = T[keep & (T.direction != 0)].sort_values("p_min").drop_duplicates(["cpg_id", "target_gene"])
Kp.to_csv(os.path.join(OUT, f"{TAG}_eqtm_pooled.csv.gz"), index=False)
say("| pairs tested | kept (5% FDR, A or B) | by A only | by B only | by both (sign conflicts) | negative | CpGs | genes |"); say("|---|---|---|---|---|---|---|---|")
say(f"| {len(T):,} | {len(Kp):,} | {int((keep & ~(qB < 0.05)).sum()):,} | {int((keep & ~(qA < 0.05)).sum()):,} | {int(both.sum()):,} "
    f"({int((np.sign(rA) != np.sign(rB))[both].sum())}) | {float((Kp.direction == -1).mean()) if len(Kp) else float('nan'):.3f} | {Kp.cpg_id.nunique():,} | {Kp.target_gene.nunique():,} |"); say()
say("In a mixed-cell tissue a pair kept by A only may reflect cell composition; read the three classes separately below."); say()
per = Kp.groupby("cpg_id").direction.agg(["size", "nunique"])
say(f"CpGs with one kept gene: {int((per['size'] == 1).sum()):,}; with two or more: {int((per['size'] > 1).sum()):,}, of which {int((per['nunique'] > 1).sum()):,} carry opposite signs between their genes."); say()

# ---------------------------------------------------------------- agreement with the package's measured pairs
fm = os.path.join(REF, "measured_eqtms.csv.gz")
if os.path.exists(fm):
    Me = pd.read_csv(fm); Me["target_gene"] = Me.target_gene.astype(str).str.upper().str.strip(); Me = Me[Me.direction.isin([-1, 1])]
    ref = lambda tis: Me[Me.tissue == tis].drop_duplicates(["cpg_id", "target_gene"])[["cpg_id", "target_gene", "direction"]].rename(columns={"direction": "d_ref"})
    say("Sign agreement of the kept pairs with the package's measured pairs:"); say(); say("| measured tissue | shared pairs | same sign | 95% CI |"); say("|---|---|---|---|")
    for tis in ["nasal_epithelium", "blood", "solid_tissue"]:
        x = Kp.merge(ref(tis), on=["cpg_id", "target_gene"]); k = int((x.direction == x.d_ref).sum()); lo, hi = wil(k, len(x))
        say(f"| {tis} | {len(x):,} | {k / max(len(x), 1):.3f} | [{lo:.3f}, {hi:.3f}] |")
        if tis == "nasal_epithelium":
            for cls in ["both", "A only", "B only"]:
                y = x[x.kept_by == cls]; k2 = int((y.direction == y.d_ref).sum()); lo2, hi2 = wil(k2, len(y))
                say(f"| nasal_epithelium, kept by {cls} | {len(y):,} | {k2 / max(len(y), 1):.3f} | [{lo2:.3f}, {hi2:.3f}] |")
    x = T.merge(ref("nasal_epithelium"), on=["cpg_id", "target_gene"])
    if len(x):
        say(); say(f"All measured nasal pairs that were tested here ({len(x):,}), sign of r_A whatever its p: same sign {float((np.sign(x.r_A) == x.d_ref).mean()):.3f}; "
                   f"sign of r_B: {float((np.sign(x.r_B) == x.d_ref).mean()):.3f}.")
else:
    say("measured_eqtms.csv.gz not found in --ref: agreement with the package's measured pairs not computed.")
say(); say(f"Finished in {time.time() - t0:.0f} s.")
open(os.path.join(OUT, f"{TAG}_eqtm_report.md"), "w").write("\n".join(L) + "\n")
