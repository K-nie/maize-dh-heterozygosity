# Source of heterozygosity in tropical maize doubled haploid lines
# Rebuilds the main results from the raw genotype files.
# Usage: python rebuild_from_raw.py <data folder> <output folder> [all_snps] [no_pair_check] [drop_het_snps]
import sys, os, re, json
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.stats import chi2
DATA, OUT = sys.argv[1:3]; OPT = set(sys.argv[3:])
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261226)
res = {}

# ---- 1. read raw files -----------------------------------------------------
def dose(gt):
    a = re.split(r"[/|]", gt.split(":")[0])
    return -1 if "." in a else int(a[0] != "0") + int(a[1] != "0")
rows, names = [], None
with open(os.path.join(DATA, "cimmyt_genotypes.vcf")) as f:
    for l in f:
        if l.startswith("##"): continue
        p = l.rstrip("\n").split("\t")
        if l.startswith("#"): names = p[9:]; continue
        rows.append((p[2], p[0], int(p[1]), p[3], p[4], [dose(x) for x in p[9:]]))
vid = [r[0] for r in rows]
C = np.array([r[5] for r in rows], np.int8).T
ids = np.array(names)
info = pd.DataFrame([r[:5] for r in rows], columns=["snp", "chr", "bp", "ref", "alt"]).set_index("snp")
hm = pd.read_csv(os.path.join(DATA, "iita_hapmap.csv"), low_memory=False).set_index("rs#")
lr = pd.read_csv(os.path.join(DATA, "landrace_genotypes.csv"), low_memory=False)
g = pd.read_excel(os.path.join(DATA, "wacci_genotypes.xlsx"), header=None)
w = g.iloc[7:]; wn = g.iloc[6, 22:].astype(str).values; keepw = wn != "nan"
W0 = w.iloc[:, 22:].apply(pd.to_numeric, errors="coerce").values[:, keepw]; wn = wn[keepw]
wsn = w[0].astype(str).values
bad = {"ZmDArTAG000325", "ZmDArTAG001080", "ZmDArTAG000555", "ZmDArTAG000643", "ZmDArTAG000830"}
snps = [s for s in vid if s in set(hm.index) and s in set(lr.columns) and s in set(wsn) and s not in bad]
lcall = {s: np.mean([len(x) == 3 and set(x) <= set("ACGT:") for x in lr[s].astype(str)]) for s in snps}
icall = {s: np.mean([len(x) == 2 and set(x) <= set("ACGT") for x in v]) for s, v in zip(snps, hm.loc[snps, hm.columns[10:]].astype(str).values)}
wpos = {s: i for i, s in enumerate(wsn)}; vpos = {s: i for i, s in enumerate(vid)}
if "all_snps" not in OPT:   # call rate of at least 80% in every data set
    snps = [s for s in snps if min(lcall[s], icall[s], np.isin(W0[wpos[s]], (0, 1, 2)).mean(), (C[:, vpos[s]] >= 0).mean()) >= .8]
if "drop_het_snps" in OPT:   # leave out SNPs called heterozygous in more than 2% of homozygous lines
    X = C[:, [vpos[s] for s in snps]]; c0 = X[(X == 1).mean(1) < .01]; r0 = (c0 == 1).sum(0) / np.maximum((c0 >= 0).sum(0), 1)
    snps = [s for s, r in zip(snps, r0) if r <= .02]
C = C[:, [vpos[s] for s in snps]]
res["snps_shared"] = len(snps)
def het(D): return (D == 1).sum(1) / np.maximum((D >= 0).sum(1), 1)
WD = np.full(W0.shape, -1, np.int8); WD[W0 == 0] = 0; WD[W0 == 1] = 2; WD[W0 == 2] = 1
pos = {s: i for i, s in enumerate(wsn)}
WD = WD[[pos[s] for s in snps]].T
Ilet = hm.loc[snps, hm.columns[10:]].astype(str).values.T
Ihet = np.array([np.mean([x[0] != x[1] for x in r if len(x) == 2 and set(x) <= set("ACGT")]) for r in Ilet])
hc, hw = het(C), het(WD)
res.update(cimmyt_n=len(ids), cimmyt_over5=int((hc > .05).sum()), wacci_n=len(wn), wacci_over5=int((hw > .05).sum()),
           iita_n=len(Ihet), iita_over5=int((Ihet > .05).sum()))

# ---- 2. families from homozygous lines, by markers only ---------------------------
pre = np.array([re.match(r"[A-Z]+", x).group() for x in ids]); num = np.array([int(re.sub(r"\D", "", x)) for x in ids])
ser = np.array([("CK" if p == "CKDHL" else "CZ") + str(n)[:2] for p, n in zip(pre, num)])
call = (C >= 0).mean(1); clean = np.where((hc < .01) & (call > .8))[0]
one = ~info.loc[snps].duplicated(["chr", "bp"], keep="first").values   # one SNP for each position when families are formed
a2, a0 = (C[clean][:, one] == 2).astype(float), (C[clean][:, one] == 0).astype(float); h = a2 + a0
D = (a2 @ a0.T + a0 @ a2.T) / (h @ h.T); D = (D + D.T) / 2; np.fill_diagonal(D, 0)
cl = fcluster(linkage(squareform(D, checks=False), "average"), .24, "distance")
vc = pd.Series(cl).value_counts(); fam = [clean[cl == k] for k in vc[vc >= 8].index]
res["families"] = len(fam); res["lines_in_families"] = int(sum(map(len, fam)))
fser = [pd.Series(ser[m]).mode()[0] for m in fam]; fpre = [pd.Series(pre[m]).mode()[0] for m in fam]

# ---- 3. allele frequencies and fixed SNPs ------------------------------------
def af(D, a=0, pb=0):
    ok = D >= 0; return (np.where(ok, D, 0).sum(0) / 2 + a * pb) / np.maximum(ok.sum(0) + a, 1)
pb = np.clip(af(C[clean]), .005, .995)
P = np.array([af(C[m], 1, pb) for m in fam])
def fixed(m):
    d = C[m]; n0, n2 = (d == 0).sum(0), (d == 2).sum(0); t = (d >= 0).sum(0)
    return np.where(n0 >= .97 * t, 0, np.where(n2 >= .97 * t, 2, -1))
FX = [fixed(m) for m in fam]
def nonfam(x, fx): ok = (fx >= 0) & (x >= 0); return ((x != fx) & ok).sum() / ok.sum()

# ---- 4. genotype likelihood: own-family gamete and a gamete from another source ------
def loglik(x, p, q, mode, v, e=.003):
    het_ = p * (1 - q) + (1 - p) * q; two = p * q; zero = (1 - p) * (1 - q)
    if mode == "mix": two = two + v * p * (1 - q); zero = zero + v * (1 - p) * q; het_ = (1 - v) * het_
    else: two = (1 - v) * two + v * (p + q) / 2; zero = (1 - v) * zero + v * (1 - (p + q) / 2); het_ = (1 - v) * het_
    L = np.where(x == 0, zero, np.where(x == 1, het_, two)); L = (1 - e) * L + e / 3
    return (np.log(L) * (x >= 0)).sum(-1)
MODES = [("mix", 0), ("mix", .25), ("mix", .5), ("mix", .7), ("mix", .85), ("self", .25), ("self", .5), ("self", .75)]
def best(x, p, Q): return np.max([loglik(x, p, Q, m, v) for m, v in MODES], 0)
Q = np.vstack([P, pb[None]])
out = []
for i in np.where(hc > .05)[0]:
    near = [k for k in range(len(fam)) if fpre[k] == pre[i] and np.sort(np.abs(num[fam[k]] - num[i]))[2] <= 60]
    if not near: continue
    LL = {k: best(C[i], P[k], Q) for k in range(len(fam))}
    if "no_pair_check" not in OPT:   # the best pair of sources over all families must include a nearby family
        top = max(((LL[k].max(), k, int(np.argmax(LL[k]))) for k in LL))
        near = [k for k in near if k in top[1:]]
        if not near: continue
    k = max(near, key=lambda k: LL[k].max()); L = LL[k].copy(); own = L[k]; bg = L[-1]; L[k] = L[-1] = -np.inf
    s = np.argsort(-L); d = s[0]
    out.append((ids[i], hc[i], k, nonfam(C[i], FX[k]), d, L[d] - max(own, bg), L[d] - L[s[1]]))
T = pd.DataFrame(out, columns=["line", "het", "own", "nonfam", "donor", "gain", "margin"])
o = T[T.nonfam > .05]; tr = o[(o.gain > 20) & (o.margin > 20)]
res.update(testable=len(T), own_only=int((T.nonfam <= .011).sum()), unclear=int(((T.nonfam > .011) & (T.nonfam <= .05)).sum()), outside=len(o), traced_likelihood=len(tr))

# ---- 5. same-series test on unique family pairs ------------------------------
ev = tr.drop_duplicates(["own", "donor"]); a, b = ev.own.values, ev.donor.values; S = np.array(fser)
obs = np.mean(S[a] == S[b]); null = []
while len(null) < 10000:
    q = rng.permutation(b); ok = q != a; null.append(np.mean(S[a[ok]] == S[q[ok]]))
res.update(pairs=len(ev), same_series=round(float(obs), 3), same_series_null=round(float(np.mean(null)), 3), same_series_p=(int(np.sum(np.array(null) >= obs)) + 1) / 10001)

# ---- 6. batches of 25 lines in number order ------------------------------------
B = pd.DataFrame(dict(s=ser, n=num, y=(hc > .05).astype(int))).sort_values(["s", "n"]); B["b"] = B.groupby("s").cumcount() // 25
v = lambda y: B.assign(y=y).groupby(["s", "b"]).y.mean().var(); ob = v(B.y.values); gs = [np.where(B.s.values == x)[0] for x in B.s.unique()]; nl = []
for _ in range(1000):
    y = B.y.values.copy()
    for j in gs: y[j] = rng.permutation(y[j])
    nl.append(v(y))
res.update(batch_p=(int(np.sum(np.array(nl) >= ob)) + 1) / 1001, rate_by_series={k: round(100 * x, 1) for k, x in B.groupby("s").y.mean().items()})

# ---- 7. excess non-family alleles by heterozygosity class ----------------------
r = []
for k, m in enumerate(fam):
    for i in m: r.append((hc[i], nonfam(C[i], fixed(np.setdiff1d(m, [i])))))
for i in np.where((hc >= .01) & (hc <= .05) & (call > .8))[0]:
    near = [k for k in range(len(fam)) if fpre[k] == pre[i] and np.sort(np.abs(num[fam[k]] - num[i]))[2] <= 60]
    if near: k = max(near, key=lambda k: best(C[i], P[k], Q).max()); r.append((hc[i], nonfam(C[i], FX[k])))
r += list(zip(T.het, T.nonfam)); r = pd.DataFrame(r, columns=["het", "nf"]); r["c"] = pd.cut(r.het, [-1, .01, .03, .05, .1, .2, 1], labels=["0-1", "1-3", "3-5", "5-10", "10-20", ">20"])
res["excess_by_class"] = {str(k): [int(len(x)), round(100 * float((x > .011).mean()), 1)] for k, x in r.groupby("c", observed=True).nf}
T.assign(own=[f"{fser[k]}_{int(np.median(num[fam[k]]))}" for k in T.own], donor=[f"{fser[k]}_{int(np.median(num[fam[k]]))}" for k in T.donor], traced=T.index.isin(tr.index)).round(4).to_csv(os.path.join(OUT, "rebuild_lines.csv"), index=False)
json.dump(res, open(os.path.join(OUT, "rebuild_summary.json"), "w"), indent=1); print(json.dumps(res, indent=1))
