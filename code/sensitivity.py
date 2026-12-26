# Do the main results depend on the analysis settings? Are homozygous lines wrongly assigned non-family alleles?
# Usage: python sensitivity.py <input folder> <results folder>
import sys, os
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
INP, RES = sys.argv[1:3]
G = pd.read_csv(os.path.join(INP, "cimmyt_genotypes.csv"), dtype={"genotype": str}); X = np.array([[int(c) for c in g] for g in G.genotype], np.int8); X[X == 9] = -1
M = pd.read_csv(os.path.join(INP, "snp_map.csv")); num = G.number.values; pre = np.array(["CK" if p == "CKDHL" else "CZ" for p in G.programme]); ser = np.array([p + str(n)[:2] for p, n in zip(pre, num)])
het = (X == 1).sum(1) / (X >= 0).sum(1); call = (X >= 0).mean(1); clean = np.where((het < .01) & (call > .8))[0]; one = ~M.duplicated(["chr", "bp"]).values
a2, a0 = (X[clean][:, one] == 2).astype(float), (X[clean][:, one] == 0).astype(float); h = a2 + a0; D = (a2 @ a0.T + a0 @ a2.T) / (h @ h.T); D = (D + D.T) / 2; np.fill_diagonal(D, 0); Z = linkage(squareform(D, checks=False), "average")
af = lambda D, a=0, p=0: (np.where(D >= 0, D, 0).sum(0) / 2 + a * p) / np.maximum((D >= 0).sum(0) + a, 1)
pb = np.clip(af(X[clean]), .005, .995); MODES = [("mix", 0), ("mix", .25), ("mix", .5), ("mix", .7), ("mix", .85), ("self", .25), ("self", .5), ("self", .75)]; E = .003
def likelihood(lines, P, Q):   # lines x own family x source, best over modes
    O = np.concatenate([(X[lines] == g).astype(np.float32) for g in range(3)], 1).T; best = np.full((len(lines), len(P), len(Q)), -np.inf, np.float32)
    for k, p in enumerate(P):
        p, q = p[None], Q
        for m, v in MODES:
            t, z, hh = p * q, (1 - p) * (1 - q), p * (1 - q) + (1 - p) * q
            if m == "mix": t, z = t + v * p * (1 - q), z + v * (1 - p) * q
            else: t, z = (1 - v) * t + v * (p + q) / 2, (1 - v) * z + v * (1 - (p + q) / 2)
            L = np.log((1 - E) * np.concatenate([z, (1 - v) * hh, t], 1) + E / 3).astype(np.float32); best[:, k] = np.maximum(best[:, k], (L @ O).T)
    return best
def run(cut=.24, size=8, fix=.97, het_lim=.05, low=.011, high=.05, gap=60, margin=20, snps=None, cache={}):
    key = (cut, size, het_lim); hl = np.where(het > het_lim)[0]
    if key not in cache:
        cl = fcluster(Z, cut, "distance"); vc = pd.Series(cl).value_counts(); fam = [clean[cl == k] for k in vc[vc >= size].index]
        P = np.array([af(X[m], 1, pb) for m in fam]); cache[key] = (fam, likelihood(hl, P, np.vstack([P, pb[None]])))
    fam, LL = cache[key]; fser = [pd.Series(ser[m]).mode()[0] for m in fam]; fpre = [f[:2] for f in fser]
    FX = []
    for m in fam: d = X[m]; t = (d >= 0).sum(0); FX.append(np.where((d == 0).sum(0) >= fix * t, 0, np.where((d == 2).sum(0) >= fix * t, 2, -1)))
    r = []
    for a, i in enumerate(hl):
        near = [k for k in range(len(fam)) if fpre[k] == pre[i] and np.sort(np.abs(num[fam[k]] - num[i]))[2] <= gap]; L = LL[a]
        near = [k for k in near if k in np.unravel_index(L.argmax(), L.shape)]
        if not near: continue
        k = max(near, key=lambda k: L[k].max()); ok = (FX[k] >= 0) & (X[i] >= 0); s = ((X[i] != FX[k]) & ok).sum() / ok.sum(); l = L[k].copy(); own, bg = l[k], l[-1]; l[k] = l[-1] = -np.inf; o = np.argsort(-l)
        r.append((k, s, o[0], min(l[o[0]] - max(own, bg), l[o[0]] - l[o[1]])))
    r = pd.DataFrame(r, columns=["own", "share", "source", "support"]); out = r.share > high; t = r[out & (r.support > margin)].drop_duplicates(["own", "source"])
    same = np.mean([fser[a] == fser[b] for a, b in zip(t.own, t.source)]); w = np.array([len(m) for m in fam]); ex = np.mean([sum(w[j] for j in range(len(fam)) if j != a and fser[j] == fser[a]) / (w.sum() - w[a]) for a in t.own])
    return dict(heterozygous_lines=len(hl), families=len(fam), tested=len(r), non_family_share=out.mean(), family_only=(r.share <= low).mean(), pairs=len(t), pairs_same_series=same, expected_same_series=ex)
grid = [("Main setting", {})] + [(f"Family distance limit {c}", dict(cut=c)) for c in (.18, .21, .27, .30)] + [(f"Smallest family {s} lines", dict(size=s)) for s in (5, 12, 20)] + [(f"SNP fixed at {f:.0%}", dict(fix=f)) for f in (.90, .95, .99, 1.)] \
    + [(f"Heterozygosity limit {h:.1%}", dict(het_lim=h)) for h in (.03, .075, .10)] + [(f"Non-family limit {h:.0%}", dict(high=h)) for h in (.03, .04, .07, .10)] + [(f"Line number window {g}", dict(gap=g)) for g in (30, 120, 250)] + [(f"Support above {m}", dict(margin=m)) for m in (10, 40)]
T = pd.DataFrame([dict(setting=n, **run(**k)) for n, k in grid]); T.round(4).to_csv(os.path.join(RES, "sensitivity.csv"), index=False); print(T.round(3).to_string(index=False))

# lines at 1 to 5% heterozygosity, tested in the same way
fam, _ = run.__defaults__[-1][(.24, 8, .05)]; FX = []
for m in fam: d = X[m]; t = (d >= 0).sum(0); FX.append(np.where((d == 0).sum(0) >= .97 * t, 0, np.where((d == 2).sum(0) >= .97 * t, 2, -1)))
mid = np.where((het >= .01) & (call > .8))[0]; P = np.array([af(X[m], 1, pb) for m in fam]); LL = likelihood(mid, P, np.vstack([P, pb[None]])); Y = []
for a, i in enumerate(mid):
    near = [k for k in range(len(fam)) if pre[fam[k][0]] == pre[i] and np.sort(np.abs(num[fam[k]] - num[i]))[2] <= 60]
    if het[i] > .05: near = [k for k in near if k in np.unravel_index(LL[a].argmax(), LL[a].shape)]
    if near: k = max(near, key=lambda k: LL[a, k].max()); ok = (FX[k] >= 0) & (X[i] >= 0); Y.append((G.line[i], het[i], ((X[i] != FX[k]) & ok).sum() / ok.sum()))

# homozygous lines as negative controls, each compared with its family after the line is left out
cl = fcluster(Z, .24, "distance"); vc = pd.Series(cl).value_counts(); fam = [clean[cl == k] for k in vc[vc >= 8].index]; s = []
for m in fam:
    d = X[m]; n0, n2, t = (d == 0).sum(0), (d == 2).sum(0), (d >= 0).sum(0)
    for j, i in enumerate(m): x = d[j]; c0, c2, ct = n0 - (x == 0), n2 - (x == 2), t - (x >= 0); fx = np.where(c0 >= .97 * ct, 0, np.where(c2 >= .97 * ct, 2, -1)); ok = (fx >= 0) & (x >= 0); s.append(((x != fx) & ok).sum() / ok.sum()); Y.append((G.line[i], het[i], s[-1]))
s = np.array(s); N = pd.DataFrame([("Homozygous lines tested", len(s)), ("Median share of non-family alleles", np.median(s)), ("95th percentile", np.quantile(s, .95)), ("Lines above 1.1%", (s > .011).mean()), ("Lines above 5%", (s > .05).mean()), ("Lines above 5%, number", (s > .05).sum())], columns=["measure", "value"])
# repeatability from near-identical lines
i, j = np.where(np.triu(D < .01, 1)); m = [(X[clean[a]] != X[clean[b]])[(X[clean[a]] >= 0) & (X[clean[b]] >= 0)].mean() for a, b in zip(i, j)]; N.loc[len(N)] = ("Mean difference between calls of near-identical lines", np.mean(m)); N.loc[len(N)] = ("Largest difference", np.max(m))
N.round(5).to_csv(os.path.join(RES, "negative_controls.csv"), index=False); print(N.to_string(index=False))

Y = pd.DataFrame(Y, columns=["line", "heterozygosity", "share_non_family"]); Y["class"] = pd.cut(100 * Y.heterozygosity, [-1, 1, 3, 5, 10, 20, 100], labels=["0-1", "1-3", "3-5", "5-10", "10-20", ">20"]); Y.round(4).to_csv(os.path.join(RES, "non_family_share_by_heterozygosity.csv"), index=False)
print(Y.assign(high=Y.share_non_family > .011).groupby("class", observed=True).high.agg(["size", "sum", "mean"]))
