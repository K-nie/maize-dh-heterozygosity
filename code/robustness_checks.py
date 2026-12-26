# Confidence interval, weighting, limits and choices behind the main results
# Usage: python robustness_checks.py <input folder> <results folder>
import sys, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
INP, RES = sys.argv[1:3]; rng = np.random.default_rng(2026)
G = pd.read_csv(os.path.join(INP, "cimmyt_genotypes.csv"), dtype={"genotype": str}); X = np.array([[int(c) for c in g] for g in G.genotype], np.int8); X[X == 9] = -1
S = pd.read_csv(os.path.join(RES, "cimmyt_line_sources.csv")); num = dict(zip(G.line, G.number)); out = []
add = lambda c, n, v, u="": out.append((c, n, v, u))
ser = lambda l: ("CK" if l.startswith("CK") else "CZ") + str(num[l])[:2]
fam = {f: np.where(G.family.values == f)[0] for f in G.family.dropna().unique()}; mid = {f: np.median(G.number.values[r]) for f, r in fam.items()}
fs = {f: pd.Series([ser(l) for l in G.line.values[r]]).mode()[0] for f, r in fam.items()}
T = S[S.source != "too few sister lines"].copy(); T["o"] = T.source.str.startswith("non-family"); U = S[S.source == "too few sister lines"]; h = "heterozygosity"

# share of lines with non-family alleles
add("Non-family alleles, all tested lines", len(T), T.o.mean())
g = [d.o.values for _, d in T.groupby("family")]; b = [np.concatenate([g[i] for i in rng.integers(len(g), size=len(g))]).mean() for _ in range(10000)]
add("95% interval, lines resampled by family, lower", len(T), np.quantile(b, .025)); add("95% interval, lines resampled by family, upper", len(T), np.quantile(b, .975))
for k in (.075, .1, .15, .2): d = T[T[h] > k]; add(f"Lines above {100*k:g}% heterozygosity", len(d), d.o.mean())
q = np.r_[0, np.quantile(S[h], [.2, .4, .6, .8]), 1]; w = pd.cut(S[h], q).value_counts(normalize=True); m = T.groupby(pd.cut(T[h], q), observed=False).o.mean(); add("Weighted to the heterozygosity of all 421 lines", len(S), (w * m).sum())
add("Lowest possible share", len(S), T.o.sum() / len(S)); add("Highest possible share", len(S), (T.o.sum() + (T.source == "unclear").sum() + len(U)) / len(S))
add("Median heterozygosity, tested lines", len(T), T[h].median()); add("Median heterozygosity, lines not tested", len(U), U[h].median()); add("Mann-Whitney p, tested against not tested", len(S), mannwhitneyu(T[h], U[h]).pvalue)
T["s"] = [ser(l) for l in T.line]; T["c"] = np.where(T.o, "outside", np.where(T.source == "unclear", "unclear", "own"))
def x2(c): t = pd.crosstab(T.s.values, c).values; e = t.sum(1, keepdims=True) * t.sum(0) / t.sum(); return ((t - e) ** 2 / e).sum()
ob = x2(T.c.values); add("Origin differs among series, permutation p", len(T), (1 + sum(x2(rng.permutation(T.c.values)) >= ob for _ in range(5000))) / 5001)

# source family in the same series
P = S[S.source.str.endswith("family identified")][["family", "donor_family"]].drop_duplicates().reset_index(drop=True); P["same"] = [fs[a] == fs[b] for a, b in zip(P.family, P.donor_family)]
def null(P, n=10000):
    a, v = P.family.values, []
    while len(v) < n: p = rng.permutation(P.donor_family.values); ok = p != a; v.append(np.mean([fs[i] == fs[j] for i, j in zip(a[ok], p[ok])]))
    return np.array(v)
v = null(P); add("Pairs in the same series", len(P), P.same.mean()); add("Expected by chance", len(P), v.mean()); add("Permutation p", len(P), (1 + (v >= P.same.mean()).sum()) / 10001)
for k, c in (("own family", "family"), ("source family", "donor_family")): add(f"One pair for each {k}", P[c].nunique(), P.groupby(c).same.mean().mean())
for s in sorted(set(fs.values())):
    d = P[P.family.map(fs) != s]; add(f"Without series {s}", len(d), d.same.mean()) if len(d) < len(P) else None
R, E = [], []   # closeness in line number among families of the same series
for a, b in P[P.same].values[:, :2]:
    c = [f for f in fam if fs[f] == fs[a] and f != a]
    if len(c) > 1: d = np.array([abs(mid[f] - mid[a]) for f in c]); R.append((d < abs(mid[b] - mid[a])).mean() + .5 * (d == abs(mid[b] - mid[a])).mean()); E.append([(d < y).mean() + .5 * (d == y).mean() for y in d])
nl = np.array([np.mean([rng.choice(e) for e in E]) for _ in range(10000)]); add("Mean rank of the source family by line number (0 closest, 1 farthest)", len(R), np.mean(R)); add("Permutation p, closeness", len(R), (1 + (nl <= np.mean(R)).sum()) / 10001)
fr = {f: np.where(X[r] >= 0, X[r], 0).sum(0) / 2 / np.maximum((X[r] >= 0).sum(0), 1) for f, r in fam.items()}; dist = lambda a, b: np.mean(fr[a] * (1 - fr[b]) + fr[b] * (1 - fr[a]))
add("Mean distance, own and source family", len(P), np.mean([dist(a, b) for a, b in P.values[:, :2]])); F = list(fam); add("Mean distance, all family pairs", len(F) * (len(F) - 1) // 2, np.mean([dist(F[i], F[j]) for i in range(len(F)) for j in range(i)]))

# error of the 5% limit in simulated crosses
def fixed(r): d = X[r]; t = (d >= 0).sum(0); return np.where((d == 0).sum(0) >= .97 * t, 0, np.where((d == 2).sum(0) >= .97 * t, 2, -1))
FX = {f: fixed(r) for f, r in fam.items()}; M = pd.read_csv(os.path.join(INP, "snp_map.csv")); order = np.lexsort((M.bp, M.chr)); hap = lambda i: np.where(X[i] == 1, rng.integers(0, 2, X.shape[1]), X[i] == 2).astype(np.int8)
def gam(a, b):
    g = np.empty(len(a), np.int8)
    for c in range(1, 11): ix = order[M.chr.values[order] == c]; r = .5 * (1 - np.exp(-2 * np.diff(M.cM.values[ix]).clip(0) / 100)); p = np.cumsum(np.r_[rng.random() < .5, rng.random(len(r)) < r]) % 2; g[ix] = np.where(p == 0, a[ix], b[ix])
    return g
hom = np.where((G.heterozygosity < .01) & ((X >= 0).mean(1) > .8))[0]; res = {k: [] for k in ("Within-family cross", "Cross with a line of another family", "The same after one selfing")}
for _ in range(1000):
    f = rng.choice(F); i = rng.choice(fam[f]); j = rng.choice(fam[f]); k = rng.choice(hom)
    while G.family[k] == f: k = rng.choice(hom)
    a, b, c = hap(i), hap(j), hap(k); s = gam(a, c), gam(a, c)
    for n, y, z in zip(res, (a + b, a + c, s[0] + s[1]), (j, k, k)): ok = (FX[f] >= 0) & (X[i] >= 0) & (X[z] >= 0); res[n].append((y != FX[f])[ok].mean() > .05)
for n, v in res.items(): add(f"{n}: above the 5% limit", len(v), np.mean(v))
D = pd.DataFrame(out, columns=["check", "n", "value", "note"]).drop(columns="note"); D.round(5).to_csv(os.path.join(RES, "robustness_checks.csv"), index=False); print(D.round(4).to_string(index=False))
