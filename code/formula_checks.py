# Gene diversity of the four sets, error of the family test with both parents left out, and a check of the equations in the article
# Usage: python formula_checks.py <input folder> <results folder>
import sys, os
import numpy as np, pandas as pd
INP, RES = sys.argv[1:3]; rng = np.random.default_rng(2028)
def geno(f, s=None): d = pd.read_csv(os.path.join(INP, f), dtype={"genotype": str}); d = d if s is None else d[d.set == s]; x = np.array([[int(c) for c in g] for g in d.genotype], np.int8); x[x == 9] = -1; return d, x
G, X = geno("cimmyt_genotypes.csv"); _, Y = geno("wacci_genotypes.csv"); _, Z = geno("iita_genotypes.csv"); _, L = geno("four_set_sample.csv", "Landraces")
row = {l: i for i, l in enumerate(G.line)}; fam = {f: np.where(G.family.values == f)[0] for f in G.family.dropna().unique()}
# Eq. 2, Nei and Chesser (1983)
r = []
for n, D in (("CIMMYT DH", X), ("WACCI DH", Y), ("IITA inbred", Z), ("Landraces", L)):
    c = (D >= 0).sum(0); p = np.where(D >= 0, D, 0).sum(0) / 2 / c; ho = (D == 1).sum(0) / c; he = (c / (c - 1) * (2 * p * (1 - p) - ho / (2 * c))).mean(); r.append((n, len(D), (np.minimum(p, 1 - p) >= .01).mean(), he, ho.mean(), 1 - ho.mean() / he))
V = pd.DataFrame(r, columns=["", "n", "polymorphic", "He", "Ho", "F"]).round(4); print(V.to_string(index=False)); V.to_csv(os.path.join(RES, "diversity.csv"), index=False)
# Eq. 4 for the tested lines
def fixed(r): d = X[r]; t = (d >= 0).sum(0); return np.where((d == 0).sum(0) >= .97 * t, 0, np.where((d == 2).sum(0) >= .97 * t, 2, -1))
FX = {f: fixed(r) for f, r in fam.items()}; S = pd.read_csv(os.path.join(RES, "cimmyt_line_sources.csv"))
def share(x, f): k = (f >= 0) & (x >= 0); return ((x != f) & k).sum() / k.sum()
new = [share(X[row[l]], FX[f]) if isinstance(f, str) else np.nan for l, f in zip(S.line, S.family)]; print("largest change in the share of non-family alleles", np.nanmax(np.abs(new - S.share_non_family))); S["share_non_family"] = np.round(new, 4)
# Eqs. 5 to 7, support of the identified source above the own family, the mean allele frequencies and the next family
hz = (X == 1).sum(1) / (X >= 0).sum(1); hom = X[(hz < .01) & ((X >= 0).mean(1) > .8)]; af = lambda D: np.where(D >= 0, D, 0).sum(0) / 2 / (D >= 0).sum(0); pb = af(hom).clip(.005, .995)
FR = {f: (np.where(X[m] >= 0, X[m], 0).sum(0) / 2 + pb) / ((X[m] >= 0).sum(0) + 1) for f, m in fam.items()}
def loglik(x, p, q, e=.003):
    b = -np.inf; one = p * (1 - q) + (1 - p) * q
    for v in (0, .25, .5, .7, .85): b = max(b, np.log((1 - e) * np.choose(x.clip(0), [(1 - p) * (1 - q) + v * (1 - p) * q, (1 - v) * one, p * q + v * p * (1 - q)]) + e / 3)[x >= 0].sum())
    for v in (.25, .5, .75): b = max(b, np.log((1 - e) * np.choose(x.clip(0), [(1 - v) * (1 - p) * (1 - q) + v * (1 - (p + q) / 2), (1 - v) * one, (1 - v) * p * q + v * (p + q) / 2]) + e / 3)[x >= 0].sum())
    return b
for i in S.index[S.donor_family.notna()]:
    x, p = X[row[S.line[i]]], FR[S.family[i]]; l = {f: loglik(x, p, q) for f, q in FR.items()}; o = max(l.pop(S.family[i]), loglik(x, p, pb)); t = sorted(l, key=l.get)[::-1]; assert t[0] == S.donor_family[i]
    S.loc[i, "support_log_likelihood"] = round(min(l[t[0]] - o, l[t[0]] - l[t[1]]), 1)
print("lowest support", S.support_log_likelihood.min()); S.to_csv(os.path.join(RES, "cimmyt_line_sources.csv"), index=False)
# within-family crosses with both parents left out of the family, families in the proportions of the tested lines
w = S.family.value_counts(); r = []
for f in rng.choice(w.index, 20000, p=w.values / w.sum()):
    i, j = rng.choice(fam[f], 2, replace=False); a, b = X[i], X[j]; x = np.where((a < 0) | (b < 0), -1, np.where(a == b, a, 1)); r.append(share(x, fixed(np.setdiff1d(fam[f], [i, j]))))
r = np.array(r); C = pd.read_csv(os.path.join(RES, "robustness_checks.csv")); C = C[~C.check.str.startswith("Within-family cross, parents left out")]; C.loc[len(C) + 100] = ("Within-family cross, parents left out: above the 5% limit", len(r), round((r > .05).mean(), 5)); C.to_csv(os.path.join(RES, "robustness_checks.csv"), index=False); print(C.tail(1).to_string())
