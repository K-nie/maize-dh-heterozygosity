# Which germplasm set do the non-family alleles match? Which WACCI lines carry alleles absent from their variety?
# Also lists near-identical lines.
# Usage: python gene_pool_and_wacci.py <input folder> <results folder>
import sys, os
import numpy as np, pandas as pd
INP, RES = sys.argv[1:3]; rng = np.random.default_rng(2026)
def read(f, **k): return pd.read_csv(os.path.join(INP, f), dtype={"genotype": str}, **k)
def geno(d): x = np.array([[int(c) for c in g] for g in d.genotype], np.int8); x[x == 9] = -1; return x
G = read("cimmyt_genotypes.csv"); X = geno(G); W = read("wacci_genotypes.csv"); Y = geno(W); A = read("four_set_sample.csv"); Z = geno(A)
S = pd.read_csv(os.path.join(RES, "cimmyt_line_sources.csv")).set_index("line"); row = {l: i for i, l in enumerate(G.line)}
clip = lambda p: np.clip(p, .005, .995)
def freq(D, pb): ok = D >= 0; return (np.where(ok, D, 0).sum(0) / 2 + pb) / (ok.sum(0) + 1)
SETS = ["CIMMYT", "WACCI", "IITA", "Landraces"]; af = lambda D: np.where(D >= 0, D, 0).sum(0) / 2 / np.maximum((D >= 0).sum(0), 1); hz = lambda D: (D == 1).sum(1) / (D >= 0).sum(1)
Q = np.array([clip(af(D)) for D in (X[(hz(X) < .01) & ((X >= 0).mean(1) > .8)], Y[hz(Y) < .03], Z[A.set.values == "IITA"], Z[A.set.values == "Landraces"])])
PF = {f: freq(X[G.family.values == f], Q[0]) for f in G.family.dropna().unique()}
def loglik(x, p, q, mode, v, e=.003):
    h = p * (1 - q) + (1 - p) * q; two, zero = p * q, (1 - p) * (1 - q)
    if mode == "mix": two, zero = two + v * p * (1 - q), zero + v * (1 - p) * q
    else: two, zero = (1 - v) * two + v * (p + q) / 2, (1 - v) * zero + v * (1 - (p + q) / 2)
    L = np.where(x == 0, zero, np.where(x == 1, (1 - v) * h, two)); return (np.log((1 - e) * L + e / 3) * (x >= 0)).sum(-1)
MODES = [("mix", 0), ("mix", .25), ("mix", .5), ("mix", .7), ("mix", .85), ("self", .25), ("self", .5), ("self", .75)]
best = lambda x, p, q: np.max([loglik(x, p, q, m, v) for m, v in MODES], 0)

# ---- gene pool of the non-family alleles in CIMMYT lines ------------------------------------------
out = []
for l, s in S[S.source.str.startswith("non-family")].iterrows():
    L = best(X[row[l]], PF[s.family], Q); o = np.argsort(-L); traced = s.source.endswith("family identified")
    out.append((l, SETS[o[0]], round(L[o[0]] - L[o[1]], 1), traced, "CIMMYT" if traced else SETS[o[0]] if L[o[0]] - L[o[1]] > 10 else "Unclear"))
P = pd.DataFrame(out, columns=["line", "best_set", "margin", "source_family_named", "set"]); P.to_csv(os.path.join(RES, "gene_pool_cimmyt.csv"), index=False); print(P.set.value_counts().to_dict())
hap = lambda x, p: np.where((x == 1) | (x < 0), rng.random(len(x)) < p, x == 2).astype(np.int8)
sim = []; fams = S[S.source.str.startswith("non-family")].family.values
for r in range(600):
    k = r % 3; f = fams[rng.integers(len(fams))]; a = X[rng.choice(np.where(G.family.values == f)[0])]; b = Z[rng.choice(np.where(A.set.values == SETS[k])[0])]
    L = best(hap(a, PF[f]) + hap(b, Q[k]), PF[f], Q); o = np.argsort(-L); sim.append((SETS[k], SETS[o[0]] if L[o[0]] - L[o[1]] > 10 else "Unclear"))
T = pd.crosstab(pd.Series([s[0] for s in sim], name="true_set"), pd.Series([s[1] for s in sim], name="called"))
T.to_csv(os.path.join(RES, "gene_pool_simulations.csv")); print(T)

# ---- WACCI lines ----------------------------------------------------------------------------------
wh = (Y == 1).sum(1) / (Y >= 0).sum(1); cl = wh < .03; grp = sorted(W.marker_group.dropna().unique())
PW = {g: freq(Y[cl & (W.marker_group.values == g)], Q[1]) for g in grp}; names = grp + ["CIMMYT", "IITA", "Landraces"]
R = np.array([PW[g] for g in grp] + [Q[0], Q[2], Q[3]]); out = []
# limits from simulated lines: crosses and mixtures within the variety, with both parents left out of the reference, and with another source
rs = np.random.default_rng(2027); bad = np.where(wh > .05)[0]; hp = lambda x, p: np.where((x == 1) | (x < 0), rs.random(len(x)) < p, x == 2).astype(np.int8); mgr = W.marker_group.values; homX = np.where((hz(X) < .01) & ((X >= 0).mean(1) > .8))[0]; ZI = Z[A.set.values == "IITA"]
def support(x, g, own=None): p = PW[g] if own is None else own; o = [best(x, p, PW[h]) for h in grp if h != g] + [best(x, p, q) for q in (Q[0], Q[2], Q[3])]; return max(o) - best(x, p, p)
def simulated(g, inside, n=1500):
    m = np.where(cl & (mgr == g))[0]; r = []
    while len(r) < n:
        i = rs.choice(m)
        if inside: j = rs.choice(m[m != i]); keep, y = np.setdiff1d(m, [i, j]), Y[j]
        else: k = rs.integers(3); keep = np.setdiff1d(m, [i]); y = Y[rs.choice(np.where(cl & (mgr != g))[0])] if k == 0 else X[rs.choice(homX)] if k == 1 else ZI[rs.integers(len(ZI))]
        own = freq(Y[keep], Q[1]); a, b = hp(Y[i], own), hp(y, Q[1])
        if rs.random() < .7: b = np.where((a != b) & (rs.random(len(a)) > rs.uniform(.1, .9)), a, b)
        x = (a + b).astype(np.int8); x[Y[rs.choice(bad)] < 0] = -1; h = (x == 1).sum() / (x >= 0).sum()
        if h > .05: r.append((h, support(x, g, own)))
    return np.array(r)
SIM = {g: (simulated(g, True), simulated(g, False)) for g in {mgr[i] for i in bad}}; call = {}
near = lambda S_, h: S_[np.argsort(np.abs(np.log(S_[:, 0] / h)))[:200], 1]   # the 200 simulated lines with the most similar heterozygosity
for i in bad:
    d = support(Y[i], mgr[i]); pin = (1 + (near(SIM[mgr[i]][0], wh[i]) >= d).sum()) / 201; pout = (1 + (near(SIM[mgr[i]][1], wh[i]) <= d).sum()) / 201
    call[i] = ("outside its variety" if pin < .05 <= pout else "own variety" if pout < .05 <= pin else "unclear", round(pin, 3), round(pout, 3))
for i in np.where(wh > .05)[0]:
    g = W.marker_group[i]; L = best(Y[i], PW[g], R); o = grp.index(g); own = L[o]; L[o] = -np.inf; k = L.argmax(); d = L[k] - own
    x = Y[i]; ok = (x >= 0) & (x != 1); full = [W.line[j] for j in np.where(cl)[0] if ((Y[j] != x) & ok & (Y[j] >= 0) & (Y[j] != 1)).sum() / (ok & (Y[j] >= 0) & (Y[j] != 1)).sum() < .01]
    out.append((W.line[i], round(wh[i], 3), W.recorded_variety[i], g, call[i][0], round(d, 1), names[k], " and ".join(full)) + call[i][1:])
for k_, r in enumerate(out):   # gene pool of the alleles from outside the variety; the WACCI set leaves out the own marker group
    i = list(W.line).index(r[0]); q = Q.copy(); q[1] = clip(af(Y[cl & (W.marker_group.values != r[3])])); L = best(Y[i], PW[r[3]], q); o = np.argsort(-L); r += ((SETS[o[0]] if L[o[0]] - L[o[1]] > 10 else "Unclear") if r[4].startswith("outside") else "",); out[k_] = r
V = pd.DataFrame(out, columns=["line", "heterozygosity", "recorded_variety", "marker_group", "source", "support_log_likelihood", "best_outside_source", "complete_genotype_of", "p_own_variety", "p_other_source", "set"])
V.to_csv(os.path.join(RES, "wacci_line_sources.csv"), index=False); print(V.source.value_counts().to_dict(), V.set.value_counts().to_dict()); print(V.to_string(index=False))

# ---- near-identical lines ---------------------------------------------------------------------------
def pairs(D, names, lim, hom):
    a2, a0, a1, ok = [(D == k).astype(float) for k in (2, 0, 1)] + [(D >= 0).astype(float)]
    n = (a2 + a0) @ (a2 + a0).T if hom else ok @ ok.T; same = a2 @ a2.T + a0 @ a0.T + (0 if hom else a1 @ a1.T); d = 1 - same / n
    i, j = np.where(np.triu(d < lim, 1)); return pd.DataFrame({"line_1": names[i], "line_2": names[j], "mismatch_pct": (100 * d[i, j]).round(2)})
ch = (X == 1).sum(1) / (X >= 0).sum(1); c = (ch < .01) & ((X >= 0).mean(1) > .8)
N = pd.concat([pairs(X[c], G.line.values[c], .01, True).assign(set="CIMMYT"), pairs(Y, W.line.values, .02, False).assign(set="WACCI")]); N.to_csv(os.path.join(RES, "near_identical_lines.csv"), index=False); print(N.set.value_counts().to_dict())
