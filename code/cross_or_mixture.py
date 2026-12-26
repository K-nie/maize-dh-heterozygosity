# Cross or DNA mixture? Tests that need no family, and tests with marker read counts
# (1) all heterozygous CIMMYT, WACCI and IITA lines classified without family information
# (2) detection of non-family alleles compared with the read counts of the two alleles at each marker
# (3) programme compared with series; positions of WACCI lines on the genotyping plates
# Usage: python cross_or_mixture.py <input folder> <results folder>
import sys, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.stats import mannwhitneyu, fisher_exact, wilcoxon
INP, RES = sys.argv[1:3]; rng = np.random.default_rng(2026)
def read(f): return pd.read_csv(os.path.join(INP, f), dtype={"genotype": str})
def geno(d): x = np.array([[int(c) for c in g] for g in d.genotype], np.int8); x[x == 9] = -1; return x
G, W, I, M, K = read("cimmyt_genotypes.csv"), read("wacci_genotypes.csv"), read("iita_genotypes.csv"), read("snp_map.csv"), read("marker_read_counts.csv"); X, Y, Z = geno(G), geno(W), geno(I); nS = len(M)
order = np.lexsort((M.bp, M.chr)); ch, cm = M.chr.values[order], M.cM.values[order]; back = np.argsort(order)
hz = lambda D: (D == 1).sum(1) / (D >= 0).sum(1); cl = lambda D: (hz(D) < .01) & ((D >= 0).mean(1) > .8)
af = lambda D: np.where(D >= 0, D, 0).sum(0) / 2 / np.maximum((D >= 0).sum(0), 1)
lr = np.log2((K.count_allele_2.values + 1) / (K.count_allele_0.values + 1))   # above 0: allele 2 has more reads
ser = np.array([p[:2] + str(n)[:2] for p, n in zip(G.programme, G.number)]); row = {l: i for i, l in enumerate(G.line)}
S = pd.read_csv(os.path.join(RES, "cimmyt_line_sources.csv")).set_index("line"); H = pd.read_csv(os.path.join(RES, "line_history.csv")).set_index("line")

# ---- 1. hidden Markov model of heterozygosity along chromosomes -----------------------------------------------
# state A: the two parental genomes are identical by descent; state B: they differ, and a heterozygous call is seen with probability density x 2pq
gap = np.where(np.r_[True, ch[1:] != ch[:-1]], np.inf, np.r_[0, np.diff(cm)].clip(0)); DEN = np.array([.1, .2, .3, .4, .5, .6, .7, .8, .9, 1.]); PI = np.array([.05, .15, .3, .45, .6, .75, .9, .99]); LEN = np.array([15., 40., 100.])
def fit(D, p):
    D = D[:, order]; h = (2 * p * (1 - p))[order]; het, ok = D == 1, D >= 0; n = len(D); best = np.full(n, -np.inf); out = np.zeros((n, 3))
    for L in LEN:
        stay = np.exp(-gap / L)
        for d in DEN:
            b = np.clip(d * h, .002, .999); eA = np.where(ok, np.where(het, .002, .998), 1.); eB = np.where(ok, np.where(het, b, 1 - b), 1.)
            for q in PI:
                fB = np.full(n, q); ll = np.zeros(n)
                for j in range(nS):
                    fB = fB * stay[j] + q * (1 - stay[j]); u, v = (1 - fB) * eA[:, j], fB * eB[:, j]; s = u + v; ll += np.log(s); fB = v / s
                z = ll > best; best[z] = ll[z]; out[z] = d, q, L
    return out
def gamete(a, b):
    g = np.empty(nS, np.int8); a, b = a[order], b[order]; r = np.where(np.isinf(gap), .5, .5 * (1 - np.exp(-2 * np.where(np.isinf(gap), 0, gap) / 100))); ph = np.cumsum(rng.random(nS) < r) % 2; return np.where(ph == 0, a, b)[back]
def hap(x, p): m = (x == 1) | (x < 0); return np.where(m, rng.random(nS) < p, x == 2).astype(np.int8)
FAM = {f: np.where(G.family.values == f)[0] for f in G.family.dropna().unique()}; allf = list(FAM)
def simulate(n, D, clean, groups, p, bad, lim=.05):
    A, lab, hist = [], [], []
    while len(A) < n:
        g = groups[rng.integers(len(groups))]; i = rng.choice(g); j = rng.choice(g) if rng.random() < .3 else rng.choice(clean)
        if i == j: continue
        a, b = hap(D[i], p), hap(D[j], p); k = ["unselfed cross", "mixture", "backcross", "one selfing", "two selfings", "mixture", "mixture", "mixture"][len(A) % 8]
        if k == "mixture":
            lo = rng.uniform(-2, 2); sl = rng.uniform(0, 1.2); rel = np.where(b == 1, lr, -lr).clip(-4, 4); det = 1 / (1 + np.exp(-(lo + sl * rel))); b = np.where((a != b) & (rng.random(nS) > det), a, b)   # detection depends on read counts to a varying degree
        if k == "backcross": a, b = gamete(a, b), hap(D[rng.choice(g)], p)
        for _ in range({"one selfing": 1, "two selfings": 2}.get(k, 0)): a, b = gamete(a, b), gamete(a, b)
        x = (a + b).astype(np.int8)
        if k != "mixture": z = (x == 1) & (rng.random(nS) < rng.uniform(0, .1)); x[z] = 2 * rng.integers(0, 2, z.sum())   # up to 10% allele dropout
        x[D[rng.choice(bad)] < 0] = -1
        if (x == 1).sum() / (x >= 0).sum() <= lim: continue
        A.append(x); lab.append(k == "mixture"); hist.append(k)
    return np.array(A), np.array(lab), np.array(hist)
def classify(D, clean, groups, p, bad, name):
    sim, lab, hist = simulate(6000, D, clean, groups, p, bad); F = lambda D_: np.column_stack([(o := fit(D_, p))[:, 0], o[:, 1], np.log(o[:, 2]), hz(D_)]); s = F(sim); r = F(D[bad]); mu, sd = s.mean(0), s.std(0)
    jit = lambda Z: Z + rng.normal(0, .02, Z.shape); s_, r_ = jit((s - mu) / sd), (r - mu) / sd; half = np.arange(len(s)) % 16 < 8; pt = lab[half][cKDTree(s_[half]).query(s_[~half], 80)[1]].mean(1); t = lab[~half]; h_ = hist[~half]
    pr = lab[cKDTree(s_).query(r_, 80)[1]].mean(1); c = (pt > .8) | (pt < .2); print(name, "| simulated: clear", round(c.mean(), 3), ", right when clear", round(((pt > .5) == t)[c].mean(), 3), ", right overall", round(((pt > .5) == t).mean(), 3))
    acc = pd.DataFrame([(name, k, (h_ == k).sum(), c[h_ == k].mean(), ((pt > .5) == t)[c & (h_ == k)].mean()) for k in pd.unique(hist)], columns=["set", "simulated_as", "n", "share_clear", "right_clear"]); print(acc.round(3).to_string(index=False))
    return pd.DataFrame({"set": name, "density": r[:, 0], "share_of_genome": r[:, 1], "heterozygosity": r[:, 3], "probability_mixture": pr, "call": np.where(pr > .8, "mixture", np.where(pr < .2, "cross", "not resolved"))}), acc
bx = np.where(hz(X) > .05)[0]; by = np.where(hz(Y) > .05)[0]; cx = np.where(cl(X))[0]; cy = np.where(hz(Y) < .03)[0]
A, a1 = classify(X, cx, list(FAM.values()), af(X[cx]), bx, "CIMMYT"); A.insert(0, "line", G.line.values[bx]); A["series"] = ser[bx]
B, a2 = classify(Y, cy, [cy[W.marker_group.values[cy] == g] for g in W.marker_group.dropna().unique()], af(Y[cy]), by, "WACCI"); B.insert(0, "line", W.line.values[by]); B["series"] = W.marker_group.values[by]
bz = np.where(hz(Z) > .05)[0]; cz = np.where((hz(Z) < .03) & ((Z >= 0).mean(1) > .8))[0]; t2, t0 = (Z[cz] == 2).astype(float), (Z[cz] == 0).astype(float); hh = t2 + t0; dz = (t2 @ t0.T + t0 @ t2.T) / (hh @ hh.T); dz = (dz + dz.T) / 2; np.fill_diagonal(dz, 0)
cz_ = fcluster(linkage(squareform(dz, checks=False), "average"), .24, "distance"); gz = [cz[cz_ == k] for k in np.unique(cz_) if (cz_ == k).sum() >= 8]; print("IITA lines below 3%", len(cz), ", in groups of eight or more", sum(map(len, gz)), len(gz))
E_, a3 = classify(Z, cz, gz, af(Z[cz]), bz, "IITA"); E_.insert(0, "line", I.line.values[bz])
pd.concat([a1, a2, a3]).round(4).to_csv(os.path.join(RES, "family_free_accuracy.csv"), index=False)
A["family_test"] = S.source.reindex(A.line).values; A["history"] = H.history.reindex(A.line).values; T = pd.concat([A, B, E_]); T.round(4).to_csv(os.path.join(RES, "family_free_calls.csv"), index=False)
print(pd.crosstab(A.history.fillna("no history"), A.call)); print(pd.crosstab(A.family_test, A.call)); print(pd.crosstab(A.series, A.call)); print(B.call.value_counts().to_dict())
rs = A[A.history.notna() & (A.history != "not resolved") & (A.history != "unselfed cross or equal mixture") & (A.call != "not resolved")]; print("agreement with the family-based history", ((rs.history == "unequal mixture") == (rs.call == "mixture")).mean().round(3), len(rs))

# ---- 2. read counts -----------------------------------------------------------------------------------------------
# relative detection of non-family alleles at markers where that allele has more reads than the family allele, and where it has fewer
def fixed(r): d = X[r]; t = (d >= 0).sum(0); return np.where((d == 0).sum(0) >= .97 * t, 0, np.where((d == 2).sum(0) >= .97 * t, 2, -1))
FX = {f: fixed(r) for f, r in FAM.items()}; f2 = af(X[cx])
def ratio(x, fx):
    k = (fx >= 0) & (x >= 0); q = np.where(fx == 0, f2, 1 - f2); up = np.where(fx == 0, lr, -lr) > 0; nf = k & (x != fx)
    return np.log2(((nf & up).sum() + .5) / (q[k & up].sum() + .5)) - np.log2(((nf & ~up).sum() + .5) / (q[k & ~up].sum() + .5))
N = H[H.origin == "outside"].copy(); N["bias"] = [ratio(X[row[l]], FX[f]) for l, f in zip(N.index, N.own_family)]
base = [ratio(X[rng.choice(cx)], FX[rng.choice(allf)]) for _ in range(2000)]   # homozygous lines against families that are not their own
N["group"] = N.history.map({"unequal mixture": "mixture", "not resolved": "not resolved"}).fillna("cross"); a, b = N.bias[N.group == "mixture"], N.bias[N.group == "cross"]
Q = [("homozygous lines compared with other families", len(base), np.median(base), np.nan)] + [(k, len(v), v.median(), wilcoxon(v - np.median(base)).pvalue) for k, v in N.groupby("group").bias] + [("mixture against cross, Mann-Whitney", len(a) + len(b), a.median() - b.median(), mannwhitneyu(a, b).pvalue)]
N["family_free"] = A.set_index("line").call.reindex(N.index); u = N[N.group == "not resolved"]; m, c = u.bias[u.family_free == "mixture"], u.bias[u.family_free == "cross"]
Q += [("history not resolved, family-free class mixture", len(m), m.median(), np.nan), ("history not resolved, family-free class cross", len(c), c.median(), mannwhitneyu(m, c).pvalue)]
Q = pd.DataFrame(Q, columns=["group", "lines", "median_log2_ratio", "p"]); Q.to_csv(os.path.join(RES, "read_count_test.csv"), index=False); print(Q.round(6).to_string(index=False)); N[["history", "group", "family_free", "bias"]].round(4).to_csv(os.path.join(RES, "read_count_by_line.csv"))
D = []
for l, r in S[S.donor_family.notna()].iterrows():
    A_, B_, x = FX[r.family], FX[r.donor_family], X[row[l]]; k = np.where((A_ >= 0) & (B_ >= 0) & (A_ != B_) & (x >= 0))[0]; D += [(l, H.history[l], x[j] != A_[j], lr[j] if B_[j] == 2 else -lr[j]) for j in k]
D = pd.DataFrame(D, columns=["line", "history", "detected", "log2_read_ratio"]); D["group"] = D.history.map({"unequal mixture": "mixture", "not resolved": "not resolved"}).fillna("cross"); D["class"] = pd.cut(D.log2_read_ratio, [-99, -1, 0, 1, 99], labels=["below -1", "-1 to 0", "0 to 1", "above 1"])
U = D.groupby(["group", "class"], observed=True).detected.agg(["size", "mean"]).reset_index()
idx = {l: g for l, g in D.groupby("line")}; gl = {g: v.line.unique() for g, v in D.groupby("group")}; ci = {}
for g, v in gl.items():
    t = np.array([[idx[l][idx[l]["class"] == c].detected.agg(["sum", "size"]).values for c in D["class"].cat.categories] for l in v], float); z = np.array([(lambda q: q[:, 0] / q[:, 1])(t[rng.integers(len(v), size=len(v))].sum(0)) for _ in range(2000)])
    for i, c in enumerate(D["class"].cat.categories): ci[g, c] = np.nanquantile(z[:, i], [.025, .975])
U["low"] = [ci[g, c][0] for g, c in zip(U.group, U["class"])]; U["high"] = [ci[g, c][1] for g, c in zip(U.group, U["class"])]; U.round(4).to_csv(os.path.join(RES, "read_count_detection.csv"), index=False); print(U.round(3).to_string(index=False)); print(D.groupby("group").line.nunique().to_dict())

# ---- 3. source lines at SNPs that were not used to find them ---------------------------------------------------------------
E = pd.read_csv(os.path.join(RES, "exact_source_lines.csv")); E = E[E.exact_source]; V = []
for r in E.itertuples():
    x, fx = X[row[r.line]], FX[r.own_family]; pf = af(X[FAM[r.own_family]]); k = (fx < 0) & (x >= 0); C = X[cx]; ok = k & (C >= 0) & (C != 1); compat = ((C == x) | (x == 1)) & ok; sh = compat.sum(1) / ok.sum(1); i = list(cx).index(row[r.best_line]); V.append((r.line, r.best_line, ok[i].sum(), sh[i], np.median(sh), (sh >= sh[i]).mean()))
V = pd.DataFrame(V, columns=["line", "source_line", "SNPs", "compatible_share", "median_of_all_lines", "share_of_lines_as_good"]); V.round(5).to_csv(os.path.join(RES, "source_line_other_SNPs.csv"), index=False); print(V.round(4).to_string(index=False))

# ---- 4. programme and series ----------------------------------------------------------------------------------------------
A = pd.read_csv(os.path.join(RES, "family_free_calls.csv")); B = A[A.set == "WACCI"]; A = A[A.set == "CIMMYT"].copy(); c = A[A.call != "not resolved"].copy(); c["mix"] = c.call == "mixture"; n_all = pd.Series(ser).value_counts(); n_het = A.series.value_counts()
c["period"] = np.where(c.series.str[2:].astype(int) <= 15, "series 14 and 15", "series 16 to 19"); T = c.groupby("series").mix.agg(["size", "sum"]).rename(columns={"size": "resolved", "sum": "mixtures"}); T.insert(0, "lines", n_all.reindex(T.index)); T.insert(1, "heterozygous", n_het.reindex(T.index)); T["share_heterozygous"] = T.heterozygous / T.lines; T["share_mixtures"] = T.mixtures / T.resolved; T.round(4).to_csv(os.path.join(RES, "mixture_by_series.csv")); print(T.round(3))
num = dict(zip(G.line, G.number)); c["block"] = [f"{s}_{num[l] // 100}" for l, s in zip(c.line, c.series)]; O = []
def perm(d, col, name):
    u = d.groupby("block").agg(g=(col, "first"), m=("mix", "sum"), n=("mix", "size")); z = (u.g == u.g.unique()[0]).values; f = lambda z: u.m[z].sum() / u.n[z].sum() - u.m[~z].sum() / u.n[~z].sum(); ob = f(z); p = (1 + sum(abs(f(rng.permutation(z))) >= abs(ob) for _ in range(10000))) / 10001
    O.append((name, d.groupby(col).mix.agg(lambda v: f"{int(v.sum())}/{len(v)}").to_dict(), len(u), p))
c["prog"] = c.series.str[:2]; perm(c, "prog", "mixtures, CK against CZ"); perm(c, "period", "mixtures, series 14 and 15 against 16 to 19")
x = lambda a, b: fisher_exact([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]])[1]; h = hz(X) > .05; ck15, cz, ck = ser == "CK15", np.char.startswith(ser.astype(str), "CZ"), np.isin(ser, ["CK16", "CK17", "CK18", "CK19"])
O += [("heterozygous, CK15 against CK16 to CK19", f"{h[ck15].sum()}/{ck15.sum()}, {h[ck].sum()}/{ck.sum()}", "", x(h[ck15], h[ck])), ("heterozygous, CK15 against CZ14 and CZ15", f"{h[ck15].sum()}/{ck15.sum()}, {h[cz].sum()}/{cz.sum()}", "", x(h[ck15], h[cz]))]
m = c.mix.values; s_ = c.series.values; O += [("mixtures, CK15 against CK16 to CK19", f"{m[s_ == 'CK15'].sum()}/{(s_ == 'CK15').sum()}", "", x(m[s_ == "CK15"], m[(c.prog == "CK").values & (s_ != "CK15")])), ("mixtures, CK15 against CZ14 and CZ15", "", "", x(m[s_ == "CK15"], m[(c.prog == "CZ").values]))]

# ---- 5. WACCI lines on the plates ------------------------------------------------------------------------------------------
W["bad"] = hz(Y) > .05; W["r"] = W.well.str[0].map(ord); W["c"] = W.well.str[1:].astype(int); P = W[["r", "c"]].values; same = W.plate.values[:, None] == W.plate.values[None]; adj = same & (abs(P[:, None] - P[None]).max(2) == 1)
f = lambda b: (adj & b[:, None] & b[None]).sum() / 2; b = W.bad.values; ob = f(b); g = [np.where(W.plate == k)[0] for k in W.plate.unique()]; nl = []
for _ in range(10000):
    z = b.copy()
    for k in g: z[k] = rng.permutation(z[k])
    nl.append(f(z))
O.append(("adjacent wells with heterozygous WACCI lines, permutation within plates", f"observed {ob:.0f}, expected {np.mean(nl):.1f}", "", (1 + (np.array(nl) >= ob).sum()) / 10001))
O = pd.DataFrame(O, columns=["comparison", "counts", "units", "p"]); O.to_csv(os.path.join(RES, "programme_series_plate_tests.csv"), index=False); print(O.to_string(index=False))
v = pd.read_csv(os.path.join(RES, "wacci_line_sources.csv")).merge(B[["line", "call", "density", "share_of_genome", "probability_mixture"]], on="line"); print(v[["line", "heterozygosity", "source", "call", "density", "share_of_genome", "complete_genotype_of"]].to_string()); print(W[W.line.isin(["DHL147pop5", "DHL144pop4", "DHL146pop2", "DHL222pop2", "DHL225pop2"])][["line", "plate", "well"]])

# ---- 6. summary by group of lines ----------------------------------------------------------------------------------
from scipy.stats import binomtest
T = pd.read_csv(os.path.join(RES, "family_free_calls.csv")); g = T.family_test.map({"own family only": "Family alleles only", "unclear": "Unclear", "too few sister lines": "Not tested"}).fillna("Non-family alleles"); T["group"] = np.where(T.set != "CIMMYT", T.set + " lines", g)
T["group"] = np.where((T.group == "Non-family alleles") & (T.history == "not resolved"), "Non-family alleles, history not resolved", T.group)
C = pd.crosstab(T.group, T.call); C.loc["All CIMMYT lines"] = pd.crosstab(T.set, T.call).loc["CIMMYT"]; C["lines"] = C.sum(1); C["mixture_share"] = C.mixture / (C.mixture + C.cross)
ci = [binomtest(int(m), int(m + k)).proportion_ci() for m, k in zip(C.mixture, C.cross)]; C["low"] = [c.low for c in ci]; C["high"] = [c.high for c in ci]; C.round(4).to_csv(os.path.join(RES, "family_free_summary.csv")); print(C.round(3).to_string())
c = binomtest(23, 150).proportion_ci(); d = binomtest(421, 2555).proportion_ci(); w, a, z = C.loc["WACCI lines"], C.loc["All CIMMYT lines"], C.loc["IITA lines"]; e = binomtest(255, 1457).proportion_ci(); fe = lambda u, v: fisher_exact([[u.mixture, u.cross], [v.mixture, v.cross]])[1]
F = pd.DataFrame([("heterozygous lines, WACCI", 23 / 150, c.low, c.high, np.nan), ("heterozygous lines, CIMMYT", 421 / 2555, d.low, d.high, np.nan), ("mixtures among resolved lines, WACCI against CIMMYT, Fisher exact test", w.mixture_share, w.low, w.high, fe(w, a)), ("heterozygous lines, IITA", 255 / 1457, e.low, e.high, np.nan), ("mixtures among resolved lines, IITA against CIMMYT, Fisher exact test", z.mixture_share, z.low, z.high, fe(z, a))], columns=["measure", "value", "low", "high", "p"]); F.round(5).to_csv(os.path.join(RES, "wacci_intervals.csv"), index=False); print(F.round(5).to_string(index=False))
