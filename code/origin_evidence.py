# Origin of the second genome in lines without a testable family, and evidence of crosses and mixtures within single lines
# (1) share of the genome with two different parental genomes: high when the second genome comes from an unrelated line, near one half when it comes from a sister line
# (2) homozygous segments of non-family alleles, and dependence of detection on marker read counts within each line
# Run after cross_or_mixture.py. Usage: python origin_evidence.py <input folder> <results folder>
import sys, os
import numpy as np, pandas as pd
from scipy.stats import norm
INP, RES = sys.argv[1:3]; rng = np.random.default_rng(11)
G = pd.read_csv(os.path.join(INP, "cimmyt_genotypes.csv"), dtype={"genotype": str}); M = pd.read_csv(os.path.join(INP, "snp_map.csv")); K = pd.read_csv(os.path.join(INP, "marker_read_counts.csv")); nS = len(M)
X = np.array([[int(c) for c in g] for g in G.genotype], np.int8); X[X == 9] = -1
order = np.lexsort((M.bp, M.chr)); ch, cm = M.chr.values[order], M.cM.values[order]; back = np.argsort(order)
hz = lambda D: (D == 1).sum(1) / (D >= 0).sum(1); af = lambda D: np.where(D >= 0, D, 0).sum(0) / 2 / np.maximum((D >= 0).sum(0), 1)
lr = np.log2((K.count_allele_2.values + 1) / (K.count_allele_0.values + 1)); bad = np.where(hz(X) > .05)[0]; clean = np.where((hz(X) < .01) & ((X >= 0).mean(1) > .8))[0]; p = af(X[clean])
FAM = {f: np.where(G.family.values == f)[0] for f in G.family.dropna().unique()}; allf = list(FAM); groups = list(FAM.values()); row = {l: i for i, l in enumerate(G.line)}
gap = np.where(np.r_[True, ch[1:] != ch[:-1]], np.inf, np.r_[0, np.diff(cm)].clip(0)); DEN = np.linspace(.1, 1, 10); PI = np.array([.05, .15, .3, .45, .6, .75, .9, .99]); LEN = np.array([15., 40., 100.])
def fit(D):   # hidden Markov model of cross_or_mixture.py; returns the share of the genome in state B
    D = D[:, order]; h = (2 * p * (1 - p))[order]; het, ok = D == 1, D >= 0; n = len(D); best = np.full(n, -np.inf); out = np.zeros(n)
    for L in LEN:
        stay = np.exp(-gap / L)
        for d in DEN:
            b = np.clip(d * h, .002, .999); eA = np.where(ok, np.where(het, .002, .998), 1.); eB = np.where(ok, np.where(het, b, 1 - b), 1.)
            for q in PI:
                fB = np.full(n, q); ll = np.zeros(n)
                for j in range(nS):
                    fB = fB * stay[j] + q * (1 - stay[j]); u, v = (1 - fB) * eA[:, j], fB * eB[:, j]; s = u + v; ll += np.log(s); fB = v / s
                z = ll > best; best[z] = ll[z]; out[z] = q
    return out
def gamete(a, b):
    a, b = a[order], b[order]; e = np.where(np.isinf(gap), 0, gap); r = np.where(np.isinf(gap), .5, .5 * (1 - np.exp(-2 * e / 100))); return np.where(np.cumsum(rng.random(nS) < r) % 2 == 0, a, b)[back]
def hap(x): m = (x == 1) | (x < 0); return np.where(m, rng.random(nS) < p, x == 2).astype(np.int8)
def mix(a, b): lo, sl = rng.uniform(-2, 2), rng.uniform(0, 1.2); e = np.where(b == 1, lr, -lr).clip(-4, 4); return np.where((a != b) & (rng.random(nS) > 1 / (1 + np.exp(-(lo + sl * e)))), a, b)
def line(kind, f, sister):
    while True:
        i = rng.choice(FAM[f]); j = rng.choice(FAM[f]) if sister else rng.choice(clean)
        if i != j and (sister or G.family.values[j] != f): break
    a, b = hap(X[i]), hap(X[j])
    if kind == "mixture": b = mix(a, b)
    for _ in range({"one selfing": 1, "two selfings": 2}.get(kind, 0)): a, b = gamete(a, b), gamete(a, b)
    x = (a + b).astype(np.int8)
    if kind != "mixture": z = (x == 1) & (rng.random(nS) < rng.uniform(0, .1)); x[z] = 2 * rng.integers(0, 2, z.sum())
    x[X[rng.choice(bad)] < 0] = -1; return x

# ---- 1. relationship of the second genome ------------------------------------------------------------------------------
rule = lambda s, m: np.where(s >= .75, "unrelated line", np.where((s <= .6) & m, "sister line", "not determined"))
kinds = ["mixture", "unselfed cross", "mixture", "one selfing", "mixture", "two selfings"]; D, R = [], []
while len(D) < 3000:
    k, s = kinds[(len(D) // 2) % 6], len(D) % 2 == 0; x = line(k, rng.choice(allf), s)
    if (x == 1).sum() / (x >= 0).sum() > .05: D.append(x); R.append((k, "sister line" if s else "unrelated line"))
R = pd.DataFrame(R, columns=["simulated_as", "source"]); R["result"] = rule(fit(np.array(D)), (R.simulated_as == "mixture").values)
T = pd.read_csv(os.path.join(RES, "family_free_calls.csv")); T = T[T.set == "CIMMYT"].set_index("line").reindex(G.line.values[bad]); T["result"] = rule(fit(X[bad]), (T.call == "mixture").values)
T["group"] = T.family_test.map({"own family only": "family alleles only", "unclear": "unclear", "too few sister lines": "not tested"}).fillna("non-family alleles")
A = pd.crosstab(R.source + ", simulated " + R.simulated_as, R.result); B = pd.crosstab("observed, " + T.group, T.result); C = pd.concat([A, B]).fillna(0).astype(int); C.insert(0, "lines", C.sum(1)); C.index.name = "group"; C.to_csv(os.path.join(RES, "second_genome_source.csv")); print(C)
u = lambda g: (T.result[T.group == g] == "unrelated line").values; a, b, c = u("non-family alleles"), u("family alleles only"), u("not tested"); est = lambda a, b, c: np.clip((c.mean() - b.mean()) / (a.mean() - b.mean()), 0, 1)
bs = [est(*(v[rng.integers(len(v), size=len(v))] for v in (a, b, c))) for _ in range(10000)]; E = [("rate of unrelated result, lines with non-family alleles", a.mean(), np.nan, np.nan), ("rate of unrelated result, lines with family alleles only", b.mean(), np.nan, np.nan), ("rate of unrelated result, lines not tested", c.mean(), np.nan, np.nan), ("estimated share with non-family alleles, lines not tested", est(a, b, c), *np.quantile(bs, [.025, .975]))]
t = T[T.group.isin(["non-family alleles", "family alleles only"]) & (T.result != "not determined")]; ok = (t.group == "non-family alleles") == (t.result == "unrelated line"); E.append((f"agreement with the family test, {ok.sum()} of {len(ok)} lines", ok.mean(), np.nan, np.nan))
E = pd.DataFrame(E, columns=["measure", "value", "low", "high"]); E.round(4).to_csv(os.path.join(RES, "second_genome_estimate.csv"), index=False); print(E.round(3).to_string())
T[["group", "call", "result"]].to_csv(os.path.join(RES, "second_genome_by_line.csv"))

# ---- 2. evidence within single lines -----------------------------------------------------------------------------------
def fixed(r): d = X[r]; n = (d >= 0).sum(0); return np.where((d == 0).sum(0) >= .97 * n, 0, np.where((d == 2).sum(0) >= .97 * n, 2, -1))
FX = {f: fixed(r) for f, r in FAM.items()}
def longest(x, fx):   # longest run of consecutive non-family alleles in the homozygous state on one chromosome
    x, fx = x[order], fx[order]; best = 0
    for c in np.unique(ch):
        n = 0
        for j in np.where((ch == c) & (fx >= 0) & (x >= 0) & (x != fx))[0]: n = n + 1 if x[j] == 2 - fx[j] else 0; best = max(best, n)
    return best
def score(x, fx):   # score test for the slope of detection on the log2 read ratio, given the expected frequency of each non-family allele
    q = np.where(fx == 0, p, 1 - p); w = (fx >= 0) & (x >= 0) & (q > .02); y, e, r = (x != fx)[w].astype(float), q[w], np.where(fx == 0, lr, -lr).clip(-4, 4)[w]
    m = np.clip(y.sum() / e.sum() * e, 1e-6, .999); v = m * (1 - m); s = (v * r).sum(); z = ((y - m) * r).sum() / np.sqrt((v * r * r).sum() - s * s / v.sum()); return z, norm.sf(z)
def bh(q): o = np.argsort(q); r = np.empty(len(q)); r[o] = np.minimum.accumulate((np.array(q)[o] * len(q) / np.arange(1, len(q) + 1))[::-1])[::-1]; return r.clip(0, 1)
H = pd.read_csv(os.path.join(RES, "line_history.csv")).set_index("line"); H = H[H.origin == "outside"]; V = pd.DataFrame([(l, k, longest(X[row[l]], FX[f]), *score(X[row[l]], FX[f])) for l, k, f in zip(H.index, H.history, H.own_family)], columns=["line", "history", "longest_homozygous_run", "read_count_z", "p"]); V["p_BH"] = bh(V.p.values); V.round(5).to_csv(os.path.join(RES, "line_evidence.csv"), index=False)
W = []
for k in ("mixture", "unselfed cross", "one selfing", "two selfings"):
    for _ in range(500): f = rng.choice(allf); W.append((k, longest(line(k, f, False), FX[f])))
W = pd.DataFrame(W, columns=["history", "run"]); Q = [("observed", k, len(v), (v.longest_homozygous_run >= 5).sum(), (v.p_BH < .05).sum()) for k, v in V.groupby("history")] + [("simulated", k, len(v), (v.run >= 5).sum(), np.nan) for k, v in W.groupby("history")]
Q = pd.DataFrame(Q, columns=["data", "history", "lines", "homozygous_segment", "read_count_dependence"]); Q.to_csv(os.path.join(RES, "line_evidence_summary.csv"), index=False); print(Q.to_string(index=False))
