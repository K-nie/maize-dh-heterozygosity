# How did the heterozygous CIMMYT lines arise?
# (1) searches for the exact line that supplied the non-family alleles
# (2) classifies each line as an unselfed cross, a selfed cross, a backcross to its own family or an unequal mixture
# (3) tests whether lines without a named source family share a small number of sources, such as haploid inducers
# Usage: python heterozygosity_history.py <input folder> <results folder> [seed]
import sys, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact
np.seterr(all="ignore")
INP, RES = sys.argv[1:3]; SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 2026
rng = np.random.default_rng(SEED); TAG = "" if SEED == 2026 else f"_seed{SEED}"

# ---- data ---------------------------------------------------------------------------
G = pd.read_csv(os.path.join(INP, "cimmyt_genotypes.csv"), dtype={"genotype": str})
X = np.array([[int(c) for c in g] for g in G.genotype], np.int8); X[X == 9] = -1
M = pd.read_csv(os.path.join(INP, "snp_map.csv")); ch, cm, bp = M.chr.values, M.cM.values, M.bp.values
S = pd.read_csv(os.path.join(RES, "cimmyt_line_sources.csv")).set_index("line")
row = {l: i for i, l in enumerate(G.line)}; order = np.lexsort((bp, ch)); nS = len(M)
het = (X == 1).sum(1) / (X >= 0).sum(1)
clean = np.where((het < .01) & ((X >= 0).mean(1) > .8))[0]
fam = {f: np.where(G.family.values == f)[0] for f in sorted(G.family.dropna().unique(), key=lambda s: int(s[1:]))}
fam_of = np.array([f if isinstance(f, str) else "" for f in G.family])
def freq(r): d = X[r]; ok = d >= 0; return np.where(ok, d, 0).sum(0) / 2 / np.maximum(ok.sum(0), 1)
def fixed(r):
    d = X[r]; t = (d >= 0).sum(0)
    return np.where((d == 0).sum(0) >= .97 * t, 0, np.where((d == 2).sum(0) >= .97 * t, 2, -1))
FX = {f: fixed(r) for f, r in fam.items()}; PF = {f: freq(r) for f, r in fam.items()}; pc = freq(clean)
out = S[S.source.str.startswith("non-family")]; own = S[S.source == "own family only"]
io = np.array([row[l] for l in out.index]); iw = np.array([row[l] for l in own.index])
series = lambda l: ("CK" if l.startswith("CK") else "CZ") + l[5:7]

# ---- 1. exact source line ---------------------------------------------------------------
CX = X[clean]
def scan(x, f):   # share of the non-family alleles of x that each homozygous line carries
    fx = FX[f]; ix = np.where((fx >= 0) & (x >= 0) & (x != fx))[0]; Y = CX[:, ix]; ok = Y >= 0
    return len(ix), ((Y == 2 - fx[ix]) & ok).sum(1) / np.maximum(ok.sum(1), 1)
rows = []
for l, i, f in zip(out.index, io, out.family):
    n, s = scan(X[i], f); o = np.argsort(-s, kind="stable"); b = clean[o[0]]
    fx = FX[f]; ix = np.where((fx >= 0) & (X[b] >= 0) & (X[b] != 1) & (X[b] != fx) & (X[i] >= 0))[0]; v = X[i][ix]
    rows.append((l, f, n, G.line[b], fam_of[b], s[o[0]], s[o[1]], len(ix), (v == 1).mean(), (v == X[b][ix]).mean(), (v == fx[ix]).mean()))
E = pd.DataFrame(rows, columns=["line", "own_family", "non_family_alleles", "best_line", "best_line_family", "share_carried", "share_second_line",
                               "informative_SNPs", "heterozygous", "source_homozygous", "own_homozygous"])
true, null, top = [], [], []
for r in range(600):   # mixtures of two real lines; the null leaves out the source line and lines near-identical to it
    f = out.family.iloc[rng.integers(len(out))]; g = rng.choice([z for z in fam if z != f]); a, b = X[rng.choice(fam[f])], rng.choice(fam[g])
    B = X[b]; x = np.where((a < 0) | (B < 0), -1, np.where(a == B, a, 1)); x = np.where((x == 1) & (rng.random(nS) > rng.choice([.25, .5, .75, 1.])), a, x)
    n, s = scan(x, f)
    if n < 50: continue
    ok = (CX >= 0) & (B >= 0); near = ((CX != B) & ok).sum(1) / ok.sum(1) < .02
    true.append(s[clean == b][0]); top.append(near[s.argmax()]); null.append(s[~near].max())
LIM = .96
E["exact_source"] = (E.share_carried >= LIM) & (E.non_family_alleles >= 50)
E.round(4).to_csv(os.path.join(RES, f"exact_source_lines{TAG}.csv"), index=False)
print("exact source lines:", E.exact_source.sum(), "| simulated: source ranked first", round(np.mean(top), 3), ", at or above limit", round(np.mean(np.array(true) >= LIM), 3),
      "| other lines at or above limit", round(np.mean(np.array(null) >= LIM), 3), "n", len(true))
print(E[E.exact_source].round(3).to_string(index=False))

# the source line is searched on one half of the chromosomes and tested on the other half
half = [np.isin(ch, c) for c in ([1, 3, 5, 7, 9], [2, 4, 6, 8, 10])]
def scan_on(x, f, snps): fx = FX[f]; ix = np.where((fx >= 0) & (x >= 0) & (x != fx) & snps)[0]; Y = CX[:, ix]; ok = Y >= 0; return len(ix), ((Y == 2 - fx[ix]) & ok).sum(1) / np.maximum(ok.sum(1), 1)
V = []
for r in E[E.exact_source].itertuples():
    for a, b in ((0, 1), (1, 0)):
        x = X[row[r.line]]; n1, s1 = scan_on(x, r.own_family, half[a]); n2, s2 = scan_on(x, r.own_family, half[b]); t = np.where(s1 >= s1.max() - 1e-9)[0]; k = t[s2[t].argmax()]
        V.append((r.line, "odd" if a == 0 else "even", n1, G.line[clean[k]], s1[k], n2, s2[k], (s2 >= s2[k]).mean(), np.median(s2)))
V = pd.DataFrame(V, columns=["line", "searched_on_chromosomes", "SNPs_searched", "line_found", "share_searched_half", "SNPs_tested", "share_other_half", "share_of_lines_as_good", "median_of_all_lines"]); V.round(5).to_csv(os.path.join(RES, f"exact_source_split{TAG}.csv"), index=False); print(V.round(3).to_string(index=False))

# ---- 2. history of the lines ---------------------------------------------------------------
def gamete(a, b):
    g = np.empty(nS, np.int8)
    for c in range(1, 11):
        ix = order[ch[order] == c]; r = .5 * (1 - np.exp(-2 * np.diff(cm[ix]).clip(0) / 100))
        ph = np.cumsum(np.r_[rng.random() < .5, rng.random(len(r)) < r]) % 2; g[ix] = np.where(ph == 0, a[ix], b[ix])
    return g
def hap(i, p): x = X[i].astype(int).copy(); m = (x == 1) | (x < 0); x[m] = 2 * (rng.random(m.sum()) < p[m]); return (x // 2).astype(np.int8)
def finish(a, b, miss):
    x = (a + b).astype(np.int8); x[miss] = -1; z = (rng.random(nS) < .002) & (x >= 0); x[z] = rng.integers(0, 3, z.sum()); return x
def switches(s, ix):   # changes of state along chromosomes divided by the number expected in random order
    o = ix[np.lexsort((bp[ix], ch[ix]))]; v = s[o]; same = ch[o][1:] == ch[o][:-1]; n, k = len(v), int(v.sum())
    ex = 2 * k * (n - k) / (n * (n - 1)) * same.sum(); return ((v[1:] != v[:-1]) & same).sum() / ex if ex > 3 else 1.
win = np.zeros(nS, int); k0 = 0
for c in range(1, 11): ix = np.where(ch == c)[0]; w = (cm[ix] // 25).astype(int); win[ix] = k0 + w; k0 += w.max() + 1
def features(x, f):
    fx = FX[f]; ok = (fx >= 0) & (x >= 0); nf = ok & (x != fx); q = np.where(fx == 0, pc, 1 - pc); n = nf.sum(); share = n / ok.sum()
    o = np.bincount(win[nf], minlength=k0).astype(float); e = np.bincount(win[ok], weights=q[ok], minlength=k0); e *= o.sum() / e.sum(); u = e >= .5
    seg = (fx < 0) & (x >= 0)
    return share, share / q[ok].mean(), (x[nf] != 1).mean() if n else 0, ((o[u] - e[u]) ** 2 / e[u]).sum() / max(u.sum() - 1, 1), switches(nf.astype(int), np.where(ok)[0]), (x == 1).sum() / (x >= 0).sum(), (x[seg] == 1).mean()
def cross(kind, a, b, f, miss):
    if kind == "unequal mixture": b = np.where((a != b) & (rng.random(nS) < rng.uniform(.15, .9)), a, b)
    if kind == "backcross to own family": a, b = gamete(a, b), hap(rng.choice(fam[f]), PF[f])
    for _ in range({"cross, one selfing": 1, "cross, two selfings": 2}.get(kind, 0)): a, b = gamete(a, b), gamete(a, b)
    return finish(a, b, miss)
def classify(sim, lab, real, kinds, k=80):
    mu, sd = sim.mean(0), sim.std(0); Z, R = (sim - mu) / sd, (real - mu) / sd; h = np.arange(len(Z)) % 2 == 0
    def post(q, t, l): nn = t.query(q, k)[1]; return np.column_stack([(l[nn] == z).mean(1) for z in kinds])
    P = post(Z[~h], cKDTree(Z[h]), lab[h]); T = post(R, cKDTree(Z), lab); K = np.array(kinds); lim = np.quantile(cKDTree(Z[h]).query(Z[~h], 1)[0], .99); fit = cKDTree(Z).query(R, 1)[0] <= lim
    return P, lab[~h], T, np.where((T.max(1) >= .8) & fit, K[T.argmax(1)], "not resolved"), T.max(1), K[T.argmax(1)], fit
def report(P, t, kinds, name):
    K = np.array(kinds); p = K[P.argmax(1)]; c = P.max(1) >= .8
    a = pd.DataFrame([(name, k, (t == k).sum(), (p[t == k] == k).mean(), c[t == k].mean(), (p[(t == k) & c] == k).mean()) for k in kinds], columns=["set", "simulated_as", "n", "right_all", "share_clear", "right_clear"])
    print(a.round(3).to_string(index=False)); return a
tf = lambda A: np.column_stack([A[:, 0], A[:, 1], np.sqrt(A[:, 2].clip(0)), np.log(A[:, 3].clip(.2)), A[:, 4].clip(0, 1.5), A[:, 5], A[:, 6]])
K1 = ["unselfed cross or equal mixture", "unequal mixture", "backcross to own family", "cross, one selfing", "cross, two selfings"]
sim, lab = [], []
for r in range(20000):
    kd = K1[r % 5]; f = out.family.iloc[rng.integers(len(out))]; b = rng.choice(clean)
    while fam_of[b] == f: b = rng.choice(clean)
    v = features(cross(kd, hap(rng.choice(fam[f]), PF[f]), hap(b, pc), f, X[rng.choice(io)] < 0), f)
    if v[0] > .05 and v[5] > .05: sim.append(v); lab.append(kd)
FR = np.array([features(X[i], f) for i, f in zip(io, out.family)])
SIM1, LAB1 = tf(np.array(sim)), np.array(lab); P, t, T, call, p, first, fit = classify(SIM1, LAB1, tf(FR), K1); CAL = [(P, t, K1)]; acc = [report(P, t, K1, "non-family alleles")]
H = pd.DataFrame(FR, columns=["non_family_share", "relative_to_full_genome", "non_family_homozygous", "clustering", "switch_ratio", "heterozygosity", "heterozygosity_at_segregating_SNPs"], index=out.index)
H.insert(0, "own_family", out.family); H.insert(0, "origin", "outside"); H["history"] = call; H["most_similar_history"] = first; H["probability"] = p; H["within_simulated_range"] = fit

def within(x, f):
    s = np.where((FX[f] < 0) & (x >= 0))[0]; q = PF[f][s]; h = (x == 1).astype(int); return h[s].mean() / (2 * q * (1 - q)).mean(), 2 * min(switches(h, s), 1.5), (x == 1).sum() / (x >= 0).sum()
K2 = ["unselfed cross or equal mixture", "unequal mixture", "cross, one selfing"]; sim, lab = [], []
for r in range(9000):
    kd = K2[r % 3]; f = own.family.iloc[rng.integers(len(own))]; a, b = rng.choice(fam[f], 2, replace=False)
    v = within(cross(kd, hap(a, PF[f]), hap(b, PF[f]), f, X[rng.choice(iw)] < 0), f)
    if v[2] > .05: sim.append(v[:2]); lab.append(kd)
FW = np.array([within(X[i], f) for i, f in zip(iw, own.family)])
P, t, T, call, p, first, fit = classify(np.array(sim), np.array(lab), FW[:, :2], K2); CAL.append((P, t, K2)); acc.append(report(P, t, K2, "own-family alleles only"))
H2 = pd.DataFrame({"origin": "own family", "own_family": own.family, "heterozygosity": FW[:, 2], "heterozygosity_relative_to_cross": FW[:, 0], "switch_ratio": FW[:, 1] / 2, "history": call, "most_similar_history": first, "probability": p, "within_simulated_range": fit}, index=own.index)
A = pd.concat([H, H2]); A.insert(0, "series", [series(l) for l in A.index]); A.index.name = "line"
A.round(4).to_csv(os.path.join(RES, f"line_history{TAG}.csv")); pd.concat(acc).round(4).to_csv(os.path.join(RES, f"line_history_simulations{TAG}.csv"), index=False)
print(A.groupby("origin").history.value_counts()); A["programme"] = A.series.str[:2]; print(pd.crosstab([A.origin, A.programme], A.history).to_string())
q = np.concatenate([P.max(1) for P, t, k in CAL]); g = np.concatenate([np.array(k)[P.argmax(1)] == t for P, t, k in CAL]); c = pd.cut(q, [0, .4, .5, .6, .7, .8, .9, 1.001], right=False)
C = pd.DataFrame({"probability": q, "right": g}).groupby(c, observed=True).agg(n=("right", "size"), mean_probability=("probability", "mean"), share_right=("right", "mean")); C.round(4).to_csv(os.path.join(RES, f"history_calibration{TAG}.csv")); print(C.round(3))

# programmes compared while lines of one family or one batch are kept together
o = A[(A.origin == "outside") & (A.history != "not resolved")].copy(); o["mix"] = o.history == "unequal mixture"; num = dict(zip(G.line, G.number)); o["batch"] = [f"{s}_{num[l] // 100}" for l, s in zip(o.index, o.series)]; W = []
for unit in ("own_family", "batch"):
    u = o.groupby(unit).agg(p=("programme", "first"), m=("mix", "sum"), n=("mix", "size")); d = lambda z: u.m[z].sum() / u.n[z].sum() - u.m[~z].sum() / u.n[~z].sum(); z = (u.p == "CK").values; ob = d(z)
    pv = (1 + sum(abs(d(rng.permutation(z))) >= abs(ob) for _ in range(20000))) / 20001; W.append((unit, len(u), z.sum(), ob, pv))
k = pd.crosstab(o.programme, o.mix); W = pd.DataFrame(W, columns=["unit_kept_together", "units", "units_CK", "difference_in_share_of_mixtures", "p"]); W.to_csv(os.path.join(RES, f"mixture_by_programme{TAG}.csv"), index=False); print(k); print(W.round(5).to_string(index=False))
s_ = o[o.programme == "CK"]; print("within CK by series:\n", pd.crosstab(s_.series, s_.history).to_string())

# could loss of alleles during genotyping turn an unselfed cross into an apparent mixture?
R = []
for loss in (0, .05, .1, .2, .3, .5):
    for kind in ("either allele at random", "one given allele at the same SNPs"):
        v = []; bad = rng.random(nS) < 2 * loss   # SNPs that lose one given allele in half of the lines
        for _ in range(400):
            f = out.family.iloc[rng.integers(len(out))]; b = rng.choice(clean)
            while fam_of[b] == f: b = rng.choice(clean)
            x = cross("cross", hap(rng.choice(fam[f]), PF[f]), hap(b, pc), f, X[rng.choice(io)] < 0); z = x == 1
            if kind[0] == "e": l = z & (rng.random(nS) < loss); x[l] = 2 * rng.integers(0, 2, l.sum())
            else: l = z & bad & (rng.random(nS) < .5); x[l] = np.where(np.arange(nS) % 2 == 0, 0, 2)[l]
            v.append(features(x, f))
        K = np.array(K1); mu, sd = SIM1.mean(0), SIM1.std(0); T = LAB1[cKDTree((SIM1 - mu) / sd).query((tf(np.array(v)) - mu) / sd, 80)[1]]; pr = np.column_stack([(T == k).mean(1) for k in K1]); cl = np.where(pr.max(1) >= .8, K[pr.argmax(1)], "not resolved")
        R.append((loss, kind, (cl == "unequal mixture").mean(), (cl == K1[0]).mean(), (cl == "not resolved").mean(), np.median([a[2] for a in v])))
R = pd.DataFrame(R, columns=["share_of_heterozygous_calls_lost", "lost_allele", "called_unequal_mixture", "called_unselfed_cross", "not_resolved", "median_non_family_homozygous"]); R.round(4).to_csv(os.path.join(RES, f"allele_loss_simulations{TAG}.csv"), index=False); print(R.round(3).to_string(index=False))
m = H.index[H.history == "unequal mixture"]; print("observed, unequal mixtures: median share of non-family alleles in homozygous state", H.loc[m, "non_family_homozygous"].median().round(3), ", non-family alleles found relative to a full genome", H.loc[m, "relative_to_full_genome"].median().round(3))
# is the non-family allele missed at the same SNPs in every mixture?
S2 = S.reindex(m); S2 = S2[S2.donor_family.notna()]; D_ = []
for l, r in S2.iterrows(): a, b, x = FX[r.family], FX[r.donor_family], X[row[l]]; i = np.where((a >= 0) & (b >= 0) & (a != b) & (x >= 0))[0]; D_ += [(l, j, b[j], x[j] == 1) for j in i]
D_ = pd.DataFrame(D_, columns=["line", "snp", "source_allele", "found"]); print("mixtures with a named source:", D_.line.nunique(), "| source allele found when it is the reference", D_[D_.source_allele == 0].found.mean().round(3), "or the alternative allele", D_[D_.source_allele == 2].found.mean().round(3))

# ---- 3. a small number of shared sources -----------------------------------------------------
U = out[out.source == "non-family alleles, source not identified"]; iu = np.array([row[l] for l in U.index]); ff = list(U.family); rel = H.relative_to_full_genome[U.index].clip(.1, 1).values
Fm = np.array([FX[f] for f in ff]); al = 2 - Fm
def sharing(D):   # share of the non-family alleles of one line that a line from another family carries, better direction
    n = len(D); nf = (Fm >= 0) & (D >= 0) & (D != Fm); R = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            if ff[i] == ff[j]: continue
            s = nf[i] & (Fm[j] >= 0) & (Fm[j] != al[i]) & (D[j] >= 0)
            if s.sum() >= 25: R[i, j] = nf[j][s].mean()
    v = np.fmax(R, R.T)[np.triu_indices(n, 1)]; v = v[np.isfinite(v)]; return len(v), np.median(v), np.quantile(v, .95), (v > .8).mean()
n_, md, q95, o80 = sharing(X[iu]); R = [("observed", "", "", n_, md, q95, o80, np.nan)]
for m in (0, 1, 2, 3, 5, 8):
    for hist in ("no selfing", "one selfing", "two selfings", "unequal mixture"):
        v = []
        for _ in range(20):
            src = [hap(rng.choice(clean), pc) for _ in range(max(m, 1))]; D = []
            for f, w in zip(ff, rel):
                a = hap(rng.choice(fam[f]), PF[f]); b = src[rng.integers(m)] if m else hap(rng.choice(clean), pc)
                if hist == "unequal mixture": b = np.where((a != b) & (rng.random(nS) > w), a, b)
                for _ in range({"one selfing": 1, "two selfings": 2}.get(hist, 0)): a, b = gamete(a, b), gamete(a, b)
                D.append((a + b).astype(np.int8))
            v.append(sharing(np.array(D)))
        v = np.array(v); R.append(("simulated", m if m else "independent", hist, int(v[:, 0].mean()), v[:, 1].mean(), v[:, 2].mean(), v[:, 3].mean(), v[:, 3].min()))
R = pd.DataFrame(R, columns=["data", "shared_sources", "history", "pairs", "median_sharing", "q95_sharing", "pairs_above_80pct", "lowest_of_20_runs"])
R.round(4).to_csv(os.path.join(RES, f"shared_sources{TAG}.csv"), index=False); print(R.round(4).to_string(index=False))
