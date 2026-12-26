# Source families with supervised fastmixture, and source DNA along chromosomes with Beagle and FLARE
# Usage: python ancestry_programs.py <input folder> <results folder> <work folder> <beagle.jar> <flare.jar> [fastmixture program]
# Needs plink-style output only from this script; Java 11 or later runs Beagle 5.5 and FLARE 0.6.1
import sys, os, re, gzip, subprocess
import numpy as np, pandas as pd
INP, RES, WK, BEAGLE, FLARE = sys.argv[1:6]; FM = sys.argv[6] if len(sys.argv) > 6 else "fastmixture"
BEAGLE, FLARE = os.path.abspath(BEAGLE), os.path.abspath(FLARE); os.makedirs(WK, exist_ok=True)
def read(f): return pd.read_csv(os.path.join(INP, f), dtype={"genotype": str})
def geno(d): x = np.array([[int(c) for c in g] for g in d.genotype], np.int8); x[x == 9] = -1; return x
def run(c): subprocess.run(c, cwd=WK, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
L, SIM, MP = read("cimmyt_genotypes.csv"), read("simulated_crosses.csv"), pd.read_csv(os.path.join(INP, "snp_map.csv"))
S = pd.read_csv(os.path.join(RES, "cimmyt_line_sources.csv")).set_index("line")
ref = L[L.family.notna()]; test = L[L.line.isin(S.index[S.source.str.startswith("non-family")])]; fams = sorted(ref.family.unique(), key=lambda s: int(s[1:]))

# ---- fastmixture: families as references, heterozygous lines and simulated crosses as unknowns -----------------
hets = L[L.heterozygosity > .05]; D = pd.concat([ref[["line", "genotype"]], hets[["line", "genotype"]], SIM[["line", "genotype"]]]); X = geno(D)
label = [fams.index(f) + 1 for f in ref.family] + [0] * (len(hets) + len(SIM))
code = np.where(X == 2, 0, np.where(X == 1, 2, np.where(X == 0, 3, 1))).astype(np.uint8)   # PLINK 1 binary codes
pad = -len(D) % 4; c = np.vstack([code, np.zeros((pad, code.shape[1]), np.uint8)]).T.reshape(code.shape[1], -1, 4)
with open(f"{WK}/adm.bed", "wb") as o: o.write(bytes([0x6c, 0x1b, 1])); o.write((c * np.array([1, 4, 16, 64], np.uint8)).sum(2).astype(np.uint8).tobytes())
open(f"{WK}/adm.fam", "w").write("".join(f"{l} {l} 0 0 0 -9\n" for l in D.line))
open(f"{WK}/adm.bim", "w").write("".join(f"{r.chr}\t{r.snp}\t{r.cM}\t{r.bp}\tG\tA\n" for r in MP.itertuples()))
open(f"{WK}/adm.lab", "w").write("".join(f"{k}\n" for k in label))
run([FM, "--bfile", "adm", "--K", str(len(fams)), "--threads", "2", "--seed", "1", "--supervised", "adm.lab", "--out", "fm", "--iter", "1000"])
Q = pd.DataFrame(np.loadtxt(f"{WK}/fm.K{len(fams)}.s1.Q"), columns=fams); Q = Q.iloc[len(ref):]; Q.index = list(D.line)[len(ref):]
own = pd.concat([test.set_index("line").own_family, SIM.set_index("line").own_family])
Q = Q.loc[list(test.line) + list(SIM.line)]; own = own.reindex(Q.index); rest = Q.copy()
for l in Q.index: rest.loc[l, own[l]] = -1
o = np.sort(rest.values, 1); T = pd.DataFrame({"own_family": own, "fastmixture_source": rest.idxmax(1), "share": o[:, -1], "ratio_to_next": o[:, -1] / np.maximum(o[:, -2], 1e-3)}); T.index.name = "line"
R = T.loc[test.line].join(test.set_index("line")[["likelihood_donor", "likelihood_margin"]])
R["both_methods_agree"] = (R.likelihood_margin > 20) & (R.fastmixture_source == R.likelihood_donor); R.round(4).to_csv(os.path.join(RES, "cimmyt_lines_fastmixture.csv"))
Z = T.loc[SIM.line].join(SIM.set_index("line")[["true_donor", "donor_type", "cross_type"]]); Z.round(4).to_csv(os.path.join(RES, "simulated_crosses_fastmixture.csv"))
k = Z.donor_type == "family"; u = k & (Z.ratio_to_next > 1.5) & (Z.share > .05)
print("lines traced by both methods:", R.both_methods_agree.sum(), "| simulated crosses, source right:", round((Z.fastmixture_source == Z.true_donor)[k].mean(), 3))

# ---- Beagle and FLARE: copies from the own family and from the source family ---------------------------------------
keep = ~MP.duplicated(["chr", "bp"]).values; m = MP[keep]; gt = {0: "0/0", 1: "0/1", 2: "1/1", -1: "./."}
def vcf(d, f, hom):
    x = geno(d)[:, keep]; x = np.where(hom & (x == 1), -1, x)
    with open(f"{WK}/{f}", "w") as o:
        o.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + "\t".join(d.line) + "\n")
        for j, r in enumerate(m.itertuples()): o.write("\t".join([str(r.chr), str(r.bp), r.snp, "A", "G", ".", "PASS", ".", "GT"] + [gt[v] for v in x[:, j]]) + "\n")
tr = R[R.both_methods_agree]; vcf(ref, "ref0.vcf", True); vcf(L[L.heterozygosity > .05], "stu0.vcf", False)
open(f"{WK}/map.txt", "w").write("".join(f"{r.chr} {r.snp} {r.cM} {r.bp}\n" for r in m.itertuples()))
run(["java", "-Xmx4g", "-jar", BEAGLE, "gt=ref0.vcf", "map=map.txt", "out=ref", "seed=1"])
run(["java", "-Xmx4g", "-jar", BEAGLE, "gt=stu0.vcf", "ref=ref.vcf.gz", "map=map.txt", "impute=false", "out=stu", "seed=1"])
out = []
for l, r in tr.iterrows():
    open(f"{WK}/panel.txt", "w").write("".join(f"{a} {b}\n" for a, b in zip(ref.line, ref.family) if b in (r.own_family, r.likelihood_donor))); open(f"{WK}/line.txt", "w").write(l + "\n")
    run(["java", "-Xmx2g", "-jar", FLARE, "ref=ref.vcf.gz", "ref-panel=panel.txt", "gt=stu.vcf.gz", "gt-samples=line.txt", "map=map.txt", "out=line", "array=true", "min-maf=0.0", "gen=2", "em=false", "seed=1"])
    rows, names = [], {}
    for t in gzip.open(f"{WK}/line.anc.vcf.gz", "rt"):
        if t.startswith("##ANCESTRY"): names = {int(b): a for a, b in re.findall(r"(\w+)=(\d+)", t.split("<")[1])}
        if t[0] == "#": continue
        p = t.split(); f = dict(zip(p[8].split(":"), p[9].split(":"))); rows.append(((names[int(f["AN1"])] == r.likelihood_donor) + (names[int(f["AN2"])] == r.likelihood_donor), f["GT"] in ("0|1", "1|0")))
    n, h = np.array(rows).T; s = [(n == k).mean() for k in range(3)]; h2 = h[n == 2].mean() if (n == 2).any() else 1
    pat = "one source copy" if s[1] >= .6 else "mostly source family" if s[2] >= .6 and h2 < .1 else "scattered" if s[0] >= .6 else "not clear"
    out.append((l, r.own_family, r.likelihood_donor, *np.round(s, 3), pat))
A = pd.DataFrame(out, columns=["line", "family", "source_family", "share_no_source_copy", "share_one_source_copy", "share_two_source_copies", "pattern"]); A.to_csv(os.path.join(RES, "local_ancestry_by_line.csv"), index=False); print(A.pattern.value_counts().to_dict())
