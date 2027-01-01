"""r vs m per branch: subcluster by colour, clonal-group status by marker style."""
import re, collections
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, "src/02_analysis/recombination")
from figstyle import use_vector_style, save_figure
use_vector_style()
from matplotlib.lines import Line2D
from scipy import stats

D = "data/gubbins/ANI_2/"
GFF, PBS = D + "gubbins_out2.recombination_predictions.gff", D + "gubbins_out2.per_branch_statistics.csv"
O = "Results/recombination/"
DROP = {"13LoS28_1", "CW1", "Reference"}
ROOT_NODES = {"Node_130", "Node_131", "05LoS22_10"}

CG = {l.split()[0]: frozenset(l.split()[1:]) for l in """CG1 19AcAm205.1.1 19AcAm205.2.1 19AcAm209.2.1 19AcAm211.5.1
CG2 19AcAm127.1.1 19AcAm127A.1.1 19AcAm127A.2.1
CG3 19AcS179.2.1 19AcS180A.1.1 19AcS182.1.1
CG4 19AcS183.2.1 19AcS183.3.1 19AcS217.3.1
CG5 11LoS14_2 11LoS28_4
CG6 05LoS1_4 05LoS23_11
CG7 11LoS34_10 11LoS34_6
CG8 19AcAM290.1.1 19AcAM290.2.1
CG9 05LoS23R7_12 05LoS23_10
CG10 19AcAm41.3.1 19AcAm43.3.1
CG11 19AcGLB196.2.1 19AcGLB197.3.1
CG12 19AcGLB198.1.2 19AcGLB198.2.2
CG13 19AcPa174.1.2 19AcS179.1.1
CG14 19AcPa283.1.1 19AcPa285.2.1
CG15 19AcS11.1.1 19AcS11.2.1
CG16 19AcS181.1.1 19AcS181.3.1""".splitlines()}

pbs = pd.read_csv(PBS, sep="\t")
pbs.columns = ["node", "total", "r", "m", "blocks", "bp_gaps", "cum_gaps", "bp", "cum_bp", "r_m", "rho_theta", "glen", "cf"]
child_taxa, parent_of = {}, {}
for line in open(GFF):
    if line.startswith("#"): continue
    a = line.split("\t")[8]
    p, c = re.search(r'node="([^"]*)"', a).group(1).split("->")
    child_taxa[c] = frozenset(re.search(r'taxa="([^"]*)"', a).group(1).split()); parent_of[c] = p
kids = collections.defaultdict(set)
for c, p in parent_of.items(): kids[p].add(c)
for n in pbs.node:
    if not n.startswith("Node_"): child_taxa[n] = frozenset([n])
for _ in range(300):
    for p, cs in kids.items():
        if all(c in child_taxa for c in cs):
            child_taxa[p] = child_taxa.get(p, frozenset()) | frozenset().union(*(child_taxa[c] for c in cs))

iso = pd.read_csv(O + "per_isolate.csv", dtype={"cluster": str})
cl_of = dict(zip(iso.isolate, iso.cluster))
b = pbs.copy()
b["kset"] = b.node.map(lambda n: frozenset(child_taxa[n] - DROP))
b = b[b.kset.apply(len) > 0].copy()
b["type"] = np.where(b.node.str.startswith("Node_"), "internal", "terminal")
b["subcluster"] = b.kset.apply(lambda k: (lambda s: s.pop() if len(s) == 1 else "between")({cl_of[t] for t in k}))
def status(k):
    for g, mem in CG.items():
        if k == mem: return "CG stem"
        if k <= mem: return "within CG"
    return "non-CG"
b["cg"] = b.kset.apply(status)
b["root_adjacent"] = b.node.isin(ROOT_NODES)
b["r_m"] = b.r / b.m.where(b.m > 0)
b.drop(columns="kset").to_csv(O + "per_branch_full_annotation.csv", index=False)

nz = b[(b.m > 0) & ~b.root_adjacent]
w, n = nz[nz.cg == "within CG"], nz[nz.cg == "non-CG"]
p_cg = stats.mannwhitneyu(w.r_m, n.r_m)[1]
print(b.groupby(["cg", "type"]).size().to_string())
print(b.groupby("subcluster").agg(n=("r", "size"), r=("r", "sum"), m=("m", "sum")).assign(rm=lambda d: (d.r / d.m).round(2)).to_string())

COL = {"1.1": "#0072B2", "1.2": "#E69F00", "1.3": "#009E73", "1.4": "#CC79A7", "between": "#7f7f7f"}
MK = {"terminal": "o", "internal": "^"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(7.2, 6.2))

x = np.array([0.7, 3e4])
ax.plot(x, x, ":", c="#444", lw=1, zorder=1)
ax.plot(x, 10 * x, "--", c="#444", lw=1, zorder=1)
ax.text(2.7e4, 4.2e4, "r/m = 1", fontsize=8.5, ha="right", rotation=34, c="#444")
ax.text(2.6e3, 3.9e4, "r/m = 10", fontsize=8.5, ha="right", rotation=34, c="#444")

for sc, col in COL.items():
    for ty, mk in MK.items():
        d = b[(b.subcluster == sc) & (b.type == ty)]
        s1 = d[d.cg == "non-CG"]
        ax.scatter(s1.m, s1.r, s=30, marker=mk, c=col, alpha=.8, lw=.3, edgecolors="white", zorder=2)
        s2 = d[d.cg == "CG stem"]
        ax.scatter(s2.m, s2.r, s=58, marker=mk, c=col, lw=1.4, edgecolors="#111", zorder=4)
        s3 = d[d.cg == "within CG"]
        ax.scatter(s3.m, s3.r, s=52, marker=mk, facecolors="none", lw=1.7, edgecolors=col, zorder=4)

ax.set_xscale("symlog", linthresh=1); ax.set_yscale("symlog", linthresh=1)
ax.set(xlim=(-0.35, 4.5e4), ylim=(-0.35, 7e4),
       xlabel="m — SNPs outside recombination", ylabel="r — SNPs within recombination")
ax.set_title("Recombination vs mutation per branch", fontsize=12, pad=10)

leg1 = [Line2D([], [], ls="", marker="s", ms=8, c=COL[k], label=l) for k, l in
        (("1.1", "Subcluster 1.1"), ("1.2", "Subcluster 1.2"), ("1.3", "Subcluster 1.3"),
         ("1.4", "Subcluster 1.4"), ("between", "between subclusters"))]
leg2 = [Line2D([], [], ls="", marker="o", ms=7, c="#9e9e9e", mec="white", label="non-CG branch"),
        Line2D([], [], ls="", marker="o", ms=8, c="#9e9e9e", mec="#111", mew=1.4, label="CG stem branch"),
        Line2D([], [], ls="", marker="o", ms=8, mfc="none", mec="#9e9e9e", mew=1.7, label="within-CG branch"),
        Line2D([], [], ls="", marker="o", ms=7, c="#555", mfc="none", label="terminal"),
        Line2D([], [], ls="", marker="^", ms=7, c="#555", mfc="none", label="internal")]
l1 = ax.legend(handles=leg1, fontsize=8, frameon=False, loc="upper left",
               handletextpad=.4, borderpad=.1, labelspacing=.35)
ax.add_artist(l1)
ax.legend(handles=leg2, fontsize=8, frameon=False, loc="lower right", bbox_to_anchor=(1.0, .02),
          handletextpad=.5, borderpad=.1, labelspacing=.35)
ax.text(.012, .022, "axes are symlog; branches with r = 0 or m = 0 are plotted at zero",
        transform=ax.transAxes, fontsize=7, c="#777")
ax.text(.012, .085, f"within CG  r/m = {w.r.sum()/w.m.sum():.2f}\nnon-CG    r/m = {n.r.sum()/n.m.sum():.2f}\nMann–Whitney p = {p_cg:.0e}",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8, c="#333", linespacing=1.5)
save_figure(fig, O + "fig_rm_subcluster_CG", dpi=300)
