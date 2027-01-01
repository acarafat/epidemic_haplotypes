"""r vs m per branch, coloured by clonal-group status.
Each point is one Gubbins per-branch row; internal/terminal is taken from the node label,
and clonal-group status from the branch's descendant taxon set."""
import re, collections
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, "src/02_analysis/recombination")
from figstyle import use_vector_style, save_figure
use_vector_style()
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

# descendant taxa per node: GFF gives parent->child edges, completed by union over children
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
            u = frozenset().union(*(child_taxa[c] for c in cs))
            if child_taxa.get(p) != (child_taxa.get(p, frozenset()) | u):
                child_taxa[p] = child_taxa.get(p, frozenset()) | u
pbs["kset"] = pbs.node.map(lambda n: frozenset(child_taxa[n] - DROP))
b = pbs[pbs.kset.apply(len) > 0].copy()
b["type"] = np.where(b.node.str.startswith("Node_"), "internal", "terminal")
def status(k):
    for g, mem in CG.items():
        if k == mem: return "CG stem"
        if k <= mem: return "within CG"
    return "non-CG"
b["cat"] = b.kset.apply(status)
b["root_adjacent"] = b.node.isin(ROOT_NODES)
b["r_m"] = b.r / b.m.where(b.m > 0)
b.drop(columns="kset").to_csv(O + "per_branch_CG_status.csv", index=False)

nz = b[(b.m > 0) & ~b.root_adjacent]
w, n, s = nz[nz.cat == "within CG"], nz[nz.cat == "non-CG"], nz[nz.cat == "CG stem"]
p = stats.mannwhitneyu(w.r_m, n.r_m)[1]
print(b.groupby("cat").agg(branches=("r", "size"), r=("r", "sum"), m=("m", "sum"), blocks=("blocks", "sum"))
        .assign(pooled_r_m=lambda d: (d.r / d.m).round(3)).to_string())
print(f"\nwithin CG n={len(w)} median r/m={w.r_m.median():.2f} | non-CG n={len(n)} median={n.r_m.median():.2f} | MW p={p:.3g}")
print(f"CG stem n={len(s)} median r/m={s.r_m.median():.2f}; vs non-CG p={stats.mannwhitneyu(s.r_m, n.r_m)[1]:.2f}")

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(6.2, 5.6))
STYLE = {"non-CG": ("#9e9e9e", 22, .75, 2), "CG stem": ("#0072B2", 46, .95, 3), "within CG": ("#D55E00", 46, .95, 4)}
for cat, (c, sz, al, z) in STYLE.items():
    for ty, mk in (("terminal", "o"), ("internal", "^")):
        d = b[(b.cat == cat) & (b.type == ty)]
        ax.scatter(d.m, d.r, s=sz, marker=mk, c=c, alpha=al, lw=.4, edgecolors="white", zorder=z)
x = np.array([0.7, 3e4])
ax.plot(x, x, ":", c="#333", lw=1, zorder=1)
ax.plot(x, 10 * x, "--", c="#333", lw=1, zorder=1)
ax.text(2.6e4, 3.9e4, "r/m = 1", fontsize=8.5, ha="right", rotation=36)
ax.text(2.4e3, 3.6e4, "r/m = 10", fontsize=8.5, ha="right", rotation=36)
ax.set_xscale("symlog", linthresh=1); ax.set_yscale("symlog", linthresh=1)
ax.set(xlim=(-0.35, 4e4), ylim=(-0.35, 6e4),
       xlabel="m — SNPs outside recombination", ylabel="r — SNPs within recombination")
ax.set_title("Recombination vs mutation per branch", fontsize=11.5, pad=10)
h = [plt.Line2D([], [], ls="", marker="o", ms=7, c=STYLE[k][0], label=l) for k, l in
     (("non-CG", "non-CG branches"), ("CG stem", "CG stem branches"), ("within CG", "within-CG branches"))]
h += [plt.Line2D([], [], ls="", marker=m, ms=7, c="#555", mfc="none", label=t)
      for t, m in (("terminal", "o"), ("internal", "^"))]
ax.legend(handles=h, fontsize=8, frameon=False, loc="upper left", handletextpad=.4, borderpad=.1)
ax.text(.012, .022, "axes are symlog; branches with r = 0 or m = 0 are plotted at zero",
        transform=ax.transAxes, fontsize=7, c="#777")
ax.text(.97, .06, f"within CG  r/m = {w.r.sum()/w.m.sum():.2f}  (median {w.r_m.median():.2f})\n"
                  f"non-CG     r/m = {n.r.sum()/n.m.sum():.2f}  (median {n.r_m.median():.2f})\n"
                  f"Mann–Whitney p = {p:.1e}",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8, linespacing=1.5,
        bbox=dict(fc="white", ec="#ddd", pad=5))
save_figure(fig, O + "fig_rm_CGvsNonCG", dpi=300)
