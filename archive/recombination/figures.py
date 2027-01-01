import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, "src/02_analysis/recombination")
from figstyle import use_vector_style, save_figure
use_vector_style()

O = "Results/recombination/"
b = pd.read_csv(O + "per_branch_GUBBINS_pruned.csv"); s = pd.read_csv(O + "summary_by_group_GUBBINS.csv")
w = pd.read_csv(O + "windows_10kb.csv"); iso = pd.read_csv(O + "per_isolate.csv", dtype={"cluster": str})
COL = {"cluster 1.1": "#0072B2", "cluster 1.2": "#E69F00", "cluster 1.3": "#009E73",
       "cluster 1.4": "#CC79A7", "between-cluster": "#7f7f7f"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(11, 8))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.8], hspace=0.38, wspace=0.32)

# A: r vs m per branch
ax = fig.add_subplot(gs[0, 0])
bb = b[b.m > 0.5]
for cat, c in COL.items():
    for ty, mk in (("terminal", "o"), ("internal", "^")):
        d = bb[(bb.category == cat) & (bb.type == ty)]
        ax.scatter(d.m, d.r + 1, s=16, marker=mk, c=c, alpha=.75, lw=0)
x = np.logspace(0, 4.1, 50)
for k, ls in ((1, ":"), (10, "--")):
    ax.plot(x, k * x, ls, c="k", lw=.8); ax.text(x[-12], k * x[-12] * 1.4, f"r/m={k}", fontsize=7)
ax.set(xscale="log", yscale="log", xlabel="m: SNPs outside recombination", ylabel="r: SNPs in recombination (+1)",
       title="A  Recombination vs mutation per branch", ylim=(0.8, 5e4))
h = [plt.Line2D([], [], ls="", marker="s", c=c, label=k) for k, c in COL.items()]
h += [plt.Line2D([], [], ls="", marker=m, c="k", mfc="none", label=t) for t, m in (("terminal", "o"), ("internal", "^"))]
ax.legend(handles=h, fontsize=6.5, frameon=False, loc="upper left")

# B: r/m internal vs terminal by cluster
ax = fig.add_subplot(gs[0, 1])
cl = ["1.1", "1.2", "1.3", "1.4"]
xi = np.arange(len(cl))
vi = [s.loc[s.group == f"cluster {c} internal", "r_m"].item() for c in cl]
vt = [s.loc[s.group == f"cluster {c} terminal", "r_m"].item() for c in cl]
ax.bar(xi - .2, vi, .4, color=[COL["cluster " + c] for c in cl], label="internal")
ax.bar(xi + .2, vt, .4, color=[COL["cluster " + c] for c in cl], alpha=.45, hatch="//", label="terminal")
bk = s.loc[s.group.str.startswith("between"), "r_m"].item()
ax.axhline(bk, c="#7f7f7f", ls="--", lw=.8); ax.text(3.45, bk + .6, "backbone", fontsize=7, ha="right", c="#555")
ax.set(xticks=xi, xticklabels=cl, xlabel="Cluster", ylabel="r/m (pooled over branches)",
       title="B  r/m: internal vs terminal branches")
ax.legend(frameon=False, fontsize=7)

# C: genome fraction ever recombinant on root-to-tip path
ax = fig.add_subplot(gs[0, 2])
data = [iso[iso.cluster == c].genome_pct_recombinant for c in cl]
bp = ax.boxplot(data, widths=.55, patch_artist=True, showfliers=False)
for p, c in zip(bp["boxes"], cl):
    p.set_facecolor(COL["cluster " + c]); p.set_alpha(.5)
for k, (d, c) in enumerate(zip(data, cl)):
    ax.scatter(np.random.default_rng(k).normal(k + 1, .07, len(d)), d, s=8, c=COL["cluster " + c])
ax.set(xticks=range(1, 5), xticklabels=cl, xlabel="Cluster", ylabel="% genome in ≥1 recombination block",
       title="C  Genome affected, root-to-tip")

# D: genome-wide event density
ax = fig.add_subplot(gs[1, :])
mb = (w.start + w.end) / 2e6
ax.fill_between(mb, 0, w.internal, color="#444", step="mid", lw=0, label="internal branches")
ax.fill_between(mb, w.internal, w.events, color="#bbb", step="mid", lw=0, label="terminal branches")
thr = w.events.mean() + 3 * w.events.std()
ax.axhline(thr, c="#D55E00", ls="--", lw=.8)
ax.text(mb.max(), thr + 4, "mean + 3 SD", color="#D55E00", fontsize=7, ha="right")
ax.set(xlabel="Reference position (Mb)", ylabel="Recombination events / 10 kb", xlim=(0, mb.max()),
       title="D  Recombination events along the genome (129 isolates)")
ax.legend(frameon=False, fontsize=7, loc="upper left")
save_figure(fig, O + "ANI2_recombination", dpi=220)
