"""Clonal groups (CGs) vs the rest of ANI2, using Gubbins per-branch counts on the pruned tree."""
import re, collections
import numpy as np, pandas as pd, dendropy, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys; sys.path.insert(0, "src/02_analysis/recombination")
from figstyle import use_vector_style, save_figure
use_vector_style()
from scipy import stats

D = "data/gubbins/ANI_2/"
TREE, GFF = D + "gubbins_out2.final_tree.tre", D + "gubbins_out2.recombination_predictions.gff"
PBS, FA = D + "gubbins_out2.per_branch_statistics.csv", D + "gubbins_out2.filtered_polymorphic_sites.fasta"
O = "Results/recombination/"
DROP = {"13LoS28_1", "CW1", "Reference"}

cg_txt = """CG1 19AcAm205.1.1 19AcAm205.2.1 19AcAm209.2.1 19AcAm211.5.1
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
CG16 19AcS181.1.1 19AcS181.3.1"""
CG = {l.split()[0]: l.split()[1:] for l in cg_txt.splitlines()}
cg_of = {t: g for g, ts in CG.items() for t in ts}
iso = pd.read_csv(O + "per_isolate.csv", dtype={"cluster": str})
cl_of = dict(zip(iso.isolate, iso.cluster))

# ---- Gubbins counts keyed by descendant set (pruned); merged branches summed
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
for t in set(cl_of) | DROP: child_taxa.setdefault(t, frozenset([t]))
for _ in range(200):
    for p, cs in kids.items():
        if p not in child_taxa and all(c in child_taxa for c in cs):
            child_taxa[p] = frozenset().union(*(child_taxa[c] for c in cs))
pbs["key"] = pbs.node.map(lambda n: frozenset(child_taxa[n] - DROP))
pbs = pbs[~pbs.node.isin(DROP) & (pbs.key.apply(len) > 0)]
G = {}
for k, row in pbs.iterrows():
    d = G.setdefault(row.key, dict(r=0, m=0, blocks=0, bp=0))
    for c in d: d[c] += row[c]
G = {k: pd.Series(v) for k, v in G.items()}

tree = dendropy.Tree.get(path=TREE, schema="newick", preserve_underscores=True, rooting="force-rooted")
tree.prune_taxa_with_labels(list(DROP)); tree.suppress_unifurcations()
def key(nd): return frozenset(l.taxon.label for l in nd.leaf_iter())
def edge(nd):
    k = key(nd); return G[k] if k in G else pd.Series(dict(r=0, m=0, blocks=0, bp=0))

# ---- SNP distances from the polymorphic-site alignment (all SNPs, incl. recombinant ones)
seqs, name = {}, None
for line in open(FA):
    line = line.strip()
    if line.startswith(">"): name = line[1:]; seqs[name] = []
    else: seqs[name].append(line)
names = [n for n in seqs if n not in DROP]
A = np.array([np.frombuffer("".join(seqs[n]).upper().encode(), dtype="S1") for n in names])
ok = np.isin(A, [b"A", b"C", b"G", b"T"])
idx = {n: i for i, n in enumerate(names)}
def dist(a, b):
    i, j = idx[a], idx[b]; v = ok[i] & ok[j]
    return int((A[i][v] != A[j][v]).sum())

rows = []
for g, mem in CG.items():
    mrca = tree.mrca(taxon_labels=mem)
    mono = key(mrca) == frozenset(mem)
    inner = [nd for nd in mrca.postorder_iter() if nd is not mrca]
    r = sum(edge(n).r for n in inner); m = sum(edge(n).m for n in inner); ev = sum(edge(n).blocks for n in inner)
    stem = edge(mrca)
    within = [dist(a, b) for i, a in enumerate(mem) for b in mem[i + 1:]]
    outside = [n for n in names if n not in mem]
    nn = min(min(dist(a, o) for o in outside) for a in mem)
    rows.append(dict(CG=g, n=len(mem), cluster=cl_of[mem[0]], monophyletic=mono,
                     within_events=int(ev), within_r=int(r), within_m=int(m),
                     within_maxSNP_all=max(within), stem_events=int(stem.blocks), stem_r=int(stem.r), stem_m=int(stem.m),
                     stem_r_m=round(stem.r / stem.m, 2) if stem.m else np.nan, nearest_nonCG_SNP=nn,
                     genome_pct_rec=round(iso.set_index("isolate").loc[mem, "genome_pct_recombinant"].mean(), 1)))
cgt = pd.DataFrame(rows)
cgt.to_csv(O + "clonal_groups_summary.csv", index=False)
print(cgt.to_string(index=False))

# ---- rest: terminal branches of non-CG isolates
term = []
for leaf in tree.leaf_node_iter():
    t = leaf.taxon.label; e = edge(leaf)
    term.append(dict(isolate=t, CG=cg_of.get(t, "none"), r=e.r, m=e.m, events=e.blocks))
term = pd.DataFrame(term); rest = term[term.CG == "none"]
rho_rest = rest.events.sum() / rest.m.sum()
print(f"\nnon-CG terminal branches: n={len(rest)}, median m={rest.m.median()}, pooled r/m={rest.r.sum()/rest.m.sum():.2f}, events/m={rho_rest:.3f}")
W = cgt[["within_events", "within_r", "within_m"]].sum()
exp_ev = rho_rest * W.within_m
print(f"within all CGs: m={W.within_m}, r={W.within_r}, events={W.within_events}; expected events at non-CG rate={exp_ev:.1f}; "
      f"Poisson P(X<=obs)={stats.poisson.cdf(W.within_events, exp_ev):.3g}, P(X>=obs)={stats.poisson.sf(W.within_events-1, exp_ev):.3g}")
print(f"pooled within-CG r/m = {W.within_r/W.within_m:.2f}; mean SNPs/event within CG = {W.within_r/W.within_events:.1f}")
stem_rm = cgt.stem_r / cgt.stem_m
print("stem r/m median", stem_rm.median(), "| non-CG terminal r/m median", (rest.r / rest.m).median(),
      "| MW", stats.mannwhitneyu(stem_rm, rest.r / rest.m))
iso["is_CG"] = iso.isolate.isin(cg_of)
print("genome % recombinant, CG vs not (medians):", iso.groupby("is_CG").genome_pct_recombinant.median().to_dict(),
      stats.mannwhitneyu(*[iso[iso.is_CG == k].genome_pct_recombinant for k in (True, False)]))
# nearest-neighbour distance for non-CG isolates, for contrast
nn_rest = [min(dist(a, o) for o in names if o != a) for a in rest.isolate]
print("nearest-neighbour SNPs: CG members max within", cgt.within_maxSNP_all.max(),
      "| non-CG isolates median NN", np.median(nn_rest), "min", min(nn_rest))
pd.DataFrame(dict(isolate=rest.isolate, nearest_neighbour_SNPs=nn_rest)).to_csv(O + "nonCG_nearest_neighbour.csv", index=False)

# ---- figure
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6), gridspec_kw=dict(wspace=.35))
plt.rcParams.update({"font.size": 9})
for a in ax: a.spines[["top", "right"]].set_visible(False)
a = ax[0]
a.scatter(rest.m, rest.events, s=12, c="#9a9a9a", lw=0, label="non-CG tips")
a.scatter(cgt.within_m.clip(lower=.5), cgt.within_events, s=26, c="#D55E00", lw=0, label="within CG (pooled)")
a.scatter(cgt.stem_m, cgt.stem_events, s=26, marker="^", c="#0072B2", lw=0, label="CG stem branch")
xx = np.logspace(-.3, 4.3, 50); a.plot(xx, rho_rest * xx, "k--", lw=.8)
a.set(xscale="symlog", yscale="symlog", xlabel="m (SNPs outside recombination)", ylabel="Recombination events",
      title="A  Events vs mutations")
a.legend(frameon=False, fontsize=7)
a = ax[1]
order = cgt.sort_values("nearest_nonCG_SNP")
a.barh(order.CG, order.nearest_nonCG_SNP, color="#0072B2", alpha=.8, label="to nearest non-member")
a.barh(order.CG, order.within_maxSNP_all, color="#D55E00", label="max within group")
a.axvline(np.median(nn_rest), c="#555", ls="--", lw=.8)
a.text(np.median(nn_rest), 15.6, "median NN,\nnon-CG isolates ", fontsize=6.5, c="#555", va="bottom", ha="right")
a.set(xscale="symlog", xlabel="Pairwise SNPs (all polymorphic sites)", title="B  Clonal vs neighbour distance")
a.tick_params(axis="y", labelsize=7); a.set_ylim(-.6, 17.4); a.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(.45, -.2), ncol=2)
a = ax[2]
d = [iso[iso.is_CG].genome_pct_recombinant, iso[~iso.is_CG].genome_pct_recombinant]
a.boxplot(d, widths=.5, showfliers=False)
for k, v in enumerate(d):
    a.scatter(np.random.default_rng(k).normal(k + 1, .07, len(v)), v, s=8, c=["#D55E00", "#9a9a9a"][k])
a.set(xticks=[1, 2], xticklabels=["CG members", "others"], ylabel="% genome in ≥1 recombination block",
      title="C  Recombinant ancestry")
save_figure(fig, O + "clonal_groups", dpi=220)
