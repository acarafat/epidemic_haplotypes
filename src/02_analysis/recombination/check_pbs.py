"""Compare my branch-length-based r and m with Gubbins per_branch_statistics, then
recompute group summaries from Gubbins' own counts (3 isolates pruned)."""
import re, collections, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, "src/02_analysis/recombination")

D = "data/gubbins/ANI_2/"
GFF = D + "gubbins_out2.recombination_predictions.gff"
PBS = D + "gubbins_out2.per_branch_statistics.csv"
O = "Results/recombination/"
DROP = {"13LoS28_1", "CW1", "Reference"}

import dendropy
src = open("src/02_analysis/recombination/analyze.py").read()
exec("clusters = {" + src.split("clusters = {", 1)[1].split("# ---- tree")[0])

pbs = pd.read_csv(PBS, sep="\t")
pbs.columns = ["node", "total", "r", "m", "blocks", "bp_gaps", "cum_gaps", "bp", "cum_bp", "r_m", "rho_theta", "genome_len", "clonal_frame"]

# --- recover each node's descendant taxa from GFF parent->child edges
child_taxa, parent_of = {}, {}
with open(GFF) as fh:
    for line in fh:
        if line.startswith("#"): continue
        a = line.split("\t")[8]
        p, c = re.search(r'node="([^"]*)"', a).group(1).split("->")
        child_taxa[c] = frozenset(re.search(r'taxa="([^"]*)"', a).group(1).split())
        parent_of[c] = p
leaves = set(cl_of)
for t in leaves: child_taxa.setdefault(t, frozenset([t]))
children = collections.defaultdict(set)
for c, p in parent_of.items(): children[p].add(c)
changed = True
while changed:  # nodes with no events of their own: union of children
    changed = False
    for p, cs in children.items():
        if p not in child_taxa and all(c in child_taxa for c in cs):
            child_taxa[p] = frozenset().union(*(child_taxa[c] for c in cs)); changed = True
pbs["taxa"] = pbs.node.map(child_taxa)
print("nodes without recovered taxa:", pbs[pbs.taxa.isna()].node.tolist())

# --- compare with my branch-length table
mine = pd.read_csv(O + "per_branch.csv")
mine["key"] = mine.taxa.str.split().apply(frozenset)
pbs["key"] = pbs.taxa.apply(lambda s: frozenset(s - DROP) if isinstance(s, frozenset) else None)
cmp_ = pbs.dropna(subset=["key"]).groupby("key").agg(r_g=("r", "sum"), m_g=("m", "sum")).reset_index()
cmp_ = cmp_.merge(mine[["key", "label", "type", "category", "m", "r"]], on="key", how="outer")
ok = cmp_.dropna()
print(f"branches matched {len(ok)} / mine {len(mine)}")
print("r identical on", (ok.r == ok.r_g).sum(), "branches; total r mine", ok.r.sum(), "gubbins", ok.r_g.sum())
print("m: total branch-length", round(ok.m.sum()), "vs Gubbins SNPs outside rec", ok.m_g.sum(),
      "; Spearman", stats.spearmanr(ok.m, ok.m_g)[0].round(3), "; median ratio", (ok.m_g / ok.m.where(ok.m > 5)).median().round(3))
ok.assign(m_ratio=ok.m_g / ok.m).sort_values("m_g", ascending=False).drop(columns="key").head(12).to_csv(sys.stdout, index=False)
cmp_.drop(columns="key").to_csv(O + "check_vs_gubbins.csv", index=False)

# --- recompute summaries from Gubbins counts, pruned
g = pbs[~pbs.node.isin(DROP) & pbs.key.notna()].copy()
g = g[g.key.apply(len) > 0]
g["type"] = np.where(g.key.apply(len) == 1, "terminal", "internal")
g["category"] = g.key.apply(lambda k: ("cluster " + next(iter({cl_of[t] for t in k}))) if len({cl_of[t] for t in k}) == 1 else "between-cluster")
root_nodes = {"Node_130", "Node_131", "05LoS22_10"}

def summ(df, name):
    R, M, E = df.r.sum(), df.m.sum(), df.blocks.sum()
    return dict(group=name, branches=len(df), events=int(E), r_SNPs=int(R), m_SNPs=int(M),
                r_m=round(R / M, 2), rho_theta=round(E / M, 3))
rows = [summ(g, "ALL ANI2"), summ(g[~g.node.isin(root_nodes)], "ALL excl. root branches"),
        summ(g[g.type == "internal"], "all internal"), summ(g[(g.type == "internal") & ~g.node.isin(root_nodes)], "all internal excl. root"),
        summ(g[g.type == "terminal"], "all terminal"),
        summ(g[(g.category == "between-cluster") & ~g.node.isin(root_nodes)], "between-cluster backbone excl. root")]
for c in sorted(clusters):
    s = g[g.category == "cluster " + c]
    rows += [summ(s, f"cluster {c} (within)"), summ(s[s.type == "internal"], f"cluster {c} internal"),
             summ(s[s.type == "terminal"], f"cluster {c} terminal")]
S = pd.DataFrame(rows); S.to_csv(O + "summary_by_group_GUBBINS.csv", index=False)
print(S.to_string(index=False))
g.drop(columns=["taxa", "key"]).to_csv(O + "per_branch_GUBBINS_pruned.csv", index=False)

t = g[g.type == "terminal"].copy()
t["cluster"] = t.key.apply(lambda k: cl_of[next(iter(k))])
print("KW terminal blocks by cluster:", stats.kruskal(*[t[t.cluster == c].blocks for c in sorted(clusters)]))
print("KW terminal r by cluster:", stats.kruskal(*[t[t.cluster == c].r for c in sorted(clusters)]))
gi = g[(g.type == "internal") & (g.m > 0) & ~g.node.isin(root_nodes)]; gt = g[(g.type == "terminal") & (g.m > 0)]
print("MW branch r/m internal vs terminal:", stats.mannwhitneyu(gi.r / gi.m, gt.r / gt.m), "medians", (gi.r/gi.m).median(), (gt.r/gt.m).median())
print("Spearman terminal r vs m:", stats.spearmanr(gt.r, gt.m))
