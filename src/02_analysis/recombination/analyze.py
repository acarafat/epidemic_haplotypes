"""ANI2 Gubbins recombination summary.
r = SNPs inside recombination blocks (GFF snp_count), m = point mutations (final_tree branch length,
which Gubbins scales to substitutions). Three isolates are pruned before analysis."""
import re, sys, collections
import numpy as np, pandas as pd, dendropy
from scipy import stats

D = "data/gubbins/ANI_2/"
TREE = D + "gubbins_out2.final_tree.tre"
GFF = D + "gubbins_out2.recombination_predictions.gff"
OUT = "Results/recombination/"
GENOME_LEN = 8178443
DROP = {"13LoS28_1", "CW1", "Reference"}

clusters = {
 "1.1": "05LoS23R7_12 05LoS23_10 09LoS35_1 09LoS36_1 09LoS36_3 09LoS40_3 11LoS14_2 11LoS28_4 11LoS28_6 19AcARN282.3.1 19AcAm128.1.1 19AcAm128.2.1 19AcAm129.2.1 19AcAm129.3.1 19AcAm185.3.1 19AcAm205.1.1 19AcAm205.2.1 19AcAm206.2.1 19AcAm209.1.1 19AcAm209.2.1 19AcAm211.3.1 19AcAm211.5.1 19AcAm40.3.1 19AcAm40.6.1 19AcAm41.3.1 19AcAm43.3.1 19AcD266.1.1 19AcD266.3.1 19AcGLB102.2.2 19AcGLB196.2.1 19AcGLB197.3.1 19AcGLB198.1.2 19AcGLB198.2.2 19AcGLB232.1.1 19AcPa283.1.1 19AcPa285.2.1 19AcS121.1.1 19AcS123.1.1 19AcS136.2.1 19AcS142.2.1 19AcS142.3.1 19AcS181.1.1 19AcS181.3.1 19AcS183.2.1 19AcS183.3.1 19AcS217.3.1 19AcS307.1.1 19AcS309.1.1 19AcS312.3.1 19AcS313A.1.1 19AcS313A.2.1 19AcS313B.1.1 19AcS397Asp.3.1 19AcS398Asp.1.1 19AcS398Asp.2.1 19AcS398sp.3.1 19AcS5.2.1 19AcS5.6.1 CW7",
 "1.2": "05LoS16R1_16 05LoS1_4 05LoS21R6_43 05LoS22_10 05LoS23_11 05LoS3_1 05LoS7_4 05LoS8_14 11LoS13_1 11LoS18_3 11LoS20_1 11LoS21_3 11LoS34_10 11LoS34_4 11LoS34_6 11LoS7_1 11LoS8_1 19AcARN268.1.1 19AcARN268.3.1 19AcARN282.2.1 19AcARN300.2.1 19AcAm127.1.1 19AcAm127A.1.1 19AcAm127A.2.1 19AcD271.1.1 19AcGLB102.2.1 19AcGLB103.2.1 19AcHe316.1.1 19AcHe317.2.1 19AcNV334.1.1 19AcPa284.3.1 19AcPa285.1.1 19AcS179.2.1 19AcS180A.1.1 19AcS182.1.1 19AcS295.2.1 19AcS307.2.1 19AcS308.2.1 19AcS311.1.1 19AcS312.2.1 CW1 CW9 Reference",
 "1.3": "09LoS42_2 09LoS43_2 11LoS17_12 11LoS34_2 13LoS28_1 13LoS98_3 19AcAM290.1.1 19AcAM290.2.1 19AcAm208.2.1 19AcAm208.3.1 19AcD280.2.1 19AcPa144.2.1 19AcPa146.2.1 19AcPa147.3.1 19AcPa151.1.1 19AcPa151.2.1 19AcPa151A.1.1 19AcPa283.2.1 19AcPa284.1.2 19AcS11.1.1 19AcS11.2.1 CW10 CW11",
 "1.4": "11LoS15_1 19AcAm184.3.1 19AcGLBFCO1.1.1 19AcPa174.1.2 19AcPa177.2.2 19AcPa178.2.1 19AcS179.1.1",
}
cl_of = {t: c for c, s in clusters.items() for t in s.split()}

# ---- tree
tree = dendropy.Tree.get(path=TREE, schema="newick", preserve_underscores=True, rooting="force-rooted")
all_taxa = {l.taxon.label for l in tree.leaf_node_iter()}
assert all_taxa == set(cl_of), (all_taxa ^ set(cl_of))
tree.prune_taxa_with_labels(list(DROP))
tree.suppress_unifurcations()  # merges sister branch with parent, summing lengths
keep = {l.taxon.label for l in tree.leaf_node_iter()}
print("taxa after pruning:", len(keep))

branches = {}
for nd in tree.preorder_node_iter():
    if nd.parent_node is None:
        continue
    desc = frozenset(l.taxon.label for l in nd.leaf_iter())
    cs = {cl_of[t] for t in desc}
    branches[desc] = dict(
        type="terminal" if nd.is_leaf() else "internal",
        label=nd.taxon.label if nd.is_leaf() else f"clade({len(desc)})",
        n_desc=len(desc),
        category=("cluster " + cs.pop()) if len(cs) == 1 else "between-cluster",
        m=nd.edge.length or 0.0, r=0, n_events=0, rec_bp=0, node=nd)

# ---- GFF events
ev_rows, unmatched, dropped_only = [], 0, 0
with open(GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        start, end, attr = int(f[3]), int(f[4]), f[8]
        taxa = set(re.search(r'taxa="([^"]*)"', attr).group(1).split())
        snps = int(re.search(r'snp_count="(\d+)"', attr).group(1))
        t2 = frozenset(taxa - DROP)
        if not t2:
            dropped_only += 1
            continue
        b = branches.get(t2)
        if b is None:
            unmatched += 1
            continue
        b["r"] += snps; b["n_events"] += 1; b["rec_bp"] += end - start + 1
        ev_rows.append(dict(start=start, end=end, length=end - start + 1, snps=snps,
                            n_taxa=len(t2), type=b["type"], category=b["category"]))
print(f"events kept {len(ev_rows)}, on dropped-only branches {dropped_only}, unmatched {unmatched}")
ev = pd.DataFrame(ev_rows)
ev.to_csv(OUT + "events_filtered.csv", index=False)

bt = pd.DataFrame([{k: v for k, v in b.items() if k != "node"} | {"taxa": " ".join(sorted(d))}
                   for d, b in branches.items()])
bt["r_m"] = bt.r / bt.m.where(bt.m > 0.5)  # ratio undefined on near-zero branches
bt.sort_values(["category", "type", "r"], ascending=[True, True, False]).to_csv(OUT + "per_branch.csv", index=False)

def summ(df, name):
    R, M = df.r.sum(), df.m.sum()
    return dict(group=name, branches=len(df), events=int(df.n_events.sum()), r_SNPs=int(R),
                m_SNPs=round(M, 1), r_m=round(R / M, 3) if M else np.nan,
                rho_theta=round(df.n_events.sum() / M, 4) if M else np.nan,
                mean_event_len_bp=round(df.rec_bp.sum() / max(df.n_events.sum(), 1)))

rows = [summ(bt, "ALL ANI2"), summ(bt[bt.type == "internal"], "all internal"),
        summ(bt[bt.type == "terminal"], "all terminal"),
        summ(bt[bt.category == "between-cluster"], "between-cluster (backbone)")]
for c in sorted(clusters):
    sub = bt[bt.category == "cluster " + c]
    rows += [summ(sub, f"cluster {c} (within)"),
             summ(sub[sub.type == "internal"], f"cluster {c} internal"),
             summ(sub[sub.type == "terminal"], f"cluster {c} terminal")]
summary = pd.DataFrame(rows)
summary.to_csv(OUT + "summary_by_group.csv", index=False)
print(summary.to_string(index=False))

# ---- per-isolate: root-to-tip and terminal-branch values; genome fraction touched by recombination
ev_by_branch = collections.defaultdict(list)
with open(GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t")
        t2 = frozenset(set(re.search(r'taxa="([^"]*)"', f[8]).group(1).split()) - DROP)
        if t2 in branches:
            ev_by_branch[t2].append((int(f[3]), int(f[4])))

def union_bp(iv):
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(iv):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    return tot + (cur_e - cur_s + 1 if cur_e is not None else 0)

iso = []
for leaf in tree.leaf_node_iter():
    t = leaf.taxon.label
    r = m = 0; ivs = []; nd = leaf
    while nd.parent_node is not None:
        d = frozenset(l.taxon.label for l in nd.leaf_iter())
        r += branches[d]["r"]; m += branches[d]["m"]; ivs += ev_by_branch[d]
        nd = nd.parent_node
    tb = branches[frozenset([t])]
    iso.append(dict(isolate=t, cluster=cl_of[t], path_r=r, path_m=round(m, 1),
                    path_r_m=round(r / m, 3), genome_pct_recombinant=round(100 * union_bp(ivs) / GENOME_LEN, 2),
                    terminal_r=tb["r"], terminal_m=round(tb["m"], 1), terminal_events=tb["n_events"],
                    terminal_r_m=round(tb["r"] / tb["m"], 3) if tb["m"] > 0.5 else np.nan))
iso = pd.DataFrame(iso).sort_values(["cluster", "isolate"])
iso.to_csv(OUT + "per_isolate.csv", index=False)
print(iso.groupby("cluster")[["path_r_m", "genome_pct_recombinant", "terminal_r", "terminal_m", "terminal_events"]].median())

# terminal branches are independent of each other -> valid for a between-cluster test
g = [iso[iso.cluster == c].terminal_events.values for c in sorted(clusters)]
print("Kruskal-Wallis, terminal-branch event counts by cluster:", stats.kruskal(*g))
g = [iso[iso.cluster == c].terminal_r.values for c in sorted(clusters)]
print("Kruskal-Wallis, terminal-branch recombinant SNPs by cluster:", stats.kruskal(*g))
tt = bt[(bt.type == "terminal") & (bt.m > 0.5)]
ti = bt[(bt.type == "internal") & (bt.m > 0.5)]
print("Mann-Whitney r/m internal vs terminal:", stats.mannwhitneyu(ti.r_m, tt.r_m))
print("Spearman terminal r vs m:", stats.spearmanr(tt.r, tt.m))

# ---- genome-wide hotspots: per 10 kb window, number of events and number of branches touching it
W = 10000
nw = GENOME_LEN // W + 1
cov_all = np.zeros(nw); cov_int = np.zeros(nw); cov_term = np.zeros(nw)
for s, e, ty in ev[["start", "end", "type"]].itertuples(index=False):
    sl = slice(s // W, e // W + 1)
    cov_all[sl] += 1
    (cov_int if ty == "internal" else cov_term)[sl] += 1
win = pd.DataFrame(dict(start=np.arange(nw) * W + 1, end=np.minimum((np.arange(nw) + 1) * W, GENOME_LEN),
                        events=cov_all, internal=cov_int, terminal=cov_term))
thr = win.events.mean() + 3 * win.events.std()
win["hotspot"] = win.events > thr
win.to_csv(OUT + "windows_10kb.csv", index=False)
# merge adjacent hotspot windows into regions
reg, cur = [], None
for r_ in win[win.hotspot].itertuples():
    if cur and r_.start == cur["end"] + 1:
        cur["end"] = r_.end; cur["max_events"] = max(cur["max_events"], r_.events)
    else:
        cur and reg.append(cur); cur = dict(start=r_.start, end=r_.end, max_events=r_.events)
cur and reg.append(cur)
reg = pd.DataFrame(reg)
if len(reg):
    reg["length_kb"] = (reg.end - reg.start + 1) / 1000
reg.to_csv(OUT + "hotspot_regions.csv", index=False)
print(f"hotspot threshold {thr:.1f} events/10kb (mean {win.events.mean():.1f}); regions:")
print(reg.sort_values("max_events", ascending=False).head(20).to_string(index=False))
