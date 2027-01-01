import pandas as pd
rows = """CG1 19AcAm205.1.1 SR A.americanus Other
CG1 19AcAm205.2.1 SR A.americanus Other
CG1 19AcAm209.2.1 SR A.americanus Other
CG1 19AcAm211.5.1 SR A.americanus Other
CG2 19AcAm127.1.1 HR A.americanus Other
CG2 19AcAm127A.1.1 HR A.americanus Other
CG2 19AcAm127A.2.1 HR A.americanus Other
CG3 19AcS179.2.1 BCR A.strigosus K1_R3_I1_G1
CG3 19AcS180A.1.1 BCR A.strigosus K1_R3_I1_G1
CG3 19AcS182.1.1 BCR A.strigosus K1_R3_I1_G1
CG4 19AcS183.2.1 BCR A.strigosus K1_R1_I1_G1
CG4 19AcS183.3.1 BCR A.strigosus K1_R1_I1_G1
CG4 19AcS217.3.1 SR A.strigosus K1_R1_I1_G1
CG5 11LoS14_2 CLA A.strigosus K1_R1_I1_G1
CG5 11LoS28_4 CLA A.strigosus Other
CG6 05LoS1_4 BMR A.strigosus K1_R1_I1_G1
CG6 05LoS23_11 BMR A.strigosus K1_R1_I1_G1
CG7 11LoS34_10 YUC A.strigosus Other
CG7 11LoS34_6 YUC A.strigosus Other
CG8 19AcAM290.1.1 SCI A.americanus Other
CG8 19AcAM290.2.1 SCI A.americanus Other
CG9 05LoS23R7_12 BMR A.strigosus K1_R1_I1_G1
CG9 05LoS23_10 BMR A.strigosus Other
CG10 19AcAm41.3.1 MLR A.americanus K1_R1_I1_G1
CG10 19AcAm43.3.1 MLR A.americanus K1_R1_I1_G1
CG11 19AcGLB196.2.1 BCR A.glaber Other
CG11 19AcGLB197.3.1 BCR A.glaber Other
CG12 19AcGLB198.1.2 BCR A.glaber K1_R1_I1_G1
CG12 19AcGLB198.2.2 BCR A.glaber K1_R1_I1_G1
CG13 19AcPa174.1.2 BCR A.parviflorus Other
CG13 19AcS179.1.1 BCR A.strigosus Other
CG14 19AcPa283.1.1 SCI A.parviflorus Other
CG14 19AcPa285.2.1 SCI A.parviflorus Other
CG15 19AcS11.1.1 GP A.strigosus K1_R1_I3_G1
CG15 19AcS11.2.1 GP A.strigosus K1_R1_I3_G1
CG16 19AcS181.1.1 BCR A.strigosus K1_R1_I1_G1
CG16 19AcS181.3.1 BCR A.strigosus K1_R1_I1_G1"""
d = pd.DataFrame([l.split() for l in rows.splitlines()],
                 columns=["CG", "strain", "site", "host", "epidemic"])
d["prefix"] = d.strain.str.extract(r'^(\d{2})')
g = d.groupby("CG", sort=False).agg(
    n=("strain", "size"),
    sites=("site", lambda s: "/".join(sorted(set(s)))),
    n_sites=("site", lambda s: s.nunique()),
    hosts=("host", lambda s: "/".join(sorted(set(s)))),
    n_hosts=("host", lambda s: s.nunique()),
    prefixes=("prefix", lambda s: "/".join(sorted(set(s)))),
    n_prefix=("prefix", lambda s: s.nunique()),
    epidemic=("epidemic", lambda s: "/".join(sorted(set(s)))))
print(g.to_string())
print("\ngroups spanning >1 site :", list(g[g.n_sites > 1].index))
print("groups spanning >1 host  :", list(g[g.n_hosts > 1].index))
print("groups spanning >1 name prefix:", list(g[g.n_prefix > 1].index))
print("\nsite usage:"); print(d.site.value_counts().to_string())
print("\nmixed epidemic designation within a group:", list(g[g.epidemic.str.contains("/")].index))
g.to_csv("Results/recombination/clonal_group_metadata.csv")
