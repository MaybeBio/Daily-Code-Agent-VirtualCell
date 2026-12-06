"""Stage 68.1 (first pass) — does the guide's strand change knockdown or response?

Reads data/proc/stage68_targets.tsv (src.stage68_guides). Per target, n_anti /
n_sense = guides whose RNA is complementary / identical to a mature transcript.
The RT artifact predicts, for antisense guides only: deeper apparent knockdown
in 10x 3' data (K562 gwps; fold_expr from the screen's own bulk obs) and, at
equal apparent knockdown, less transcriptome response (energy test p < 0.05).
Sense guides sit in the same place relative to the TSS, so antisense − sense
separates strand from position. H1 (10x Flex, no RT) is the negative control.

    python -m src.stage68_check
"""
import numpy as np, pandas as pd, h5py
import statsmodels.formula.api as smf
t=pd.read_csv("data/proc/stage68_targets.tsv",sep="\t")
t["key"]=t.gene+"_"+t.transcript
t["cls"]=t.n_anti.astype(int).astype(str)
# ---- K562 gwps (10x 3')
h=h5py.File('data/raw/replogle2022/K562_gwps_raw_bulk_01.h5ad','r');o=h['obs']
gt=[x.decode() for x in o['gene_transcript'][:]]
K=pd.DataFrame(dict(key=["_".join(x.split("_")[1:3]) for x in gt], fold=o['fold_expr'][:], ctrl=o['control_expr'][:], p=o['energy_test_p_value'][:]))
K=K.merge(t[["key","cls","n_sense"]],on="key",how="inner")
K=K[(K.ctrl>0.25)].copy()   # expressed enough to read a knockdown
K["l2f"]=np.log2(K.fold.clip(0.02)); K["lc"]=np.log10(K.ctrl); K["resp"]=(K.p<0.05).astype(int)
print("gwps n",len(K), K.cls.value_counts().to_dict())
print("median log2 fold by class:",K.groupby("cls").l2f.median().round(3).to_dict())
print(smf.ols("l2f ~ lc + C(cls)",K).fit().summary().tables[1])
K["kd"]=(K.fold<0.5).astype(int)
print("frac fold<0.5 by class:",K.groupby("cls").kd.mean().round(3).to_dict())
print("responded | KD by class:",K[K.kd==1].groupby("cls").resp.mean().round(3).to_dict())
r=smf.logit("resp ~ l2f + lc + C(cls)",K[K.kd==1]).fit(disp=0); print(r.summary().tables[1])
# ---- H1 Flex
d=np.load("data/proc/bulk_profiles_h1.npz",allow_pickle=True)
genes=list(map(str,d["genes"])); gi={x:i for i,x in enumerate(genes)}; L=d["logfc"]; cm=d["ctrl_mean"]
expr=cm>0.5
rows=[]
for k,p in enumerate(map(str,d["perts"])):
    if p not in gi: continue
    j=gi[p]; m=expr.copy(); m[j]=False
    rows.append(dict(gene=p, self=L[k,j], ctrl=cm[j], resp=np.sqrt(np.mean(L[k,m]**2)), n=d["n_cells"][k]))
H=pd.DataFrame(rows)
tp=t.sort_values("transcript").drop_duplicates("gene")   # P1P2 sorts first
H=H.merge(tp[["gene","cls"]],on="gene"); H=H[H.ctrl>0.25]; H["lc"]=np.log10(H.ctrl); H["ln"]=np.log10(H.n)
print("\nH1 n",len(H),H.cls.value_counts().to_dict())
print("median self by class:",H.groupby("cls").self.median().round(3).to_dict())
print(smf.ols("self ~ lc + C(cls)",H).fit().summary().tables[1])
print(smf.ols("np.log(resp) ~ self + lc + ln + C(cls)",H).fit().summary().tables[1])
# ---- paired
P=H.merge(K.assign(gene=K.key.str.split("_").str[0]).drop_duplicates("gene")[["gene","l2f"]],on="gene")
P["gap"]=P.l2f-P.self
print("\npaired n",len(P),"gwps-H1 self gap by class:",P.groupby("cls").gap.median().round(3).to_dict())
print(smf.ols("gap ~ lc + C(cls)",P).fit().summary().tables[1])

print("\n==== strand vs position, with essentiality (K562 gwps) ====")
ge=pd.read_csv("data/raw/depmap/gene_effect_26Q1.csv",index_col=0)
ess=ge.mean(0); ess.index=[c.split(" (")[0] for c in ess.index]
ess=ess[~ess.index.duplicated()]
K["gene"]=K.key.str.split("_").str[0]
K=K.merge(t[["key","n_anti"]].rename(columns={"n_anti":"na"}),on="key")
K["ns"]=K.n_sense.astype(int); K["na"]=K.na.astype(int)
K["ess"]=K.gene.map(ess); KK=K.dropna(subset=["ess"])
print("n",len(KK))
for f in ["l2f ~ lc + ess + na + ns", ]:
    print(smf.ols(f,KK).fit().summary().tables[1])
r=smf.logit("resp ~ l2f + lc + ess + na + ns",KK[KK.kd==1]).fit(disp=0); print(r.summary().tables[1])
r=smf.logit("resp ~ l2f + lc + ess + na + ns",KK[(KK.kd==1)&(KK.ess>-0.3)]).fit(disp=0); print("non-essential only n=",((KK.kd==1)&(KK.ess>-0.3)).sum()); print(r.summary().tables[1])
print("\n==== contrast antisense - sense ====")
o=smf.ols("l2f ~ lc + ess + na + ns",KK).fit(); print("KD depth:",o.t_test("na - ns = 0").summary_frame().round(3).to_string())
r=smf.logit("resp ~ l2f + lc + ess + na + ns",KK[KK.kd==1]).fit(disp=0); print("response|KD:",r.t_test("na - ns = 0").summary_frame().round(3).to_string())
full=smf.logit("resp ~ l2f + lc + ess + na + ns",KK[KK.kd==1]).fit(disp=0); red=smf.logit("resp ~ l2f + lc + ess",KK[KK.kd==1]).fit(disp=0)
print("pseudo-R2 with/without guide class:",round(full.prsquared,4),round(red.prsquared,4))
