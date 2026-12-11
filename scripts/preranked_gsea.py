from pathlib import Path
import json
import pandas as pd
import numpy as np
import gseapy as gp
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "outputs" / "analysis"
F = ROOT / "outputs" / "figures"
ann = json.loads((ROOT / "data" / "mygene_annotations.json").read_text(encoding="utf-8"))
term_to_genes={}; term_names={}
for a in ann:
    gid=str(a.get("query")); go=a.get("go",{}) if isinstance(a.get("go"),dict) else {}
    bp=go.get("BP",[])
    if isinstance(bp,dict): bp=[bp]
    for t in bp:
        term=t.get("id"); name=t.get("term",term)
        if term:
            term_to_genes.setdefault(term,set()).add(gid);term_names[term]=name
gene_sets={f"{term} | {term_names[term]}":sorted(gs) for term,gs in term_to_genes.items() if 10<=len(gs)<=500}

all_res=[]
for path in sorted(A.glob("DE_*.csv")):
    comparison=path.stem.replace("DE_","")
    de=pd.read_csv(path).dropna(subset=["stat"])
    ranks=de[["gene_id","stat"]].drop_duplicates("gene_id").sort_values("stat",ascending=False)
    pre=gp.prerank(rnk=ranks,gene_sets=gene_sets,min_size=10,max_size=500,permutation_num=1000,weight=1.0,seed=42,threads=4,outdir=None,verbose=False)
    res=pre.res2d.copy(); res["comparison"]=comparison; all_res.append(res)
gsea=pd.concat(all_res,ignore_index=True)
gsea.to_csv(A/"GSEA_GO_BP_all_comparisons.csv",index=False)

gsea["FDR q-val"]=pd.to_numeric(gsea["FDR q-val"],errors="coerce")
gsea["NES"]=pd.to_numeric(gsea["NES"],errors="coerce")
top=gsea[gsea["FDR q-val"]<.05].copy()
top["absNES"]=top.NES.abs(); top=top.sort_values(["comparison","absNES"],ascending=[True,False]).groupby("comparison").head(3)
if len(top):
    top["label"]=top.comparison+" | "+top.Term.str.split(" \\| ",regex=True).str[-1]
    top=top.sort_values("NES")
    fig,ax=plt.subplots(figsize=(11,9)); colors=np.where(top.NES>0,"#D55E00","#0072B2")
    ax.barh(top.label,top.NES,color=colors);ax.axvline(0,color="black",lw=.8);ax.set_xlabel("Normalized enrichment score (NES)");ax.set_title("Exploratory preranked GSEA: top GO terms per comparison (FDR < 0.05)");sns.despine();fig.tight_layout();fig.savefig(F/"GSEA_top_terms.png",dpi=300,bbox_inches="tight");plt.close(fig)
print({"rows":len(gsea),"fdr_lt_0.05":int((gsea['FDR q-val']<.05).sum()),"comparisons":gsea.comparison.nunique()})
