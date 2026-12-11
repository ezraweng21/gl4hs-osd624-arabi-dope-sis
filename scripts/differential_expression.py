from pathlib import Path
import json, math, warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from scipy.stats import hypergeom
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore", category=FutureWarning)
sns.set_theme(style="whitegrid", context="talk")

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data"
OUT = ROOT / "outputs"
ANALYSIS = OUT / "analysis"
FIG = OUT / "figures"
for p in [OUT, ANALYSIS, FIG]:
    p.mkdir(parents=True, exist_ok=True)

counts_raw = pd.read_csv(SOURCE / "OSD-624_counts.csv")
meta = pd.read_csv(SOURCE / "metadata" / "s_OSD-624.txt", sep="\t")
gene_col = counts_raw.columns[0]
sample_names = [c for c in counts_raw.columns[1:] if c in set(meta["Sample Name"])]
counts = counts_raw.set_index(gene_col)[sample_names].T.astype(int)
meta = meta.set_index("Sample Name").loc[sample_names].copy()
meta["condition"] = meta["Factor Value[Altered Gravity]"].map({"Suborbital Flight":"Flight","Ground Control":"Ground"})
meta["tissue"] = meta["Factor Value[Organism Part]"].map({"Plant Roots":"Roots","Plant Leaves":"Leaves"})
meta["phase"] = meta["Factor Value[Time]"].str.extract(r"([123])", expand=False).map({"1":"P1","2":"P2","3":"P3"})

# Match the course notebook's global filtering: total count >=50, then CV >=0.5.
gene_totals = counts.sum(axis=0)
keep_low = gene_totals >= 50
counts_low = counts.loc[:, keep_low]
cv = counts_low.std(axis=0, ddof=0) / counts_low.mean(axis=0).replace(0, np.nan)
keep_cv = cv > 0.5
counts_filt = counts_low.loc[:, keep_cv.fillna(False)]
counts_filt.to_csv(ANALYSIS / "filtered_counts.csv")
meta[["condition","tissue","phase"]].to_csv(ANALYSIS / "analysis_metadata.csv")

def bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        vals=p[ok]; order=np.argsort(vals); ranked=vals[order]; m=len(ranked)
        adj=np.minimum.accumulate((ranked*m/np.arange(1,m+1))[::-1])[::-1]
        restored=np.empty(m); restored[order]=np.minimum(adj,1.0); out[ok]=restored
    return out

def run_deseq(label, selected_samples):
    c = counts_filt.loc[selected_samples].copy()
    # Remove genes that are all-zero within a small matched contrast.
    c = c.loc[:, c.sum(axis=0) >= 10]
    m = meta.loc[selected_samples, ["condition"]].copy()
    m["condition"] = pd.Categorical(m["condition"], categories=["Ground","Flight"])
    dds = DeseqDataSet(counts=c, metadata=m, design="~condition", refit_cooks=True, n_cpus=4, quiet=True)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition","Flight","Ground"], n_cpus=4, quiet=True)
    ds.summary()
    res = ds.results_df.copy()
    res.index.name = "gene_id"
    res = res.reset_index()
    res["comparison"] = label
    res["significance"] = np.select([
        (res.padj < 0.05) & (res.log2FoldChange > 1),
        (res.padj < 0.05) & (res.log2FoldChange < -1)
    ], ["Up in flight", "Down in flight"], default="Not significant")
    res.to_csv(ANALYSIS / f"DE_{label}.csv", index=False)
    return res

results = {}
results["global"] = run_deseq("global", list(meta.index))
for tissue in ["Roots","Leaves"]:
    for phase in ["P1","P2","P3"]:
        sel = meta.index[(meta.tissue == tissue) & (meta.phase == phase)].tolist()
        key = f"{tissue.lower()}_{phase.lower()}"
        results[key] = run_deseq(key, sel)

summary_rows=[]
for key,res in results.items():
    summary_rows.append({
        "comparison":key,
        "tested_genes":len(res),
        "FDR_lt_0.05":int((res.padj<0.05).sum()),
        "FDR_lt_0.05_and_abs_log2FC_gt_1":int(((res.padj<0.05)&(res.log2FoldChange.abs()>1)).sum()),
        "FDR_lt_0.05_and_abs_log2FC_gt_2":int(((res.padj<0.05)&(res.log2FoldChange.abs()>2)).sum()),
        "up_FDR_0.05_LFC_1":int(((res.padj<0.05)&(res.log2FoldChange>1)).sum()),
        "down_FDR_0.05_LFC_1":int(((res.padj<0.05)&(res.log2FoldChange< -1)).sum())
    })
summary = pd.DataFrame(summary_rows)
summary.to_csv(ANALYSIS / "comparison_summary.csv", index=False)

# PCA from log2 CPM for stable visualization; features standardized across samples.
lib = counts_filt.sum(axis=1)
logcpm = np.log2(counts_filt.div(lib, axis=0) * 1e6 + 1)
pca = PCA(n_components=2, random_state=42)
coords = pca.fit_transform(StandardScaler().fit_transform(logcpm))
pca_df = pd.DataFrame(coords, index=logcpm.index, columns=["PC1","PC2"]).join(meta[["condition","tissue","phase"]])
pca_df.to_csv(ANALYSIS / "pca_coordinates.csv")
fig, ax = plt.subplots(figsize=(9,7))
markers={"Roots":"o","Leaves":"s"}; palette={"Flight":"#D55E00","Ground":"#0072B2"}
for (cond,tissue),sub in pca_df.groupby(["condition","tissue"]):
    ax.scatter(sub.PC1,sub.PC2,s=90,alpha=.82,c=palette[cond],marker=markers[tissue],edgecolor="white",linewidth=.8,label=f"{cond} - {tissue}")
for name,row in pca_df.iterrows(): ax.annotate(row.phase,(row.PC1,row.PC2),xytext=(4,4),textcoords="offset points",fontsize=8)
ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}% variance)")
ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}% variance)")
ax.set_title("OSD-624 PCA: tissue is the dominant source of variation")
ax.legend(frameon=True,fontsize=10); sns.despine(); fig.tight_layout(); fig.savefig(FIG/"PCA_tissue_condition_phase.png",dpi=300); plt.close(fig)

def volcano(res, title, out):
    d=res.copy(); d["neglog10padj"]=-np.log10(d.padj.clip(lower=1e-300));
    colors={"Not significant":"#999999","Up in flight":"#D55E00","Down in flight":"#0072B2"}
    fig,ax=plt.subplots(figsize=(8.4,6.5))
    for cat in ["Not significant","Down in flight","Up in flight"]:
        s=d[d.significance==cat]; ax.scatter(s.log2FoldChange,s.neglog10padj,s=12 if cat=="Not significant" else 22,c=colors[cat],alpha=.45 if cat=="Not significant" else .8,label=f"{cat} (n={len(s)})",rasterized=True)
    ax.axvline(-1,color="black",ls="--",lw=.8);ax.axvline(1,color="black",ls="--",lw=.8);ax.axhline(-math.log10(.05),color="black",ls="--",lw=.8)
    lab=d[d.significance!="Not significant"].copy(); lab["score"]=lab.neglog10padj*lab.log2FoldChange.abs(); lab=lab.nlargest(10,"score")
    texts=[ax.text(r.log2FoldChange,r.neglog10padj,r.gene_id,fontsize=7) for _,r in lab.iterrows()]
    if texts: adjust_text(texts,ax=ax,arrowprops=dict(arrowstyle="-",color="#555555",lw=.5))
    x=max(2.5,np.nanpercentile(np.abs(d.log2FoldChange),99.5)); ax.set_xlim(-x,x)
    ax.set_xlabel("log2 fold change (Flight - Ground; unshrunken)");ax.set_ylabel("-log10(BH-adjusted p-value)");ax.set_title(title);ax.legend(fontsize=8,frameon=True);sns.despine();fig.tight_layout();fig.savefig(out,dpi=300);plt.close(fig)

volcano(results["global"],"Global pooled comparison (secondary overview)",FIG/"Volcano_global.png")
for key,res in results.items():
    if key!="global": volcano(res,key.replace("_"," ").title(),FIG/f"Volcano_{key}.png")

# Comparison DEG counts plot.
fig,ax=plt.subplots(figsize=(10,5.5)); x=np.arange(len(summary));
ax.bar(x-.18,summary["up_FDR_0.05_LFC_1"],width=.36,color="#D55E00",label="Up in flight")
ax.bar(x+.18,summary["down_FDR_0.05_LFC_1"],width=.36,color="#0072B2",label="Down in flight")
ax.set_xticks(x,summary.comparison.str.replace("_","\n"));ax.set_ylabel("DEGs (FDR < 0.05, |log2FC| > 1)");ax.set_title("Differential-expression response varies by tissue and phase");ax.legend();sns.despine();fig.tight_layout();fig.savefig(FIG/"DEG_counts_by_comparison.png",dpi=300);plt.close(fig)

# Sample correlation heatmap.
corr=logcpm.T.corr();
fig,ax=plt.subplots(figsize=(10,9));sns.heatmap(corr,cmap="vlag",center=.8,vmin=.5,vmax=1,xticklabels=False,yticklabels=False,square=True,ax=ax,cbar_kws={"label":"Pearson correlation"});ax.set_title("Sample correlation after log2-CPM transformation");fig.tight_layout();fig.savefig(FIG/"Sample_correlation_heatmap.png",dpi=300);plt.close(fig)

# Reuse the annotation snapshot from the original analysis.
annotation_file = SOURCE / "mygene_annotations.json"
ann = json.loads(annotation_file.read_text(encoding="utf-8"))

ann_by={str(x.get("query")):x for x in ann}
term_to_genes={}; term_names={}; gene_info=[]
for gid,a in ann_by.items():
    gene_info.append({"gene_id":gid,"symbol":a.get("symbol",gid),"gene_name":a.get("name","")})
    bp=a.get("go",{}).get("BP",[]) if isinstance(a.get("go"),dict) else []
    if isinstance(bp,dict): bp=[bp]
    for t in bp:
        term=t.get("id"); name=t.get("term",term)
        if term:
            term_to_genes.setdefault(term,set()).add(gid);term_names[term]=name
pd.DataFrame(gene_info).drop_duplicates("gene_id").to_csv(ANALYSIS/"gene_annotations.csv",index=False)

# ORA for each comparison, up/down separately, with tested annotated genes as universe.
ora_tables=[]
for key,res in results.items():
    universe=set(res.gene_id)&set(ann_by)
    for direction,mask in [("Up",(res.padj<.05)&(res.log2FoldChange>1)),("Down",(res.padj<.05)&(res.log2FoldChange< -1))]:
        hits=set(res.loc[mask,"gene_id"])&universe; N=len(universe); n=len(hits); rows=[]
        if n:
            for term,gset in term_to_genes.items():
                gs=gset&universe; k=len(hits&gs); M=len(gs)
                if k>=2 and 5<=M<=500:
                    p=hypergeom.sf(k-1,N,M,n)
                    rows.append({"comparison":key,"direction":direction,"GO_ID":term,"Description":term_names.get(term,term),"GeneRatio":f"{k}/{n}","BgRatio":f"{M}/{N}","Count":k,"pvalue":p,"genes":"/".join(sorted(hits&gs))})
        if rows:
            df=pd.DataFrame(rows);df["p_adjust"]=bh(df.pvalue);df=df.sort_values(["p_adjust","pvalue"]);ora_tables.append(df)
ora=pd.concat(ora_tables,ignore_index=True) if ora_tables else pd.DataFrame()
ora.to_csv(ANALYSIS/"ORA_GO_BP_all_comparisons.csv",index=False)

if not ora.empty:
    top=ora[ora.p_adjust<.05].sort_values("p_adjust").drop_duplicates(["comparison","Description"]).head(15).copy()
    if len(top):
        top["score"]=-np.log10(top.p_adjust.clip(lower=1e-300));top["label"]=top.comparison+" | "+top.Description
        fig,ax=plt.subplots(figsize=(10,8)); ax.barh(top.label[::-1],top.score[::-1],color=["#D55E00" if d=="Up" else "#0072B2" for d in top.direction[::-1]]);ax.set_xlabel("-log10(BH-adjusted p-value)");ax.set_title("Top GO biological-process over-representation results");sns.despine();fig.tight_layout();fig.savefig(FIG/"ORA_top_terms.png",dpi=300,bbox_inches="tight");plt.close(fig)

print(json.dumps({"filtered_genes":counts_filt.shape[1],"samples":counts_filt.shape[0],"summary":summary.to_dict(orient="records"),"ora_rows":len(ora)},indent=2))
