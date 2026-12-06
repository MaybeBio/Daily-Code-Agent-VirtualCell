#!/usr/bin/env python3
"""Create publication-style static figures from recorded result files only."""
from __future__ import annotations
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from novae_lab.metrics import align_labels

OUT=ROOT/"results/figures"
OUT.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":"white","axes.titleweight":"medium","axes.labelcolor":"#27313b","xtick.color":"#4b5563","ytick.color":"#4b5563","pdf.fonttype":42,"ps.fonttype":42})
COLORS=["#147d92","#d28b45","#963e65","#49689d"]


def save(fig,name):
    fig.savefig(OUT/f"{name}.png",dpi=220,bbox_inches="tight")
    fig.savefig(OUT/f"{name}.pdf",bbox_inches="tight")
    plt.close(fig)


def controls():
    df=pd.read_csv(ROOT/"results/controls/metrics.csv")
    spatial=df[(df.batch_strength==.6)&(df.method.str.startswith("spatial_mean")|df.method.eq("PCA_slide_scale"))]
    fig,axes=plt.subplots(1,3,figsize=(13.1,3.9),constrained_layout=True)
    items=[("ari","Overall domain recovery","ARI"),("rare_f1_oracle_mapping","Rare-domain recovery","F1 after global label matching"),("boundary_accuracy_oracle_mapping","Boundary preservation","Boundary accuracy after matching")]
    for ax,(metric,title,label) in zip(axes,items):
        for i,rare in enumerate(sorted(spatial.rare_fraction.unique())):
            s=spatial[spatial.rare_fraction==rare].groupby("hops")[metric].agg(["mean","std"])
            ax.errorbar(s.index,s["mean"],yerr=s["std"],color=COLORS[i],marker="o",lw=2,capsize=3,label=f"{rare:.0%} rare domain")
        ax.set(title=title,xlabel="Mean aggregation steps (0 = expression PCA)",ylabel=label,ylim=(-.05,1.05),xticks=[0,1,2,4,8])
        ax.grid(axis="y",alpha=.15)
    axes[0].legend(frameon=False,fontsize=8,loc="lower left")
    fig.suptitle("Neighborhood scale in a controlled simulator",fontsize=14)
    fig.supxlabel("Three simulation seeds; 1,728 cells per run; technical effect 0.6. Rare fraction is within the last slide.",fontsize=9,color="#555d66")
    save(fig,"controls_scale_sweep")

    center=df[(df.batch_strength==.6)&(df.rare_fraction==.05)]
    m=center.groupby("method")[["ari","edge_agreement"]].agg(["mean","std"])
    names={"PCA_global_scale":"Global PCA", "PCA_slide_scale":"PCA after slide scaling", "spatial_mean_1hop":"Mean 1 step", "spatial_mean_2hop":"Mean 2 steps", "spatial_mean_4hop":"Mean 4 steps", "spatial_mean_8hop":"Mean 8 steps", "shuffled_graph_2hop":"Shuffled graph"}
    fig,ax=plt.subplots(figsize=(8.4,5.1),constrained_layout=True)
    offsets={"PCA_global_scale":(-120,6),"PCA_slide_scale":(-145,-8),"spatial_mean_1hop":(-155,22),"spatial_mean_2hop":(-112,43),"spatial_mean_4hop":(14,18),"spatial_mean_8hop":(14,-20),"shuffled_graph_2hop":(12,12)}
    for method,row in m.iterrows():
        color="#b55748" if method=="PCA_global_scale" else "#85919d" if method=="shuffled_graph_2hop" else "#147d92"
        x,y=row[("edge_agreement","mean")],row[("ari","mean")]
        ax.errorbar(x,y,xerr=row[("edge_agreement","std")],yerr=row[("ari","std")],fmt="o",ms=7,color=color,capsize=3)
        ax.annotate(names[method],(x,y),xytext=offsets[method],textcoords="offset points",fontsize=9,arrowprops={"arrowstyle":"-","lw":.7,"color":"#9ba1a7"},color=color)
    ax.set(xlabel="Fraction of neighboring cells with the same predicted label",ylabel="Agreement with true domains (ARI)",xlim=(.22,1.1),ylim=(-.05,1.07),title="A smooth map can still separate technical batches")
    ax.grid(alpha=.15)
    fig.supxlabel("Controlled simulator; rare fraction 5%, technical effect 0.6; mean ± SD over three seeds. Edge agreement is not FIDE.",fontsize=8.5,color="#555d66")
    save(fig,"controls_continuity_vs_truth")

    example=np.load(ROOT/"results/controls/example.npz",allow_pickle=False)
    xy,y,slide=example["xy"],example["y"],example["slide"]
    methods=["truth","PCA_global_scale","PCA_slide_scale","spatial_mean_2hop","spatial_mean_8hop"]
    labels={"truth":"True domains",**names}
    fig,axes=plt.subplots(3,len(methods),figsize=(13.4,7.0),constrained_layout=True)
    from matplotlib.colors import ListedColormap
    cmap=ListedColormap(["#3d7e9c","#d3ab55","#57a48c","#a74369"])
    for j,method in enumerate(methods):
        pred=y if method=="truth" else align_labels(y,example[f"pred_{method}"])[0]
        for s in range(3):
            ax=axes[s,j];ids=slide==s
            ax.scatter(xy[ids,0],xy[ids,1],c=pred[ids],cmap=cmap,vmin=0,vmax=3,s=10,lw=0)
            ax.set_aspect("equal");ax.set_xticks([]);ax.set_yticks([])
            ax.spines[["bottom","left"]].set_visible(False)
            if s==0:ax.set_title(labels[method],fontsize=10)
            if j==0:ax.set_ylabel(f"Slide {s+1}"+(" (rare domain)" if s==2 else ""),fontsize=10)
    fig.suptitle("A fixed example: all methods see the same counts and cells",fontsize=14)
    fig.supxlabel("Prespecified seed 0, rare fraction 5%, technical effect 0.6. Colors use one global oracle label matching per method.",fontsize=9,color="#555d66")
    save(fig,"controls_spatial_example")


def mini():
    path=ROOT/"results/mini/metrics.csv"
    if not path.exists():return
    # The grid aggregator owns its schema. This function intentionally skips
    # rather than guessing if the run table has not yet been finalized.


if __name__=="__main__":
    controls()
    mini()
    print(OUT)
