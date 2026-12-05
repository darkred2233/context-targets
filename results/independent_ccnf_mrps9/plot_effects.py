"""Plot prespecified contrasts from the released tables and the edgeR refit."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import pandas as pd

HERE = Path(__file__).resolve().parent
ENVIRONMENTS = {"CCNF": ("IFN", "TNF"), "MRPS9": ("Tcell", "TNF")}
TITLES = {"IFN": "IFN-γ", "TNF": "TNF-α", "Tcell": "T 细胞（第一轮）"}
def plot():
    for name in ["Microsoft YaHei","Noto Sans CJK SC","Source Han Sans SC","SimHei",
                 "PingFang SC","WenQuanYi Zen Hei"]:
        if name in font_manager.get_font_names():
            plt.rcParams["font.family"] = name
            break
    else:
        raise RuntimeError("Install a Simplified Chinese font, e.g. Noto Sans CJK SC.")
    plt.rcParams["axes.unicode_minus"] = False
    e = pd.read_csv(HERE/"effects.csv").set_index(["gene","environment"])
    a = pd.read_csv(HERE/"author_crosscheck.csv")
    a = a.loc[a["replicate"].eq("A_B") & a["round"].eq(1)]
    a = a.set_index(["gene","environment"])
    blue, orange, ink, soft = "#145B78", "#BA6326", "#21353E", "#DCE5E8"
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(8.0, 4.8))
    fig.subplots_adjust(left=.12,right=.97,bottom=.23,top=.72,wspace=.15)
    fig.text(.10,.92,"CRC-09 中两种基因扰动的环境效应",fontsize=18,weight="bold",color=ink)
    fig.text(.10,.851,"与各自同期对照相比，零线上方表示富集，下方表示减少。",fontsize=10,color="#4A616B")
    for ax, (gene,envs) in zip(axes,ENVIRONMENTS.items()):
        ax.set_axisbelow(True)
        ax.grid(axis="y",color=soft,lw=.75)
        ax.axhline(0,color="#748991",lw=1.15)
        for i,env in enumerate(envs):
            row = e.loc[(gene,env)]
            est = row.log2FC
            ax.errorbar(i-.08,est,yerr=[[est-row.ci_low],[row.ci_high-est]],
                        fmt="o",color=blue,lw=2,capsize=4.5,ms=7)
            ax.scatter(i+.09,a.loc[(gene,env),"author_lfc"],marker="D",
                       color=orange,edgecolor="white",lw=.6,s=43,zorder=4)
        ax.set(title=gene,xlim=(-.52,1.49),ylim=(-1.79,2.02),
               xticks=[0,1],xticklabels=[TITLES[key] for key in envs])
        ax.title.set(weight="bold", color=ink, size=13)
        ax.yaxis.set_major_locator(MultipleLocator(.5))
        ax.spines[["top","right","bottom","left"]].set_visible(False)
        ax.tick_params(axis="both", length=0, labelsize=10, labelcolor=ink, pad=7)
    axes[0].set_ylabel(r"相对数量变化（$\log_2$ 倍数）",fontsize=10,color=ink)
    handles=[Line2D([0],[0],color=blue,marker="o",ls="-",label="原始计数重算与 95% 区间"),
             Line2D([0],[0],color=orange,marker="D",ls="",label="作者附表 S2 的点估计")]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.055),frameon=False,ncol=2,fontsize=10)
    fig.savefig(HERE/"effects.png",dpi=180,facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    plot()

