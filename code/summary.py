import matplotlib.pyplot as plt
import pandas as pd

def main(out):
    df=pd.read_csv("data/phenotype-study/endpoints.csv")
    key=["Contact Energy","Chemotaxis Lambda","Proliferative Probability"]
    assert df["Scan Iteration"].is_unique and not df[key].isna().any().any()
    m=df.groupby("Phenotype").agg(runs=("Scan Iteration","size"),fingers=("Fingers","median"),
        single_defects=("Single Defects","median"),detached=("Detached Cells","median"),clusters=("Clusters","median"))
    m["share_pct"]=100*m.runs/len(df)
    m.to_csv(out/"summary.csv")
    proportions=df.groupby(key+["Phenotype"]).size().rename("observations").reset_index()
    proportions["share"]=proportions.observations/proportions.groupby(key).observations.transform("sum")
    proportions.to_csv(out/"frequencies.csv",index=False)
    print(len(df),"runs over",len(df[key].drop_duplicates()),"unique settings")
    fig,axs=plt.subplots(1,3,figsize=(10.6,4),sharey=True)
    for ax,c,t in zip(axs,["fingers","detached","clusters"],["Fingers","Detached cells","Clusters"]):
        b=ax.barh(m.index,m[c],color=["#3f6685","#0b746e","#90aabd","#bd632e"])
        ax.bar_label(b,padding=4,fmt="%g")
        ax.set_xlim(0,m[c].max()*1.42)
        ax.spines[["right","top","left"]].set_visible(False)
        ax.set_title(t,loc="left",weight="bold")
    fig.suptitle("Median endpoint measurements by assigned phenotype",color="#173450",weight="bold")
    fig.tight_layout()
    fig.savefig(out/"phenotypes.png",dpi=140)
    plt.close(fig)
