"""Plot stage 12B from public tables only."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def draw(src, output):
    match = pd.read_csv(src/"matching.csv")
    fixed = pd.read_csv(src/"fixed_reference.csv")
    mae = (fixed.mae*fixed.n).groupby([fixed.buffer, fixed.features]).sum()/fixed.groupby(
        ["buffer", "features"]).n.sum()
    ink, teal, orange, pale = "#17374c", "#08776e", "#b44a22", "#e8f0f3"
    fig = plt.figure(figsize=(13, 6.8))
    fig.text(.055,.915,"KaTembe   /   Vegetação e temperatura de superfície",
             fontsize=20, weight="bold",color=ink)
    fig.text(.055,.855,"Época fresca   ·   Junho–Agosto   ·   Dados de 2023, 2025 e 2026",fontsize=12,color=ink)
    left = fig.add_axes([.228,.28,.232,.398])
    right = fig.add_axes([.68,.28,.265,.398])
    fig.text(.055,.753,"A    Quantos blocos permitem comparar?",fontsize=12,weight="bold",color=ink)
    fig.text(.54,.753,"B    Erro do Random Forest em 2026",fontsize=12,weight="bold",color=ink)
    left.axvline(10, ls="--",color="#7c8f99",lw=1)
    labels = ["Estratos iniciais", "Condições físicas", "Físicas + NDMI", "Físicas + BSI", "Físicas + NDMI e BSI"]
    x = match[match.sector=="SOUTH"].set_index("rule").loc[
        ["stratum","physical","moisture","soil","joint"]]
    for i, row in enumerate(x.itertuples()):
        left.barh(i, row.blocks, color=teal, height=.49)
        left.text(row.blocks+.6,i,str(row.blocks),va="center",weight="bold",color=teal if row.blocks else orange)
    left.set(ylim=(4.5,-.5),xlim=(0,27),yticks=range(5),yticklabels=labels,xticks=[0,5,10,15,20,25])
    left.set_xlabel("Blocos de 2 km em 2025   ·   mínimo de 10", labelpad=11)
    names = ["base","ndvi","bsi","ndmi","spectral","full"]
    for i, name in enumerate(names):
        v, w = mae[1000,name], mae[2000,name]
        right.plot([v,w],[i,i],c="#b8c8cf",lw=2,zorder=1)
        for z, marker, col, align, caption in [(v,"o",teal,"right","1 km"),(w,"s",orange,"left","2 km")]:
            right.scatter(z,i,c=col,s=42,marker=marker,zorder=2,label=caption if i==0 else None)
            right.text(z+(-.012 if align=="right" else .012),i,format(z,".3f").replace(".",","),
                       ha=align,va="center",fontsize=9,color=col)
    right.set(yticks=range(6),yticklabels=["Base","Base + NDVI","Base + BSI","Base + NDMI",
              "Base + NDMI e BSI","Completo"], xlim=(.65,1.16),ylim=(5.5,-.5),
              xticks=[.7,.8,.9,1.,1.1],xticklabels=["0,7","0,8","0,9","1,0","1,1"])
    right.set_xlabel("Erro absoluto médio (°C)   ·   menor é melhor",labelpad=11)
    right.legend(loc="lower right",bbox_to_anchor=(1.,-.012),ncol=2,frameon=False,
                 fontsize=9,handletextpad=.1,columnspacing=.7)
    for ax in [left,right]:
        ax.tick_params(length=0,pad=7,labelcolor=ink)
        ax.grid(axis="x",color=pale)
        ax.set_axisbelow(True)
        for edge in ax.spines.values():
            edge.set_visible(False)
    fig.text(.055,.109,"A   Zero blocos significa ausência de pares suficientes. A diferença térmica fica por estimar.",
             color=ink, fontsize=10)
    fig.text(.055,.056,"B   A distância separa treino e teste. A referência térmica é fixa nesta análise suplementar. "
             "O modelo completo inclui os três índices.",color=ink,fontsize=10)
    fig.savefig(output,dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    folder = Path.cwd()/"results/stage12b"
    draw(folder, folder/"review.png")
