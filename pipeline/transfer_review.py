"""12C post-hoc paired model comparison and maps of observed support."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
import rasterio

from pipeline.drivers_models import SEED
from pipeline.validation_grid import validation_grid

INK = "#18384d"
GREEN = "#087571"
ORANGE = "#b84d2c"


def paired(df):
    results = []
    for (year, sector), d in df.groupby(["year","sector"]):
        gain = abs(d.RF_full-d.target)-abs(d.OLS_ndmi-d.target)
        for size in (5000, 10000):
            region = d.x//size*10000+d.y//size
            by = gain.groupby(region).agg(["size","sum"])
            ix = np.random.default_rng(SEED+size).integers(len(by),size=(2000,len(by)))
            ratios = by["sum"].values[ix].sum(1)/by["size"].values[ix].sum(1)
            lo, hi = np.quantile(ratios,[.025,.975])
            results.append({"year": year, "sector": sector, "width":size, "n":len(d),
                            "regions":len(by),"linear_wins":(by["sum"] > 0).sum(),
                            "gain":gain.mean(),"lo":lo,"hi":hi})
    return pd.DataFrame(results)


def persistence(df):
    """Compare the same centres only. No temperature-dependent sample selection."""
    rows = []
    for sector, g in df.groupby("sector"):
        common = g[g.year==2022].merge(g[g.year==2026], on=["x","y","region"], validate="1:1")
        for region, d in [(-1,common), *common.groupby("region")]:
            for model in ("RF_full","OLS_ndmi"):
                x = d[model+"_x"] - d.target_x
                y = d[model+"_y"] - d.target_y
                rows.append({"sector":sector,"model":model,"region":region,"n":len(x),
                             "mae22":x.abs().mean(),"mae26":y.abs().mean(),
                             "bias22":x.mean(),"bias26":y.mean(),
                             "r":x.corr(y) if len(x)>=30 and x.std()>0 and y.std()>0 else None,
                             "both_under_1":int(((x < -1) & (y < -1)).sum()),
                             "both_over_1":int(((x > 1) & (y > 1)).sum())})
    return pd.DataFrame(rows)


def maps(folder, context):
    fig = plt.figure(figsize=(11.6,10.9), facecolor="white")
    fig.text(.055,.947,"Maputo   /   Temperatura de superfície", weight="bold", color=INK, fontsize=20)
    fig.text(.055,.907,"Junho–Agosto    •    Medianas sazonais diurnas    •    Random Forest completo    •    Grelha de 100 m",
             color=INK, fontsize=11)
    palette = LinearSegmentedColormap.from_list("lst",["#17467c","#42a6ad","#f7eec0","#ed8b48","#a52228"])
    for i, title in enumerate(["Landsat observada", "LST reconstruída", "Erro da reconstrução"]):
        fig.text(.227+.291*i,.855,title,ha="center",fontsize=12,color=INK,weight="bold")
    for j, year in enumerate([2022,2026]):
        bottom = .505-j*.36
        fig.text(.041,bottom+.16,str(year),rotation=90,weight="bold",color=INK,fontsize=16,va="center")
        with rasterio.open(folder/f"surface_{year}.tif") as f:
            bounds = np.array(context.grid.extent)/1000
            for i in range(3):
                ax = fig.add_axes([.088+.291*i,bottom,.278,.33])
                ax.set_facecolor("#f7f9fa")
                ax.imshow(np.ma.masked_where(~context.land, context.land),cmap=ListedColormap(["#bbc3c8"]),
                          extent=bounds,interpolation="nearest")
                err = i==2
                im = ax.imshow(f.read(i+1, masked=True),extent=bounds,interpolation="nearest",
                               cmap="RdBu_r" if err else palette,vmin=-3 if err else 21,vmax=3 if err else 32)
                ax.set(xlim=(443,471),ylim=(7112,7146),xticks=[],yticks=[])
                if i==0:
                    ax.text(444,7143.5,"Norte",color=INK,weight="bold",fontsize=9)
                    ax.text(461,7115,"KaTembe",color=INK,weight="bold",fontsize=9)
                if j==1 and i==0:
                    ax.plot([444.5,449.5],[7140,7140],lw=2,color=INK)
                    ax.text(447,7140.6,"5 km",ha="center",fontsize=8,color=INK)
                for spine in ax.spines.values():
                    spine.set_visible(False)
                if j==1 and i!=1:
                    cb = fig.add_axes([.694,.098,.23,.012] if err else [.133,.098,.48,.012])
                    fig.colorbar(im,cax=cb,orientation="horizontal",extend="both",
                                 ticks=[-3,-2,-1,0,1,2,3] if err else [21,23,25,27,29,31,32])
                    cb.tick_params(labelsize=9)
                    cb.set_xlabel("Estimada menos observada (°C)" if err else "Temperatura de superfície (°C)",fontsize=9)
    fig.text(.055,.018,"Cinzento = terra sem avaliação. Norte no topo. UTM 36S. Escalas comuns aos dois anos. "
             "Os extremos das escalas incluem valores além dos limites.",fontsize=8.5,color=INK)
    fig.savefig(folder/"maps.png",dpi=150)
    plt.close(fig)


def diagnostics(folder):
    scores = pd.read_csv(folder/"scores.csv").query("scale=='relative' and model=='RF_full'")
    blocks = pd.read_csv(folder/"intervals.csv").query("model=='RF_full'")
    curves = pd.read_csv(folder/"variogram.csv")
    fig, (left,right) = plt.subplots(1,2,figsize=(12.7,5.9))
    fig.subplots_adjust(top=.73,bottom=.28,left=.13,right=.966,wspace=.33)
    fig.text(.045,.907,"Maputo   /   Onde se concentram os erros?",weight="bold",fontsize=19,color=INK)
    fig.text(.045,.832,"Temperatura relativa    •    Random Forest completo    •    Junho–Agosto",color=INK,fontsize=11)
    left.set_title("A    Erro médio absoluto e intervalo de 95%",loc="left",weight="bold",color=INK,fontsize=11,pad=13)
    right.set_title("B    Semivariograma dos erros",loc="left",weight="bold",color=INK,fontsize=11,pad=13)
    rows = [("NORTH",2022),("NORTH",2026),("SOUTH",2022),("SOUTH",2026)]
    labels = []
    for i,(sector,year) in enumerate(rows):
        name = ("Norte" if sector=="NORTH" else "KaTembe")+" "+str(year)
        labels.append(name)
        color = ORANGE if sector=="NORTH" else GREEN
        s = scores[(scores.year==year)&(scores.sector==sector)].mae.item()
        for width, offset, marker in [(5000,-.13,"o"),(10000,.13,"s")]:
            b = blocks[(blocks.sector==sector)&(blocks.year==year)&(blocks.width==width)].iloc[0]
            left.plot([b.mae_lo,b.mae_hi],[i+offset]*2,c=color,lw=2)
            left.scatter(s,i+offset,c=color,marker=marker,s=45,zorder=3,
                         label=str(width//1000)+" km" if not i else None)
        g = curves[(curves.year==year)&(curves.sector==sector)]
        right.plot(g.mean_m/1000,g.gamma,ls="-" if year==2026 else "--",color=color,label=name,lw=2)
    left.set(yticks=range(4),yticklabels=labels,ylim=(3.5,-.5),xlabel="MAE (°C)")
    right.set(xlim=(0,10),ylim=(0,None),xlabel="Distância entre centros (km)",ylabel="Semivariância (°C²)")
    for ax in (left,right):
        ax.grid(color="#e5ecef",axis="x" if ax is left else "both")
        ax.set_axisbelow(True)
        ax.tick_params(length=0,labelsize=9,pad=5)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}".replace(".",",")))
        ax.legend(loc="upper center",bbox_to_anchor=(.5,-.20),ncol=2,frameon=False,fontsize=9)
    right.yaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}".replace(".",",")))
    fig.text(.045,.035,"A   Reamostragem por blocos de 5 e 10 km.     B   Pares de células observadas em classes de distância de 100 m.",
             fontsize=9.5,color=INK)
    fig.savefig(folder/"diagnostics.png",dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    root = Path.cwd()
    folder = root/"results/stage12c"
    df = pd.read_csv(folder/"evaluated.csv.gz")
    paired(df).to_csv(folder/"linear_comparison.csv",index=False)
    persistence(df).to_csv(folder/"persistence.csv",index=False)
    maps(folder, validation_grid(root))
    diagnostics(folder)
