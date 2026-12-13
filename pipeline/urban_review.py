"""12A diagnostics after the primary analysis. No model training."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from pipeline.intraurban import population
from pipeline.urban_checks import collect, periods, recount
from pipeline.validation_grid import validation_grid


def conditional(data, archive):
    rows = []
    for year, (dates, temp, supported) in archive.items():
        for sector in ("NORTH", "SOUTH", "ISLAND"):
            for feature, control, labels in [("ndvi", "built", ("sparse", "mixed", "dense")),
                                             ("built", "ndvi", ("low", "middle", "high"))]:
                for label in labels:
                    allowed = data[control].to_numpy() == label
                    groups = collect(data[allowed], sector, feature)
                    v = recount(groups, dates, temp, supported)
                    rows.append({"year": year, "sector": sector, "feature": feature, "within": label,
                                 "blocks": len(v), "positive": sum(x > 0 for x in v.values()),
                                 "delta": np.median(list(v.values())) if v else None})
    return pd.DataFrame(rows)


def figure(c, data, archive, out):
    summary = pd.read_csv(out/"robustness.csv")
    shared = summary[summary.check == "common_cells_and_blocks"]
    fig = plt.figure(figsize=(13, 7), facecolor="white")
    fig.text(.047, .924, "Maputo   /   Temperatura da superfície na época fresca",
             fontsize=19, color="#173446", weight="bold")
    fig.text(.047, .873, "Junho–Agosto   ·   Landsat 8 e 9   ·   ST_QA ≤ 3 K   ·   ST_CDIST ≥ 1 km",
             fontsize=11, color="#405867")
    ax = fig.add_axes([.045, .25, .49, .51])
    ax.set_title("A    Cobertura térmica em 2025", fontsize=12, weight="bold", loc="left", pad=13)
    grid = np.full(c.land.shape, np.nan)
    grid[c.land] = archive[2025][2].astype(int)
    colors = ["#d8dee1", "#147575"]
    ax.imshow(grid, cmap=ListedColormap(colors), interpolation="nearest", extent=np.array(c.grid.extent)/1000)
    ax.set(xlim=(443, 501), ylim=(7112, 7147))
    ax.tick_params(labelsize=8, colors="#596e76")
    ax.set_facecolor("#f6f8f9")
    for x, y, name in [(462,7143,"Norte"),(457,7114,"KaTembe"),(483,7128,"KaNyaka")]:
        ax.text(x,y,name,fontsize=9,weight="bold",color="#18384c",
                bbox=dict(facecolor="white", alpha=.8, lw=0, pad=2))
    ax.set_xlabel("Coordenadas UTM 36S em km", fontsize=9)
    ax.legend(handles=[Patch(color=col, label=label) for col, label in
                       zip(colors, ["0–2 datas", "≥3 datas"])],
              ncol=2, frameon=False, loc="upper center", bbox_to_anchor=(.5, -.14))
    panel = fig.add_axes([.62, .25, .31, .51])
    panel.set_title("B    Diferença mediana por sector (°C)", fontsize=12, weight="bold", loc="left", pad=13)
    panel.axvline(0, color="#8c9a9f", lw=1)
    panel.set_axisbelow(True)
    panel.grid(axis="x", color="#e4e9eb", lw=.7)
    order = [("ndvi","SOUTH","Vegetação · KaTembe"),("ndvi","NORTH","Vegetação · Norte"),
             ("built","NORTH","Construção · Norte"),("built","SOUTH","Construção · KaTembe")]
    for y, (feature, sector, label) in enumerate(order):
        group = shared[(shared.feature == feature) & (shared.sector == sector)].sort_values("year")
        panel.text(-.32,y-.29,label+"  ·  "+str(group.blocks.iloc[0])+" blocos",
                   fontsize=10, color="#243d51", weight="bold")
        for j, (v, marker, col) in enumerate(zip(group.delta, ["s","o","^"], ["#495b99","#c65428","#087567"])):
            panel.scatter(v,y+.17*j,marker=marker,color=col,s=46,label=str(group.year.iloc[j]) if not y else None)
            panel.text(v+.075,y+.17*j,format(v,".2f").replace(".",","),va="center",fontsize=8.5,color=col)
    panel.set(yticks=[],xlim=(-.35,2.25),ylim=(3.6,-.55),xticks=[0,.5,1,1.5,2],
              xticklabels=["0","0,5","1","1,5","2"])
    panel.legend(loc="upper center",bbox_to_anchor=(.5,-.14),ncol=3,frameon=False)
    for axis in (ax,panel):
        for spine in axis.spines.values():
            spine.set_visible(False)
    fig.text(.047,.082,"Vegetação = NDVI baixo menos alto.   Construção = fracção construída alta menos baixa.   "
             "Classes fixas de 2025.", fontsize=10, color="#234556")
    fig.text(.047,.042,"B usa células elegíveis e blocos comuns aos três anos. KaNyaka não teve blocos suficientes. "
             "As diferenças são descritivas.", fontsize=9.5,color="#405867")
    fig.savefig(out/"review.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    root = Path.cwd()
    out = root/"results/stage12a"
    context = validation_grid(root)
    data, _ = population(root, context)
    archive = periods(root, context)
    conditional(data, archive).to_csv(out/"conditional.csv", mode="x", index=False)
    figure(context, data, archive, out)
