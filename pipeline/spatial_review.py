"""Figures for the scientific review. Uses the unchanged 100 m land grid."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio

from pipeline.validation_grid import validation_grid
from pipeline.experiment import save_json
from pipeline.reference_validation import sha

INK = "#153748"
GREEN = "#007973"
ORANGE = "#b13e1d"


def figure(title, subtitle, height):
    fig = plt.figure(figsize=(12, height), facecolor="white")
    fig.text(.055, .937, title, fontsize=19, weight="bold", color=INK)
    fig.text(.055, .885, subtitle, fontsize=11, color="#466577")
    return fig


def maps(out, c):
    fig = figure("Onde muda o erro da temperatura relativa?",
                 "Maputo continental e KaTembe   /   Junho a Agosto de 2024   /   Grelha de 100 m", 7.5)
    with rasterio.open(out/"relative_2024.tif") as src:
        z = src.read(masked=True)
    box = np.array(c.grid.extent)/1000
    land = np.ma.masked_where(~(c.sectors()["NORTH"] | c.sectors()["SOUTH"]), c.land)
    headings = ["Erro linear", "Erro espacial · 500 m", "Redução do erro absoluto"]
    for i, head in enumerate(headings):
        ax = fig.add_axes([.055+i*.31, .226, .27, .575])
        ax.imshow(land, extent=box, cmap=matplotlib.colors.ListedColormap(["#d1d8dd"]), interpolation="none")
        scale = 2 if i<2 else .5
        im = ax.imshow(z[3+i], extent=box, cmap="RdBu_r" if i<2 else "BrBG",
                       vmin=-scale, vmax=scale, interpolation="none")
        ax.set(xlim=(443.9,470), ylim=(7113,7145.5), xticks=[445,455,465], yticks=[7115,7125,7135,7145])
        if i:
            ax.set_yticklabels([])
        ax.set_title(head, fontsize=12, color=INK, weight="bold", pad=12)
        ax.tick_params(labelsize=8, length=0, colors=INK)
        for spine in ax.spines.values():
            spine.set_color("#b6c6ce")
        bar = fig.colorbar(im, cax=fig.add_axes([.09+i*.31,.152,.20,.015]),
                           orientation="horizontal", extend="both", ticks=[-scale,0,scale])
        bar.ax.tick_params(labelsize=9, length=2)
        bar.outline.set_visible(False)
    fig.text(.055,.067,"Erros em °C = estimativa − observação. No painel direito, verde indica melhoria e castanho indica agravamento.", color=INK)
    fig.text(.055,.032,"Cinzento indica terra sem avaliação. Norte para cima · UTM 36S em km · Cores saturadas nos extremos.", color=INK)
    fig.savefig(out/"errors.png",dpi=155)
    plt.close(fig)


def comparison(out):
    t = pd.read_csv(out/"intervals.csv").query("width==5000 and model=='SLX500'")
    fig = figure("O ganho de precisão depende do território",
                 "Redução do erro absoluto médio em °C   /   Modelo linear menos modelo espacial de 500 m", 6.5)
    for i, (key, label) in enumerate([("NORTH","Norte continental"),("SOUTH","KaTembe")]):
        ax = fig.add_axes([.105+.465*i,.235,.38,.54])
        ax.set_title(label, loc="left", weight="bold", color=INK)
        ax.axhspan(.6,1.4,color="#eef4f5")
        ax.axvline(0,color=INK,lw=1.2)
        ax.axvline(.05,color=ORANGE,lw=1,ls="--")
        for j, (size, color) in enumerate([(5000,GREEN),(10000,"#574e98")]):
            g = t[(t.sector==key)&(t.bootstrap_m==size)].sort_values("year")
            ax.hlines(np.arange(3)+.2*j-.1,g.gain_lo,g.gain_hi,color=color,lw=2)
            ax.scatter(g.gain,np.arange(3)+.2*j-.1,s=46,c=color,label=f"{size//1000} km",zorder=3)
        ax.set(yticks=range(3),yticklabels=["2022","2024","2026"],ylim=(2.5,-.5),xlim=(-.13,.065),
               xticks=[-.10,-.05,0,.05],xticklabels=["−0,10","−0,05","0","+0,05"])
        ax.tick_params(colors=INK,length=0,pad=8)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x",color=INK,alpha=.09)
        if not i:
            ax.legend(frameon=False,ncols=2,loc="lower left",fontsize=9)
    fig.text(.055,.107,"Os pontos mostram o ganho observado. Os intervalos de 95% usam 2 000 reamostragens de blocos de 5 ou 10 km.", color=INK)
    fig.text(.055,.06,"Valores positivos favorecem o modelo espacial. A linha tracejada marca a melhoria mínima prevista de 0,05 °C.", color=INK)
    fig.savefig(out/"gain.png",dpi=155)
    plt.close(fig)


def run(root, name):
    out = root/"results"/name
    if (out/"supplement.json").exists():
        raise FileExistsError(out)
    c = validation_grid(root)
    maps(out,c)
    comparison(out)
    save_json(out/"supplement.json", {k:sha(out/k) for k in ("errors.png","gain.png","manifest.json")})


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder",default="stage12d")
    run(Path.cwd(),parser.parse_args().folder)
