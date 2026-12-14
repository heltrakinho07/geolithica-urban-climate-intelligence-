"""12E secondary diagnostics and publication figures. Never modifies primary scores."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rasterio
from rasterio.transform import from_origin

from pipeline.experiment import save_json
from pipeline.expanded_evidence import read_json
from pipeline.green_sources import workspace
from pipeline.reference_validation import sha
from pipeline.validation_grid import validation_grid

INK,TEAL,ORANGE = "#153348","#00796e","#ad401b"


def time_plot(out,scores):
    fig,ax = plt.subplots(figsize=(9.6,4.15))
    fig.subplots_adjust(left=.087,right=.965,bottom=.21,top=.77)
    fig.text(.045,.90,"Daytime surface temperature by vegetation contrast",weight="bold",size=16,color=INK)
    fig.text(.045,.825,"Low minus high NDVI, June–August     /     Thin intervals resample regions, thick intervals resample dates",size=10,color=INK)
    ax.axvspan(2024.55,2025.45,color="#eaf0f2")
    ax.axhline(0,color=INK,lw=1)
    for sector,label,offset,color in [("NORTH","Northern mainland",-.11,TEAL),("SOUTH","KaTembe",.11,ORANGE)]:
        a = scores.query("sector==@sector and spec=='primary' and group=='all'").sort_values("year")
        x = a.year+offset
        ax.vlines(x,a.space_lo,a.space_hi,color=color,lw=1.3)
        ax.vlines(x,a.date_lo,a.date_hi,color=color,lw=5)
        ax.scatter(x,a.delta,label=label,c=color,s=76,zorder=5,edgecolor="white")
    ax.set(xticks=np.arange(2022,2027),ylim=(-.05,3.2),ylabel="Contrast (°C)")
    ax.grid(axis="y",color=INK,alpha=.1)
    ax.tick_params(length=0,colors=INK)
    ax.spines[:].set_visible(False)
    ax.legend(frameon=False,ncols=2,loc="upper left")
    fig.text(.045,.045,"Dots show medians across 2 km blocks. Intervals cover the central 95% of each resampling distribution.",size=10,color=INK)
    fig.savefig(out/"seasonal.png",dpi=185)
    plt.close(fig)


def maps(out,f,pairs):
    fig = plt.figure(figsize=(10.4,6.2))
    fig.text(.04,.93,"Where could the comparison be made?",weight="bold",size=17,color=INK)
    fig.text(.04,.878,"Maputo, June–August 2025     /     Northern mainland and KaTembe     /     UTM 36S, km",color=INK,size=11)
    panels = ["Eligible observations","Matched pairs","Field verification"]
    q = pairs.query("year==2025 and spec=='primary'")
    for i,title in enumerate(panels):
        a = fig.add_axes([.052+.32*i,.178,.28,.61])
        layer = np.zeros((330,270),int)
        def paint(d,code):
            layer[(7146000-d.y)//100,(d.x-443000)//100] = code
        paint(f,1)
        if i==0:
            paint(f.loc[f.eligible&(f.qa_days>=3)],2)
        elif i==2:
            paint(f[f.reviewable],3)
        palette = matplotlib.colors.ListedColormap(["white","#dce2e4",TEAL,"#708c9a"])
        a.imshow(layer,extent=(443,470,7113,7146),interpolation="none",cmap=palette,vmin=0,vmax=3)
        if i==1:
            for z,color in [(q[q.delta.isna()],"#9d889d"),(q[q.delta.notna()],TEAL)]:
                a.plot(np.vstack([z.low_x,z.high_x])/1000,np.vstack([z.low_y,z.high_y])/1000,
                       color=color,lw=1.2)
        elif i==2:
            v = f[f.visit]
            a.scatter(v.x/1000,v.y/1000,s=5,c=ORANGE,marker="s",lw=0)
        a.set_title(title,size=12,color=INK,pad=9,weight="bold")
        a.set(xlim=(443.9,470),ylim=(7113,7145.5),xticks=[445,455,465],yticks=[7115,7125,7135,7145],aspect="equal")
        if i:
            a.set_yticklabels([])
        a.tick_params(length=0,pad=3,labelsize=8)
        for s in a.spines.values():
            s.set_color("#cdd9dc")
    fig.text(.048,.12,"Left and centre    Green indicates adequate optical and thermal support. Purple pairs lack three common days.",color=INK,size=10)
    fig.text(.048,.077,"Right    Orange marks sites to check within the blue built-area sample. Grey shows other land cells.",color=INK,size=10)
    fig.text(.048,.034,"North is up. Lines connect pair members. No temperatures were interpolated across the gaps.",color=INK,size=10)
    fig.savefig(out/"support.png",dpi=180)
    plt.close(fig)


def review(root,name):
    out = root/"results"/name
    if (out/"review.json").exists():
        raise FileExistsError(out)
    for k,v in read_json(out/"manifest.json")["outputs"].items():
        if sha(out/k)!=v:
            raise ValueError(k)
    c = validation_grid(root)
    f = pd.read_csv(out/"field.csv.gz")
    p = pd.read_csv(out/"pairs.csv.gz")
    scores = pd.read_csv(out/"contrasts.csv")
    time_plot(out,scores)
    maps(out,f[f.sector!="ISLAND"],p)
    path = workspace(root)/"texture.npz"
    meta = read_json(path.with_suffix(".json"))
    if sha(path)!=meta["sha256"] or sha(root/"pipeline/green_texture.py")!=meta["code"]:
        raise ValueError("Changed texture inputs")
    with np.load(path,allow_pickle=False) as x:
        np.testing.assert_array_equal(x["cells"],np.flatnonzero(c.land))
        for k in ("cover","edges"):
            f[k] = x[k]
    f["also_low_ndvi_cover"] = f.visit & (f.cover<.10)
    t = f[f.sector!="ISLAND"]
    t.groupby("district")[["reviewable","visit","also_low_ndvi_cover"]].sum().to_csv(out/"visits.csv")
    q = p.query("year==2025 and spec=='primary'").copy()
    for side in ("low","high"):
        q = q.merge(f[["x","y","cover","edges"]].add_prefix(side+"_"),
                    on=[side+"_x",side+"_y"],how="left",validate="1:1")
    summaries = []
    for k,g in q.groupby("sector"):
        g = g.dropna(subset=["delta"])
        for a in ("cover","edges","ndmi"):
            both = g[["low_"+a,"high_"+a]].dropna()
            summaries.append(dict(sector=k,feature=a,pairs=len(both),low=both.iloc[:,0].mean(),
                                  high=both.iloc[:,1].mean()))
    pd.DataFrame(summaries).to_csv(out/"texture.csv",index=False)
    q.groupby(["district","coast"]).delta.agg(["size","count","median"]).to_csv(out/"local_support.csv")
    # Compare QA on the exact same locations. Their admitted dates may change.
    keys = ["year","sector","pair","block","low_x","low_y","high_x","high_y"]
    same = p.query("year==2025 and spec in ['primary','A','B']").pivot(
        index=keys,columns="spec",values="delta").dropna().reset_index()
    same.groupby(["sector","block"])[["primary","A","B"]].median().to_csv(out/"common_qa.csv")
    g = c.grid
    r,k = np.where(c.land)
    np.testing.assert_array_equal(g.west+100*k+50,f.x)
    np.testing.assert_array_equal(g.north-100*r-50,f.y)
    cube = np.full((4,g.height,g.width),-9999,dtype=np.float32)
    keep = f.reviewable.to_numpy()
    for j,v in enumerate(["relative_c","visit","cover","edges"]):
        ix = keep & f[v].notna().to_numpy()
        cube[j,r[ix],k[ix]] = f[v].to_numpy()[ix]
    with rasterio.open(out/"review_2025.tif","w",driver="GTiff",width=g.width,height=g.height,
                       count=4,dtype="float32",nodata=-9999,crs=g.crs,compress="deflate",
                       transform=from_origin(g.west,g.north,100,100)) as dst:
        dst.write(cube)
        dst.descriptions = ("departure_from_sector_C","field_screen","fraction_NDVI_ge_0.5","unlike_edge_fraction")
    files = ["manifest.json","seasonal.png","support.png","visits.csv","texture.csv","local_support.csv",
             "common_qa.csv","review_2025.tif"]
    save_json(out/"review.json",dict(outputs={k:sha(out/k) for k in files},texture=meta,code=sha(Path(__file__))))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder",default="stage12e")
    review(Path.cwd(),parser.parse_args().folder)
