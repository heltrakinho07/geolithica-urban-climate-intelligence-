"""Stage 10a: audit built-up targets without choosing by LST or approving references."""
import argparse
import json
from pathlib import Path
import ee
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pipeline.environment import worldcover, WORLDCOVER_2021
from pipeline.experiment_grid import read_raster
from pipeline.experiment import save_json
from pipeline.validation_grid import initialize, validation_grid, SCENARIOS, YEARS
from pipeline.thermal_passages import load_period
from pipeline.reference_redesign import simultaneous, group_ids
from pipeline.reference_validation import sha

THRESHOLDS = (.10,.20,.50)
# Exploratory reporting flags only; not a universal definition of urban representativeness.
MIN_REPORT_CELLS = 100
MIN_REPORT_COVERAGE = .50
MIN_REPORT_DATES = 3

def fraction_image(context):
    grid=context.grid
    coarse=ee.Projection(grid.crs,[grid.scale,0,grid.west,0,-grid.scale,grid.north])
    fine=ee.Projection(grid.crs,[10,0,grid.west,0,-10,grid.north])
    def fraction(image,name):
        return image.toFloat().reduceResolution(ee.Reducer.mean(),maxPixels=4096).reproject(coarse).rename(name)
    wc=worldcover(WORLDCOVER_2021)
    # Masked fine pixels are explicitly tracked rather than treated as confidently non-built.
    wc_support=fraction(wc.mask().unmask(0,False),"wc_support")
    wc_built=fraction(wc.eq(50).unmask(0,False),"wc_built_fraction")
    source=ee.ImageCollection("GOOGLE/DYNAMICWORLD/V1").filterBounds(context.rectangle()).filterDate("2025-06-01","2025-09-01")
    def evidence(i):
        return i.select("built").gte(.60).And(i.select("label").eq(6)).rename("built").toFloat()
    col=source.map(evidence).merge(ee.ImageCollection([ee.Image.constant(0).rename("built").toFloat().selfMask()]))
    count=col.count().setDefaultProjection(fine)
    persistent=col.mean().setDefaultProjection(fine).gte(.30).And(count.gte(3))
    dw_support=fraction(count.gte(3).unmask(0,False),"dw_support")
    dw_built=fraction(persistent.unmask(0,False),"dw_built_fraction")
    return ee.Image.cat([wc_support,wc_built,dw_support,dw_built]),source

def variants(land,old,wc,dw,wc_support,dw_support):
    result={"LEGACY":land & old}
    for t in THRESHOLDS:
        label=str(round(t*100))
        w=land & (wc_support>=.90) & (wc>=t)
        d=land & (dw_support>=.90) & (dw>=t)
        result["WC2021_"+label]=w
        result["DW2025_"+label]=d
        result["BOTH_"+label]=w & d
    return result

def support_summary(period,scenario,urban,rural,groups):
    valid=period.valid(scenario)
    paired,_=simultaneous(valid,urban,rural)
    dates=np.array([p["date"] for p in period.passes])
    unique=np.unique(dates[paired])
    # Deduplicate multiple acquisitions on the same UTC date for the reporting gate.
    per_cell=np.zeros_like(urban,dtype=np.int32)
    for date in unique:
        per_cell+=np.any(valid[paired & (dates==date)],axis=0)
    supported=urban & (per_cell>=MIN_REPORT_DATES)
    n=int(urban.sum());k=int(supported.sum())
    coverage=k/n if n else 0.
    rural_blocks=len(np.unique(groups[rural]))
    return {"target_cells":n,"supported_cells":k,"coverage_pct":100*coverage,
            "paired_passages":int(paired.sum()),"paired_dates":len(unique),
            "rural_cells":int(rural.sum()),"rural_blocks":rural_blocks,
            "reporting_gate":bool(k>=MIN_REPORT_CELLS and coverage>=MIN_REPORT_COVERAGE
                                   and len(unique)>=MIN_REPORT_DATES and rural_blocks>=2)}

def run_audit(root):
    root=Path(root);results=root/"results";stage=results/"stage09";out=results/"stage10a"
    out.mkdir(parents=True,exist_ok=True)
    initialize();context=validation_grid(root)
    manifest=json.loads((stage/"redesign_manifest.json").read_text(encoding="utf-8"))
    from dataclasses import asdict
    if manifest["grid"]!=asdict(context.grid) or manifest["mask_sha256"]!=sha(stage/"redesign_masks.npz"):
        raise ValueError("Stage 09 grid or masks changed; verify provenance.")
    with np.load(stage/"redesign_masks.npz",allow_pickle=False) as f:masks=dict(f)
    evidence=json.loads((results/"rural_evidence_manifest.json").read_text(encoding="utf-8"))
    archive=results/evidence["evidence_archive"]
    if sha(archive)!=manifest["evidence_sha256"]:raise ValueError("Stage 09 evidence changed.")
    with np.load(archive,allow_pickle=False) as f:
        legacy=(f["wc21"]==50)&(f["dw_built2025"]==1)
    img,source=fraction_image(context)
    values=context.vector(read_raster(img,context.grid,tile_size=256))
    land=context.vector(context.land)
    targets=variants(land,legacy,values["wc_built_fraction"],values["dw_built_fraction"],
                     values["wc_support"],values["dw_support"])
    sectors={k:context.vector(v) for k,v in context.sectors().items()}
    domains={k:context.vector(v) for k,v in context.domains().items()}
    groups=group_ids(context)
    inventory=[]
    for name,target in targets.items():
        for domain,mask in domains.items():
            n=int((target&mask).sum())
            inventory.append({"variant":name,"domain":domain,"target_cells":n,
                              "area_km2":n*context.grid.scale**2/1e6,
                              "land_cells":int(mask.sum()),"legacy_overlap_cells":int((target&mask&legacy).sum())})
    pd.DataFrame(inventory).to_csv(out/"urban_benchmark_inventory.csv",index=False)
    rows=[]
    for year in YEARS:
        for season in ("warm","cool"):
            period=load_period(root,context,year,season)
            for ref,rural in masks.items():
                if not rural.any():continue
                sector=ref.split("_")[2]
                for variant,target in targets.items():
                    urban=target & sectors[sector]
                    # Do not silently use the same cells in both domains.
                    overlap=int((urban&rural).sum())
                    if overlap:
                        rows.append({"reference_id":ref,"sector":sector,"variant":variant,"year":year,
                                     "season":season,"scenario":"NOT_EVALUATED","overlap_cells":overlap,
                                     "reporting_gate":False})
                        continue
                    for scenario in SCENARIOS:
                        rows.append({"reference_id":ref,"sector":sector,"variant":variant,"year":year,
                                     "season":season,"scenario":scenario,"overlap_cells":0,
                                     **support_summary(period,scenario,urban,rural,groups)})
    frame=pd.DataFrame(rows);frame.to_csv(out/"urban_reference_support.csv",index=False)
    np.savez_compressed(out/"urban_benchmark_masks.npz",**targets)
    fig,axes=plt.subplots(1,3,figsize=(14,6),sharex=True,sharey=True)
    for ax,key,title in zip(axes,("LEGACY","DW2025_10","DW2025_50"),("Legacy","DW 2025 >=10%","DW 2025 >=50%")):
        ax.imshow(context.raster(np.where(land,1.,np.nan),fill=np.nan),extent=context.grid.extent,
                  cmap="Greys",vmin=0,vmax=2)
        ax.imshow(context.raster(np.where(targets[key],1.,np.nan),fill=np.nan),extent=context.grid.extent,
                  cmap="Reds",vmin=0,vmax=1)
        ax.set_title(title);ax.set_xlabel("UTM east (m)")
    axes[0].set_ylabel("UTM north (m)")
    fig.savefig(out/"urban_benchmark_map.png",dpi=180,bbox_inches="tight");plt.close(fig)
    save_json(out/"urban_benchmark_manifest.json",{"grid":asdict(context.grid),"worldcover":WORLDCOVER_2021,
              "dynamic_world":"GOOGLE/DYNAMICWORLD/V1","dw_window":["2025-06-01","2025-09-01"],
              "dw_scene_ids":source.aggregate_array("system:index").getInfo(),"thresholds":THRESHOLDS,
              "fine_support_min":.90,"dw_built_probability":.60,"dw_built_frequency":.30,"dw_min_observations":3,
              "reporting_gate":{"min_supported_cells":MIN_REPORT_CELLS,"min_coverage":MIN_REPORT_COVERAGE,
                                "min_dates":MIN_REPORT_DATES,"min_rural_blocks":2},
              "stage09_mask_sha256":manifest["mask_sha256"],"approved":False,
              "limitations":"Classified built fractions, not measured impervious fractions. 2025 fixed targets are retrospective support tests, not historical built maps. No LST-based selection, no SUHI."})
    return frame

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",default=".");a=p.parse_args()
    result=run_audit(a.root)
    print(result[(result.year==2025)&(result.season=="cool")].to_string(index=False))
