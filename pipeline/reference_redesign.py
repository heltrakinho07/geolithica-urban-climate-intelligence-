"""Stage 09: availability-first review; never approve a mask or use LST values in selection."""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

import ee
import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rasterio.features import shapes
from rasterio.transform import from_origin
from scipy.ndimage import distance_transform_edt
from shapely.geometry import shape
from shapely.ops import unary_union

from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.reference_validation import (
    MARGINS, CORE_PIXELS, CORE_FRACTION, NATURAL, historical_screen, sha,
)
from pipeline.thermal_passages import L2SP, EMISSIVITY, NATIVE, load_period
from pipeline.validation_grid import SECTORS, SCENARIOS, YEARS, initialize, validation_grid

ASTER = "NASA/ASTER_GED/AG100_003"
MIN_NATIVE_YEARS = 4  # of the six sampled years; exploratory, not proof of stability
MIN_PAIRED = 3
MIN_RURAL_CELLS = 100
MIN_RURAL_FRACTION = .50
MIN_URBAN_FRACTION = .05
PILOT = (2025, "cool")
VARIANTS = {"STRICT": tuple(MARGINS), "ISLAND_COAST": tuple(k for k in MARGINS if k != "river_km")}


def aster_image():
    image = ee.Image(ASTER)
    bands = image.select(["emissivity_band13", "emissivity_band14"]).multiply(.001)
    present = bands.mask().reduce(ee.Reducer.min()).unmask(0, False)
    plausible = bands.gte(.6).And(bands.lte(1)).reduce(ee.Reducer.min()).unmask(0, False)
    return ee.Image.cat([
        present.rename("aster_present").uint8(),
        present.And(plausible).rename("aster_plausible").uint8(),
        image.select("num_obs").unmask(0, False).rename("aster_obs").uint16(),
    ])


def native_pair(flags):
    # Flags encode presence per deduplicated acquisition, not valid QA or temperature.
    return ((flags & L2SP) != 0) & ((flags & EMISSIVITY) != 0) & ((flags & NATIVE) != 0)


def agreement(aster_present, native_count, footprint_count, domain):
    use = domain & (footprint_count > 0)
    missing = native_count == 0
    return {
        "cells_with_l2sp": int(use.sum()),
        "aster_missing_native_missing": int((use & ~aster_present & missing).sum()),
        "aster_present_native_missing": int((use & aster_present & missing).sum()),
        "aster_missing_native_present": int((use & ~aster_present & ~missing).sum()),
        "aster_present_native_present": int((use & aster_present & ~missing).sum()),
    }


def urban_dates(valid, urban):
    n = int(urban.sum())
    if not n:
        return np.zeros(valid.shape[0], dtype=bool)
    return valid[:, urban].sum(1) >= max(1, int(np.ceil(MIN_URBAN_FRACTION * n)))


def simultaneous(valid, urban, rural):
    count = valid[:, rural].sum(1)
    admitted = count >= max(MIN_RURAL_CELLS, int(np.ceil(MIN_RURAL_FRACTION * rural.sum())))
    paired = admitted & urban_dates(valid, urban)
    return paired, count


def environmental_review(fields, cover, benchmark, candidate, variant, sector):
    """Same stage-06 margins, except explicit island river-distance sensitivity."""
    if variant == "ISLAND_COAST" and sector != "ISLAND":
        raise ValueError("River-distance sensitivity is for the island only.")
    if benchmark.sum() < 100 or not candidate.any():
        return False, ["insufficient_benchmark_or_candidate"], None, {}
    reasons, bounds, contributions = [], {}, []
    for key in VARIANTS[variant]:
        a = fields[key][benchmark & np.isfinite(fields[key])]
        b = fields[key][candidate & np.isfinite(fields[key])]
        if len(a) < 100 or not len(b):
            reasons.append("insufficient_" + key)
            continue
        lo, centre, hi = np.percentile(a, [5, 50, 95])
        margin = MARGINS[key]
        median = float(np.median(b))
        bounds[key] = [float(lo-margin), float(hi+margin), median]
        if not lo-margin <= median <= hi+margin:
            reasons.append("outside_" + key)
        contributions.append(abs(median-centre)/(hi-lo+2*margin))
    classes = (*NATURAL, 40)
    composition = float(sum(abs(np.mean(cover[benchmark] == c) -
                                np.mean(cover[candidate] == c)) for c in classes)/2)
    if composition > .65:
        reasons.append("landcover_composition")
    return not reasons, reasons, float(np.mean([*contributions, composition])), bounds


def group_ids(context):
    rows, cols = np.nonzero(context.active)
    x = (context.grid.west + cols * context.grid.scale) // 1000
    y = (context.grid.north - rows * context.grid.scale - 1) // 1000
    return x + 10000*y


def write_geo(path, context, masks):
    features = []
    affine = from_origin(context.grid.west, context.grid.north, context.grid.scale, context.grid.scale)
    for name, mask in masks.items():
        if not mask.any():
            continue
        raster = context.raster(mask.astype("uint8"))
        polygons = [shape(g) for g, _ in shapes(raster, mask=raster.astype(bool), transform=affine)]
        features.append({"reference_id": name, "status": "unapproved", "pixels": int(mask.sum()),
                         "geometry": unary_union(polygons)})
    if features:
        gpd.GeoDataFrame(features, crs=context.grid.crs).to_crs(4326).to_file(path, driver="GeoJSON")
    else:
        save_json(path, {"type": "FeatureCollection", "features": []})


def run_redesign(root):
    root = Path(root)
    results = root / "results"
    out = results / "stage09"
    out.mkdir(parents=True, exist_ok=True)
    initialize()
    context = validation_grid(root)
    evidence_manifest = results / "rural_evidence_manifest.json"
    evidence = json.loads(evidence_manifest.read_text(encoding="utf-8"))
    archive = results / evidence["evidence_archive"]
    with np.load(archive, allow_pickle=False) as saved:
        data = dict(saved)
    if any(v.shape != (int(context.active.sum()),) for v in data.values()):
        raise ValueError("Evidence archive does not align with the fixed grid; rerun stage 06.")
    history = historical_screen(data)
    blocks = context.vector(context.block)
    land = context.vector(context.land)
    cover = data["wc21"]
    district = context.vector(context.district)
    stable = history["stable"]
    external = stable & (blocks > 0)
    # Internal natural surfaces are a separate contrast, never a rural external baseline.
    internal = stable & land & np.isin(district, [1106, 1107]) & (data["built_km"] >= .3)
    built = land & (cover == 50) & (data["dw_built2025"] == 1)
    domains = {k: context.vector(v) for k,v in context.sectors().items()}
    targets = {k: v & built for k,v in domains.items()}
    # Preserve the non-built sector benchmark used in stage 06.
    benchmarks = {k: v & history["cover"] & history["s2_ok"] for k,v in domains.items()}
    fields = {**data, "ndmi_s2": history["ndmi_s2"]}
    periods = [load_period(root, context, y, s) for y in YEARS for s in ("warm", "cool")]
    pilot = next(p for p in periods if (p.year,p.season) == PILOT)
    native_count = sum(native_pair(p.flags).sum(0) for p in periods)
    footprint_count = sum(((p.flags & L2SP) != 0).sum(0) for p in periods)
    year_count = sum(np.logical_or.reduce([native_pair(p.flags).any(0) for p in periods if p.year == y])
                     .astype("uint8") for y in YEARS)
    ast = context.vector(read_raster(aster_image(), context.grid, tile_size=384))
    present = ast["aster_present"].astype(bool)
    plausible = ast["aster_plausible"].astype(bool)
    groups = group_ids(context)
    areas = {"MAPUTO": land, **domains, "EXTERNAL_STABLE": external, "INTERNAL_STABLE": internal}
    areas.update({f"D{k}": land & (district == k) for k in np.unique(district[land])})
    areas.update({f"BLOCK_{k}": blocks == k for k in np.unique(blocks[blocks > 0])})
    gap_rows = []
    for name, domain in areas.items():
        gap_rows.append({"domain": name, "cells": int(domain.sum()),
                         "aster_plausible_cells": int((domain & plausible).sum()),
                         **agreement(present, native_count, footprint_count, domain)})
    pd.DataFrame(gap_rows).to_csv(out/"aster_landsat_gap_agreement.csv", index=False)
    availability = []
    for p in periods:
        for scenario in SCENARIOS:
            valid = p.valid(scenario)
            for name, domain in areas.items():
                availability.append({"domain":name,"year":p.year,"season":p.season,"scenario":scenario,
                                     "cells":int(domain.sum()),"native_cells":int((domain & native_pair(p.flags).any(0)).sum()),
                                     "cells_3pass":int((domain & (valid.sum(0)>=3)).sum())})
    pd.DataFrame(availability).to_csv(out/"rural_thermal_availability.csv",index=False)
    distances = {k: context.vector(distance_transform_edt(~v, sampling=context.grid.scale))
                 for k,v in context.sectors().items()}
    memberships, decisions = {}, []
    for scenario in SCENARIOS:
        valid = pilot.valid(scenario)
        for sector in SECTORS:
            dates = urban_dates(valid, targets[sector])
            available = (year_count >= MIN_NATIVE_YEARS) & (valid[dates].sum(0) >= MIN_PAIRED)
            for kind, pool, grouping in (("EXTERNAL", external, blocks), ("INTERNAL", internal & domains[sector], groups)):
                for variant in (("STRICT","ISLAND_COAST") if sector == "ISLAND" else ("STRICT",)):
                    ref = f"REF_{kind}_{sector}_{variant}_{scenario}"
                    membership = np.zeros_like(land)
                    for key in np.unique(grouping[pool]):
                        original = pool & (grouping == key)
                        # Match the nearest sector for external blocks, as in stage 06.
                        if kind == "EXTERNAL" and sector != min(SECTORS, key=lambda k: np.median(distances[k][original])):
                            continue
                        candidate = original & available
                        if kind == "EXTERNAL":
                            original_total = int((blocks == key).sum())
                        else:
                            original_total = int(original.sum())
                        size_ok = candidate.sum() >= CORE_PIXELS and candidate.sum() >= CORE_FRACTION*original_total
                        ok, reasons, score, bounds = environmental_review(fields,cover,benchmarks[sector],
                                                                            candidate,variant,sector)
                        if not size_ok:
                            reasons.insert(0,"small_thermal_core")
                        passed = ok and size_ok
                        if passed:
                            membership |= candidate
                        decisions.append({"reference_id":ref,"block_id":int(key),"sector":sector,"kind":kind,
                                          "variant":variant,"scenario":scenario,"stable_cells":int(original.sum()),
                                          "thermal_cells":int(candidate.sum()),"environmental_score":score,
                                          "decision":"provisional_match" if passed else "excluded",
                                          "reasons":"|".join(reasons),"calipers_json":json.dumps(bounds)})
                    memberships[ref] = membership
    pd.DataFrame(decisions).to_csv(out/"rural_reference_reassessment.csv",index=False)
    support = []
    for name, mask in memberships.items():
        _, kind, sector, *rest = name.split("_")
        selection_scenario = rest[-1]
        for p in periods:
            for scenario in SCENARIOS:
                valid = p.valid(scenario)
                paired, counts = simultaneous(valid, targets[sector], mask)
                unique_dates = len({item["date"] for item, keep in zip(p.passes, paired) if keep})
                support.append({"reference_id":name,"kind":kind,"sector":sector,"selection_scenario":selection_scenario,
                                "year":p.year,"season":p.season,"scenario":scenario,"fixed_cells":int(mask.sum()),
                                "area_km2":float(mask.sum()*context.grid.scale**2/1e6),
                                "spatial_blocks":int(len(np.unique(groups[mask]))),
                                "paired_passages":int(paired.sum()),"paired_dates":unique_dates,
                                "urban_supported_cells":int((targets[sector] & (valid[paired].sum(0)>=3)).sum()),
                                "status":"unapproved" if mask.any() else "unavailable"})
    support = pd.DataFrame(support)
    support.to_csv(out/"rural_reference_alternative_sets.csv",index=False)
    for kind in ("INTERNAL","EXTERNAL"):
        write_geo(out/f"{kind.lower()}_reference_candidates.geojson",context,
                  {k:v for k,v in memberships.items() if k.startswith("REF_"+kind)})
    np.savez_compressed(out/"redesign_masks.npz", **memberships)
    # Four-way diagnostic: no L2SP coverage is distinct from a missing native band.
    diagnostic = np.select([footprint_count==0, ~present & (native_count==0),
                            present & (native_count==0), ~present & (native_count>0)],
                           [0,1,2,3],default=4).astype(float)
    fig,ax=plt.subplots(figsize=(10,7))
    raster=context.raster(diagnostic,fill=np.nan)
    im=ax.imshow(raster,extent=context.grid.extent,origin="upper",vmin=0,vmax=4,cmap="viridis")
    cb=fig.colorbar(im,ax=ax,ticks=range(5))
    cb.ax.set_yticklabels(["No L2SP","Both missing","ASTER present / native missing",
                          "ASTER missing / native present","Both present"])
    ax.set(title="ASTER GED / Landsat native availability · six sampled years",xlabel="UTM east (m)",ylabel="UTM north (m)")
    fig.savefig(out/"aster_emissivity_gap_map.png",dpi=180,bbox_inches="tight");plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,7),sharex=True,sharey=True)
    for ax,kind in zip(axes,("EXTERNAL","INTERNAL")):
        ax.imshow(context.raster(np.where(land,1.,np.nan),fill=np.nan),extent=context.grid.extent,
                  origin="upper",cmap="Greys",vmin=0,vmax=2)
        keys=[v for k,v in memberships.items() if k.startswith("REF_"+kind)]
        union=np.logical_or.reduce(keys)
        ax.imshow(context.raster(np.where(union,1.,np.nan),fill=np.nan),extent=context.grid.extent,
                  origin="upper",cmap="Greens",vmin=0,vmax=1)
        ax.set_title(kind+" · union of provisional variants")
        ax.set_xlabel("UTM east (m)")
    axes[0].set_ylabel("UTM north (m)")
    fig.savefig(out/"rural_reference_redesign_map.png",dpi=180,bbox_inches="tight");plt.close(fig)
    manifest={"grid":asdict(context.grid),"evidence_sha256":sha(archive),"aster":ASTER,
              "aster_emissivity_scale":.001,"aster_plausibility_range":[.6,1],
              "selection_pilot":PILOT,"years":YEARS,"scenarios":SCENARIOS,"min_native_years":MIN_NATIVE_YEARS,
              "min_paired":MIN_PAIRED,"min_reference_cells":MIN_RURAL_CELLS,"min_reference_fraction":MIN_RURAL_FRACTION,
              "min_urban_fraction":MIN_URBAN_FRACTION,"variants":VARIANTS,"approved":False,
              "mask_sha256":sha(out/"redesign_masks.npz"),
              "source_footprint":"existing 125 blocks and municipal cells; expanded search separate",
              "selection_uses_absolute_lst":False}
    save_json(out/"redesign_manifest.json",manifest)
    review = support[(support.year==2025)&(support.season=="cool")&
                     (support.scenario==support.selection_scenario)]
    viable = review[(review.paired_dates>=3)&(review.spatial_blocks>=2)&(review.fixed_cells>=100)]
    report = ["# Revisão rural — etapa 09","", "Estado: não aprovado. Nenhum produto SUHI foi calculado.",
              f"Conjuntos provisórios com >=3 datas, >=2 blocos e >=100 células no piloto: {len(viable)}.",
              "A elegibilidade térmica é baseada na presença e QA, não nos valores de temperatura.",
              "A associação ASTER/Landsat não prova causalidade nem replica a cadeia USGS.",
              "As referências internas representam contrastes intra-municipais, não SUHI externa.",
              "A triagem usa os seis anos amostrados; não equivale à validação integral de 2015–2026.",
              "Rever mapas, calipers, cobertura urbana, datas e estabilidade antes de aprovar qualquer máscara.",
              "Os ficheiros da etapa 06 e o bloqueio do notebook 08 foram preservados."]
    (out/"relatorio_reformulacao_rural.md").write_text("\n".join(report)+"\n",encoding="utf-8")
    return review


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",default=".")
    args=parser.parse_args()
    print(run_redesign(args.root).to_string(index=False))
