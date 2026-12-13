"""Evaluate the 11B design against the reserved thermal quality flags."""
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pipeline.experiment import provenance, save_json
from pipeline.expanded_evidence import read_json, save_npz
from pipeline.matching_ceiling import diagnostic
from pipeline.matching_domain import LIMITS
from pipeline.matching_freeze import checked_masks
from pipeline.matching_holdout import read_holdout
from pipeline.matching_pairs import feasibility, links
from pipeline.matching_sources import grid_at, load_maps
from pipeline.matching_domain import hydro
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_PROJECT, MAPUTO_DISTRICTS
from pipeline.validation_grid import SECTORS, TIERS


def assess(root):
    masks = checked_masks(root)
    active = np.logical_or.reduce(list(masks.values()))
    grid = grid_at(root)
    fields, _ = load_maps(root)
    fields.update(hydro(fields["wc"], grid))
    holdout = {s: read_holdout(root, s, active) for s in ("warm", "cool")}
    summaries, acquisition, environment = [], [], []
    coverage = {}
    for sector in SECTORS:
        target = masks[sector+"_urban"]
        fixed = masks[sector+"_fixed"]
        for domain, mask in (("urban", target), ("fixed", fixed)):
            if mask.any():
                for key in ("srtm", "copernicus", "slope", "bay", "ocean", "broad", "channel", "river"):
                    v = fields[key][mask]
                    p05, p50, p95 = np.percentile(v, [5, 50, 95])
                    environment.append({"sector": sector, "domain": domain, "field": key,
                                        "n": len(v), "p05": p05, "median": p50, "p95": p95})
        for design, kind, km in (("main","fixed",2), ("tight","fixed",1),
                                 ("no_density","stable",2)):
            rural = masks[sector+"_"+kind]
            neighbours = links(fields, target, rural, km)
            xy = np.column_stack(np.nonzero(rural))*grid.scale
            for season, (info, tier) in holdout.items():
                dates = np.array([p["date"] for p in info["passes"]])
                urban_tier, rural_tier = tier[:,target[active]], tier[:,rural[active]]
                for scenario, threshold in TIERS.items():
                    for fraction in (.05, .50):
                        row, ok, day = feasibility(urban_tier >= threshold, rural_tier >= threshold,
                                                   dates, neighbours, xy, fraction)
                        params = {"sector": sector, "design": design, "season": season,
                                  "scenario": scenario, "min_urban_pct": int(fraction*100)}
                        row.update({"rural_ever": int((rural_tier >= threshold).any(0).sum()),
                                    "max_rural_in_pass": int(day[:,1].max())})
                        summaries.append({**params, **row})
                        if fraction == .05 and design == "main":
                            for i, passage in enumerate(info["passes"]):
                                acquisition.append({**params, "pass_id": passage["pass_id"],
                                                    "date": passage["date"], "scenes": len(passage["scenes"]),
                                                    **dict(zip(("urban_valid", "rural_valid", "paired",
                                                                "one_partner", "two_partners"), day[i]))})
                            if scenario == "PRIMARY":
                                coverage[sector+"_"+season] = np.flatnonzero(target)[ok]
    frame = pd.DataFrame(summaries)
    validate(frame)
    return frame, pd.DataFrame(acquisition), pd.DataFrame(environment), coverage, masks, fields, holdout


def validate(frame):
    keys = ["sector", "design", "season", "scenario", "min_urban_pct"]
    if len(frame) != 108 or frame.duplicated(keys).any():
        raise ValueError("Missing or repeated scenarios")
    order = ["two_3dates", "one_3dates", "plain_3dates", "urban_only_3dates", "urban_cells"]
    if (np.diff(frame[order].to_numpy(), axis=1) < 0).any():
        raise ValueError("Non-nested support counts")
    if (frame.two_3dates > frame.potential_two).any():
        raise ValueError("QA exceeded geographic potential")
    for k in ("plain_3dates","one_3dates","two_3dates"):
        w = frame.pivot(index=[a for a in keys if a != "scenario"], columns="scenario", values=k)
        if not ((w.PRIMARY <= w.A) & (w.A <= w.B)).all():
            raise ValueError("Non-nested QA support")
        alt = frame.pivot(index=[a for a in keys if a != "design"], columns="design", values=k)
        if not (alt.tight <= alt.main).all():
            raise ValueError("A tighter limit increased support")
        q = frame.pivot(index=keys[:-1], columns="min_urban_pct", values=k)
        if not (q[50] <= q[5]).all():
            raise ValueError("Higher minimum increased support")


def figure(out, grid, masks, fields, summary):
    fig, (ax, panel) = plt.subplots(1, 2, figsize=(12, 6), gridspec_kw={"width_ratios":[1,1.2]})
    extent = np.array(grid.extent)/1000
    water = fields["wc"] == 80
    ax.contourf(water, levels=[.5,1.5], extent=extent, origin="upper", colors=["#c9e4f0"])
    ax.set_facecolor("#f4f2ea")
    for domain, color, label, size in [("urban","#254366","Alvo urbano",1),
                                        ("stable","#d59636","Estáveis",5),
                                        ("fixed","#006351","Núcleos fixos",6)]:
        r,c = np.where(np.logical_or.reduce([masks[s+"_"+domain] for s in SECTORS]))
        ax.scatter(extent[0]+(c+.5)/10,extent[3]-(r+.5)/10,marker="s",s=size,
                   c=color,lw=0,label=label)
    ax.set(xlim=(435,505),ylim=(7077,7158),aspect="equal",xlabel="Este UTM (km)",ylabel="Norte UTM (km)")
    ax.set_title("A   Localização das células",loc="left",weight="bold")
    ax.legend(loc="lower left", frameon=True, fontsize=8, markerscale=2)
    base = summary[(summary.sector == "SOUTH") & (summary.design=="main")
                   & (summary.min_urban_pct == 5) & (summary.scenario=="PRIMARY")]
    labels = ["Alvo urbano","Com 1 parceiro possível¹","Com 2 parceiros possíveis¹",
              "Com 3 datas urbanas","Com 3 datas simultâneas","Com 1 parceiro em 3 datas",
              "Com 2 parceiros em 3 datas"]
    metrics = ["urban_cells","potential_one","potential_two","urban_only_3dates",
               "plain_3dates","one_3dates","two_3dates"]
    y = np.arange(len(metrics))
    for season, off, color, label in [("warm",-.16,"#b8572b","Jan–Mar"),("cool",.16,"#166f72","Jun–Ago")]:
        values = base[base.season==season][metrics].to_numpy()[0]
        panel.barh(y+off,values,.29,color=color,label=label)
        for pos,v in zip(y+off, values):
            panel.text(v+40,pos,str(v),va="center",fontsize=8)
    panel.set_yticks(y, labels, fontsize=9)
    panel.set_xlim(0,3500)
    panel.invert_yaxis()
    panel.set_title("B   KaTembe · Cenário principal",loc="left",weight="bold")
    panel.legend(loc="lower right",frameon=False)
    panel.set_xlabel("Células de 100 m")
    for spine in ("right","top"):
        panel.spines[spine].set_visible(False)
    fig.suptitle("Maputo   /   Viabilidade da comparação urbana–rural em 2024",weight="bold",fontsize=15)
    fig.subplots_adjust(left=.06,right=.98,top=.84,bottom=.18,wspace=.55)
    fig.text(.5,.035,"¹ Antes da qualidade térmica. Dois parceiros exigem separação de pelo menos 2 km.   ·   EPSG:32736",ha="center",fontsize=9)
    fig.savefig(out/"feasibility.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def run(root, folder="stage11b"):
    root = Path(root).resolve()
    if not folder.isidentifier() or not folder.startswith("stage11b") or folder in (
            "stage11b_cache","stage11b_design"):
        raise ValueError("Use a new review folder")
    dest = root/"results"/folder
    if dest.exists():
        raise FileExistsError(dest)
    results, passes, env, support, masks, fields, holdout = assess(root)
    with TemporaryDirectory(dir=dest.parent) as temp:
        out = Path(temp)/"audit"
        out.mkdir()
        results.to_csv(out/"feasibility.csv", index=False)
        passes.to_csv(out/"passages.csv", index=False)
        env.to_csv(out/"environment.csv", index=False)
        save_npz(out/"supported_indices.npz", support)
        figure(out, grid_at(root), masks, fields, results)
        native = diagnostic(root, masks, fields, support, out)
        save_json(out/"manifest.json", {
            **provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS}),
            "approved": False, "suhi_computed": False, "limits": LIMITS, "post_hoc_native": native,
            "holdout": {s: info for s, (info, _) in holdout.items()},
            "design_sha256": sha(root/"results/stage11b_design/design.json"),
            "outputs": {p.name: sha(p) for p in out.iterdir()},
        })
        out.rename(dest)
    return results


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", default="stage11b")
    frame = run(Path.cwd(), parser.parse_args().folder)
    print(frame[(frame.design=="main") & (frame.min_urban_pct==5)
                & (frame.scenario=="PRIMARY")].to_string(index=False))
