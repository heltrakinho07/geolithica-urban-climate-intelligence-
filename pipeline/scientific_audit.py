"""Stage 11A: audit support for the existing candidate set, never select from LST."""
from pathlib import Path
import tempfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pipeline.coastal_exposure import centres, coastal_component, distance_km, fetch
from pipeline.expanded_evidence import expansion
from pipeline.expanded_review import verify
from pipeline.expanded_validation import inputs, evidence, align_passes, contiguous_blocks
from pipeline.experiment import save_json, provenance
from pipeline.reference_imagery import FRAMES, SEASONS, frame, fetch as fetch_imagery
from pipeline.reference_redesign import group_ids
from pipeline.reference_stress import read_sets, spatial_stress, summarize, potential_matches
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_PROJECT, MAPUTO_DISTRICTS
from pipeline.thermal_passages import load_period

TARGET = "DW2025_10"


def water_proxies(path, xy):
    with np.load(path, allow_pickle=False) as archive:
        for k, classes in archive.items():
            for mangrove in (False, True):
                component = coastal_component(classes, mangrove)
                yield k + ("_80_95" if mangrove else "_80"), distance_km(component, xy)


def within_tolerances(urban, rural, water):
    results = {}
    for coast, elevation in [(1, 10), (2, 10), (3, 30)]:
        keys = (water, "elevation_m", "slope_deg", "river_km")
        a, b = [np.column_stack([data[k] for k in keys]) for data in (urban, rural)]
        valid = potential_matches(a, b, [coast, elevation, 4, 4])
        results[f"within_{coast}km_{elevation}m_pct"] = 100*valid.mean()
    return results


def contrast(urban, rural, u, r, **params):
    left, right = [{k: a[m] for k, a in fields.items()} for fields, m in [(urban,u), (rural,r)]]
    for k in left:
        extra = within_tolerances(left, right, k) if k == "coast_km" or k.startswith("wc") else {}
        yield {**params, "field": k, **summarize(left[k], right[k]), **extra}


def date_counts(valid, dates):
    if len(valid) == 0:
        return np.zeros(valid.shape[1], int)
    return np.stack([valid[dates == d].any(0) for d in np.unique(dates)]).sum(0)


def joint_support(urban_env, rural_env, target, u, r, dates, groups):
    """At least one possible rural partner in each of one or two groups per passage."""
    results = []
    sets = [np.isin(groups, ids) for ids in contiguous_blocks(groups)]
    for water in ("coast_km", "wc20_80", "wc21_80", "wc21_80_95"):
        keys = (water, "elevation_m", "slope_deg", "river_km")
        a, b = [np.column_stack([data[k] for k in keys]) for data in (urban_env, rural_env)]
        for km, metres in ((1, 10), (2, 10), (3, 30)):
            counts = np.zeros_like(u, dtype=int)
            for i in range(len(dates)):
                selected = target & u[i]
                for cluster in sets:
                    available = r[i] & cluster
                    if available.any() and selected.any():
                        counts[i, selected] += potential_matches(
                            a[selected], b[available], [km, metres, 4, 4])
            for minimum in (1, 2):
                retained = (date_counts(counts >= minimum, dates) >= 3).sum()
                results.append({"water": water, "water_km": km, "elevation_m": metres,
                                "min_clusters": minimum, "cells": int(retained),
                                "pct_target": 100*retained/target.sum()})
    return results


def audit_support(root, prev, sector, thermal, rural, groups, targets, urban_env, rural_env, expected):
    summaries, details, sensitivity = [], [], []
    periods = {}
    for (year, season), (passes, tiers) in sorted(thermal.items()):
        p = load_period(root, prev, year, season)
        r = align_passes(p.passes, passes, tiers[:, rural]) >= 3
        u = p.tier[:, sector] >= 3
        dates = np.array([a["date"] for a in p.passes])
        target = targets[TARGET]
        rural_ok = r.sum(1) >= max(100, int(np.ceil(.5*r.shape[1])))
        for minimum in (.05, .30, .50, .80):
            paired = rural_ok & (u[:, target].mean(1) >= minimum)
            supported = target & (date_counts(u[paired], dates[paired]) >= 3)
            n = len(np.unique(dates[paired]))
            if minimum == .05:
                baseline = expected[(expected.sector == "SOUTH") & (expected.year == year)
                                    & (expected.season == season) & (expected.variant == TARGET)
                                    & (expected.scenario == "PRIMARY")].iloc[0]
                if (baseline.supported_cells != supported.sum() or baseline.paired_dates != n
                        or baseline.paired_passages != paired.sum()):
                    raise ValueError("Independent support calculation changed")
                periods[year, season] = supported
            sensitivity.append({"year": year, "season": season, "urban_min_pct": minimum*100,
                                "paired_dates": n, "supported": int(supported.sum()),
                                "coverage_pct": 100*supported.sum()/target.sum()})
        if (year, season) != (2025, "cool"):
            continue
        clusters = list(contiguous_blocks(groups))
        for name, mask in targets.items():
            paired = rural_ok & (u[:, mask].mean(1) >= .05)
            supported = mask & (date_counts(u[paired], dates[paired]) >= 3)
            summaries.extend(contrast(urban_env, rural_env, mask, np.ones(len(groups), bool),
                                      variant=name, support="fixed"))
            if supported.any():
                summaries.extend(contrast(urban_env, rural_env, supported, r[paired].any(0),
                                          variant=name, support="urban_3dates_rural_ever"))
            if name != TARGET:
                continue
            joint = joint_support(urban_env, rural_env, mask, u[paired], r[paired],
                                  dates[paired], groups)
            for i in np.flatnonzero(paired):
                shares = [np.isin(groups[r[i]], ids).mean() for ids in clusters]
                details.extend(contrast(urban_env, rural_env, mask & u[i], r[i],
                                        pass_id=p.passes[i]["pass_id"], date=dates[i],
                                        effective_groups=1/sum(x*x for x in shares),
                                        largest_group_pct=100*max(shares)))
    common = []
    for years in ((2023, 2025, 2026), (2023, 2026), (2015, 2018, 2021, 2023, 2025, 2026)):
        a = np.stack([periods[y, "cool"] for y in years])
        common.append({"years": "|".join(map(str, years)), "target": int(target.sum()),
                       "common_cells": int(a.all(0).sum()), "any_cells": int(a.any(0).sum()),
                       "common_pct": 100*a.all(0).sum()/target.sum()})
    return [pd.DataFrame(x) for x in (summaries, details, sensitivity, common, joint)]


def imagery_review(root, out, xy):
    fig, axes = plt.subplots(2, 3, figsize=(12, 8.4))
    rows = []
    for j, key in enumerate(FRAMES):
        g = frame(key)
        left, right, bottom, top = g.extent
        x, y = xy.T
        use = (x >= left) & (x < right) & (y > bottom) & (y <= top)
        mask = np.zeros((50, 50), bool)
        mask[((top-y[use])//100).astype(int), ((x[use]-left)//100).astype(int)] = True
        fine = mask.repeat(5, axis=0).repeat(5, axis=1)
        for i, season in enumerate(SEASONS):
            with np.load(root / f"results/stage11_cache/{key}_{season}_2024.npz") as values:
                rgb = np.stack([values[k] for k in ("B4", "B3", "B2")], axis=-1)
                obs, water = values["n"], values["water"]
            if (water > obs).any():
                raise ValueError("More water days than visible days")
            rgb[obs == 0] = np.nan
            rgba = np.dstack([np.sqrt(np.clip(rgb/2600, 0, 1)), (obs > 0).astype(float)])
            rgba[obs == 0] = (1, 1, 1, 0)
            ax = axes[i, j]
            ax.imshow(rgba, extent=(0, 5, 0, 5), interpolation="nearest")
            ax.contour(mask.astype(float), levels=[.5], colors=["#ffde45"], linewidths=1,
                       extent=(0, 5, 0, 5), origin="upper")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.plot([.23, 1.23], [.27, .27], color="white", lw=3)
            ax.text(.73, .38, "1 km", ha="center", color="white", fontsize=9)
            if i == 0:
                ax.set_title(f"Grupo {key}  ·  {use.sum()} células", weight="bold")
            if j == 0:
                ax.set_ylabel(("Janeiro–Março", "Junho–Agosto")[i], fontsize=12)
            valid = fine & (obs >= 3)
            rows.append({"group": key, "season": season, "cells_100m": int(use.sum()),
                         "pixels_20m": int(fine.sum()), "pixels_3dates": int(valid.sum()),
                         "median_clear_dates": float(np.median(obs[fine])),
                         "scl_water_once": int((valid & (water >= 1)).sum()),
                         "scl_water_repeated": int((valid & (water >= 2)).sum())})
    if sum(item["cells_100m"] for item in rows) != 2*len(xy):
        raise ValueError("Missing review cells")
    fig.suptitle("KaTembe  /  Inspecção dos núcleos externos em 2024", weight="bold", fontsize=16)
    fig.subplots_adjust(wspace=.02, hspace=.04, top=.90, bottom=.075, left=.05, right=.99)
    fig.text(.5, .025, "Sentinel-2 SR  ·  Medianas RGB a 20 m  ·  Norte acima  ·  Contorno amarelo da etapa 10B  ·  Branco sem observação",
             ha="center", fontsize=10)
    fig.savefig(out / "sentinel_review.png", dpi=170, bbox_inches="tight")
    plt.close(fig)
    return pd.DataFrame(rows)


def plot_balance(out, urban, rural, mask, groups):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4), sharey=True)
    colors = ["#bd4a24", "#006356", "#8351a0"]
    for ax, k, title in zip(axes, ("coast_km", "wc21_80"),
                            ("A   Linha costeira · Natural Earth", "B   Água ligada ao mar · WorldCover 2021")):
        ax.scatter(urban[k][mask], urban["elevation_m"][mask], s=8, c="#6389b0", alpha=.27,
                   edgecolors="none", label=f"Alvo urbano ({mask.sum()})")
        for i, ids in enumerate(contiguous_blocks(groups)):
            use = np.isin(groups, ids)
            ax.scatter(rural[k][use], rural["elevation_m"][use], s=13, c=colors[i], alpha=.76,
                       edgecolors="none", label=f"Grupo {chr(65+i)} ({use.sum()})")
        ax.set_title(title, loc="left", fontsize=11, pad=12, weight="bold")
        ax.set_xlabel("Distância (km)")
        ax.set_xlim(-.2, 11.5 if k == "coast_km" else 6.5)
        ax.grid(alpha=.22)
        ax.set_axisbelow(True)
        for spine in ("top","right"):
            ax.spines[spine].set_visible(False)
    axes[0].set_ylabel("Altitude SRTM (m)")
    fig.suptitle("KaTembe  /  Distribuição ambiental das células urbanas e rurais", fontsize=15, weight="bold")
    fig.subplots_adjust(left=.08, right=.98, bottom=.22, top=.81, wspace=.11)
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=4, loc="lower center",
               markerscale=2, frameon=False, bbox_to_anchor=(.5,.05))
    fig.text(.5,.02,"Alvo DW2025_10 e núcleos fixos da etapa 10B  ·  Cada ponto representa uma célula de 100 m",
             fontsize=9, ha="center")
    fig.savefig(out/"environmental_support.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def run(root, folder="stage11a"):
    root = Path(root).resolve()
    base = root / "results/stage10b"
    if not folder.isidentifier() or not folder.startswith("stage11a"):
        raise ValueError("Choose a separate stage11a folder")
    destination = base.parent / folder
    if destination.exists():
        raise FileExistsError(destination)
    manifest, _, expected, _ = verify(base)
    for path, digest in manifest["inputs_sha256"].items():
        if sha(root / path) != digest:
            raise ValueError(f"Stage 10B input changed: {path}")
    context, strata = expansion(root)
    prev, old, targets, _, _ = inputs(root, context, strata)
    data, count, thermal, _, _ = evidence(root, context)
    fixed = read_sets(root, context)
    rural = fixed["SOUTH"]
    sector = prev.vector(prev.sectors()["SOUTH"])
    targets = {k: v[sector] for k, v in targets.items()}
    xy = centres(context, rural)
    urban_xy = centres(prev, sector)
    groups = group_ids(context)[rural]
    path, water = fetch(root)
    imagery = fetch_imagery(root)
    env = ("coast_km", "elevation_m", "slope_deg", "river_km")
    urban_env = {k: old[k][sector] for k in env}
    rural_env = {k: data[k][rural] for k in env}
    for k, dist in water_proxies(path, np.vstack((urban_xy, xy))):
        urban_env[k], rural_env[k] = dist[:len(urban_xy)], dist[len(urban_xy):]
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        out = Path(temp)/folder
        out.mkdir()
        imagery_review(root, out, xy).to_csv(out/"sentinel_review.csv", index=False)
        tables = audit_support(root, prev, sector, thermal, rural, groups, targets,
                               urban_env, rural_env, expected)
        for name, table in zip(("balance", "by_pass", "coverage_threshold", "common_cells_by_year", "joint_support"), tables):
            table.to_csv(out/(name+".csv"), index=False)
        grid = spatial_stress(context, prev, old, data, count, fixed)
        grid.to_csv(out/"grid_sensitivity.csv", index=False)
        plot_balance(out, urban_env, rural_env, targets[TARGET], groups)
        profile = []
        for ids in contiguous_blocks(groups):
            use = np.isin(groups, ids)
            profile.append({"ids": "|".join(map(str, ids)), "cells": int(use.sum()),
                            **{k: np.median(a[use]) for k, a in rural_env.items()}})
        pd.DataFrame(profile).to_csv(out/"cluster_medians.csv", index=False)
        save_json(out/"audit_manifest.json", {
            **provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS}),
            "approved": False, "suhi_computed": False, "post_selection": True,
            "stage10b_sha256": sha(base/"expanded_validation_manifest.json"),
            "stage10b_inputs_checked": len(manifest["inputs_sha256"]),
            "water": water, "sentinel": imagery, "qa": "PRIMARY", "target": TARGET,
            "outputs_sha256": {p.name: sha(p) for p in out.iterdir()},
        })
        out.rename(destination)
    return destination


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", default="stage11a")
    print(run(Path("."), parser.parse_args().folder))
