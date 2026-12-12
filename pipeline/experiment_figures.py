"""Scientific plots from the 2025 study's Earth Engine experiment outputs."""

import json

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from pipeline.experiment_grid import Grid
from pipeline.qa_sensitivity import (
    BASELINE, BROAD_SUPPORT, DISTANCES, MIN_OBSERVATIONS, QA_LIMITS, SEASONS,
    STRICT_DISTANCE_COMPARISON,
)
from pipeline.seasonal import load_experiment, scenario_rasters


BLUE, RED, GREEN, DARK = "#24618a", "#b7462b", "#21846f", "#233744"


def _save(fig, path):
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    return path


def _matrix(table, name):
    return table.pivot(index="max_st_qa_k", columns="min_st_cdist_km", values=name).reindex(
        index=QA_LIMITS, columns=DISTANCES
    ).to_numpy()


def _heat(ax, data, cmap, vmin, vmax, fmt):
    im = ax.imshow(data, vmin=vmin, vmax=vmax, cmap=cmap, aspect="auto")
    ax.set_xticks(range(len(DISTANCES)), ["0", "0,25", "0,5", "1"])
    ax.set_yticks(range(len(QA_LIMITS)), QA_LIMITS)
    for (row, col), value in np.ndenumerate(data):
        label = format(value, fmt) if np.isfinite(value) else "—"
        colour = "white" if np.isfinite(value) and abs(value - (vmax + vmin) / 2) > (
            (vmax - vmin) * 0.26
        ) and (cmap != "YlGnBu" or value > vmax / 2) else DARK
        if cmap == "YlGnBu" and np.isfinite(value):
            colour = "white" if value > 0.63 * vmax else DARK
        ax.text(col, row, label, ha="center", va="center", fontsize=8, color=colour)
    return im


def _coverage_plots(results):
    frame = pd.read_csv(results / "qa_sensitivity_2025.csv")
    fig, axes = plt.subplots(2, 3, figsize=(10.4, 6.6), layout="constrained")
    for row, (season, label) in enumerate(SEASONS.items()):
        for col, minimum in enumerate(MIN_OBSERVATIONS):
            ax = axes[row, col]
            table = frame[(frame.season == season) & (frame.min_observations == minimum)]
            im = _heat(ax, _matrix(table, "eligible_coverage_pct"), "YlGnBu", 0, 100, ".1f")
            ax.set_title(f"{label} · ≥{minimum} obs.")
            ax.set_xlabel("ST_CDIST mínimo (km)")
            if col == 0:
                ax.set_ylabel("ST_QA máximo (K)")
    fig.colorbar(im, ax=axes, label="Terra elegível com suporte (%)", shrink=0.8)
    fig.suptitle("Cobertura térmica de Maputo em 2025")
    return _save(fig, results / "qa_coverage_heatmaps_2025.png")


def _axes_map(ax, grid, background=None):
    extent = np.asarray(grid.extent) / 1000
    if background is not None:
        ax.imshow(np.where(background, 1.0, np.nan), extent=extent, origin="upper",
                  cmap=ListedColormap(["#e6ebee"]), vmin=0, vmax=1, interpolation="nearest")
    ax.set_aspect("equal")
    ax.tick_params(labelsize=7)
    ax.set_xlabel("Este UTM (km)", fontsize=8)
    return extent


def _coverage_maps(results):
    grid, cache = load_experiment(results)
    fig, axes = plt.subplots(2, 3, figsize=(11, 7.3), layout="constrained")
    with cache:
        domain = cache["land"].astype(bool)
        options = (BASELINE, STRICT_DISTANCE_COMPARISON, BROAD_SUPPORT)
        maximum = max(float(scenario_rasters(cache, season, option)[0].max())
                      for season in SEASONS for option in options)
        for row, (season, label) in enumerate(SEASONS.items()):
            for col, option in enumerate(options):
                qa, distance, minimum = option
                ax = axes[row, col]
                extent = _axes_map(ax, grid, domain)
                count, _, _ = scenario_rasters(cache, season, option)
                im = ax.imshow(np.where(domain & (count >= minimum), count, np.nan),
                               extent=extent, origin="upper", vmin=1, vmax=max(2, maximum),
                               cmap="viridis", interpolation="nearest")
                ax.set_title(f"{label} · {qa} K / {distance:g} km / ≥{minimum}", fontsize=9)
                if col == 0:
                    ax.set_ylabel("Norte UTM (km)", fontsize=8)
    fig.colorbar(im, ax=axes, label="Observações válidas por célula", shrink=0.8)
    fig.suptitle("Suporte espacial das composições Landsat · EPSG:32736")
    return _save(fig, results / "qa_coverage_maps_2025.png")


def _qa_distributions(results):
    _, cache = load_experiment(results)
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.9), layout="constrained", sharey=True)
    bins = np.arange(0, 20.25, 0.25)
    with cache:
        land = cache["land"].astype(bool)
        for ax, (season, label) in zip(axes, SEASONS.items()):
            datasets = [
                (cache[f"{season}_native_qa"][land], "Disponibilidade térmica nativa", "#647483"),
                (cache[f"{season}_structural_qa"][land], "Após máscaras estruturais", BLUE),
            ]
            for option, color in ((BASELINE, RED), (STRICT_DISTANCE_COMPARISON, GREEN)):
                max_qa, dist, minimum = option
                count, _, qa = scenario_rasters(cache, season, option)
                datasets.append((qa[land & (count >= minimum)],
                                 f"{max_qa} K / {dist:g} km / ≥{minimum}", color))
            for values, legend, color in datasets:
                valid = values[np.isfinite(values)]
                if not valid.size:
                    ax.plot([], [], color=color, label=f"{legend} (n=0)")
                    continue
                hist, _ = np.histogram(valid, bins=bins)
                hist[-1] += np.count_nonzero(valid > bins[-1])
                ax.stairs(hist / len(valid) * 100, bins, color=color,
                          label=f"{legend} (n={len(valid):,})")
            ax.set_title(label)
            ax.set_xlabel("ST_QA mediano por célula (K)")
            ax.legend(fontsize=7, frameon=False)
    axes[0].set_ylabel("Células da distribuição por intervalo (%)")
    fig.suptitle("Incerteza térmica antes e depois das máscaras · último intervalo inclui >20 K")
    return _save(fig, results / "qa_uncertainty_2025.png")


def _matched_temperatures(results):
    table = pd.read_csv(results / "qa_common_pixels_2025.csv")
    matched = table.query("min_observations == 3")
    values = matched.delta_median_c.abs().dropna()
    vmax = max(0.25, float(values.max()) if len(values) else 0.0)
    fig, axes = plt.subplots(2, 2, figsize=(8.7, 6.8), layout="constrained")
    for row, (season, label) in enumerate(SEASONS.items()):
        group = matched[matched.season == season]
        delta = _heat(axes[row, 0], _matrix(group, "delta_median_c"), "RdBu_r", -vmax, vmax, ".2f")
        max_count = max(1, matched.common_pixels.max())
        nmap = _heat(axes[row, 1], _matrix(group, "common_pixels"), "YlGnBu", 0, max_count, ".0f")
        axes[row, 0].set_title(f"{label} · diferença mediana (°C)", fontsize=10)
        axes[row, 1].set_title(f"{label} · células em comum", fontsize=10)
        for ax in axes[row]:
            ax.set_xlabel("ST_CDIST mínimo (km)")
        axes[row, 0].set_ylabel("ST_QA máximo (K)")
    fig.colorbar(delta, ax=axes[:, 0], label="Cenário − comparação (°C)", shrink=0.72)
    fig.colorbar(nmap, ax=axes[:, 1], label="Células em comum", shrink=0.72)
    fig.suptitle("Temperatura em suporte comum · comparação 6 K, 1 km e ≥3 observações")
    return _save(fig, results / "qa_common_temperature_2025.png")


def qa_figures(results):
    return [_coverage_plots(results), _coverage_maps(results), _qa_distributions(results),
            _matched_temperatures(results)]


def seasonal_figures(results):
    grid, cache = load_experiment(results)
    inventory = pd.read_csv(results / "seasonal_scene_availability_2025.csv")
    option = STRICT_DISTANCE_COMPARISON
    minimum = option[2]
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.7), layout="constrained")
    with cache:
        land = cache["land"].astype(bool)
        warm, cool = [scenario_rasters(cache, season, option) for season in SEASONS]
        common = land & (warm[0] >= minimum) & (cool[0] >= minimum)
        for index, ((season, label), series, colour) in enumerate(
            zip(SEASONS.items(), (warm, cool), (RED, BLUE))
        ):
            valid = land & (series[0] >= minimum)
            for support, linestyle, name in ((valid, "-", "suporte próprio"),
                                              (common, "--", "suporte comum")):
                values = np.sort(series[1][support])
                if values.size:
                    axes[0].step(values, np.arange(1, len(values) + 1) / len(values),
                                 where="post", color=colour, linestyle=linestyle,
                                 label=f"{label} · {name}")
            sensor = (inventory[(inventory.season == season) &
                                (inventory.PROCESSING_LEVEL == "L2SP")]
                      .set_index("SPACECRAFT_ID")["scenes"])
            start = 0
            for satellite, shade in (("LANDSAT_8", "#43789c"), ("LANDSAT_9", "#69ac9a")):
                count = sensor.get(satellite, 0)
                axes[1].bar(index, count, bottom=start, color=shade,
                            label=satellite.replace("_", " ") if not index else None)
                axes[1].text(index, start + count / 2, str(count), va="center", ha="center",
                             color="white" if count else DARK)
                start += count
        extent = _axes_map(axes[2], grid, land)
        membership = (warm[0] >= minimum).astype(int) + 2 * (cool[0] >= minimum)
        cmap = ListedColormap([RED, BLUE, GREEN])
        axes[2].imshow(np.where(land & (membership > 0), membership, np.nan),
                       extent=extent, origin="upper", cmap=cmap,
                       norm=BoundaryNorm([0.5, 1.5, 2.5, 3.5], 3), interpolation="nearest")
        axes[2].legend(handles=[Patch(color=c, label=n) for c, n in (
            (RED, "Jan–Mar"), (BLUE, "Jun–Ago"), (GREEN, "Ambos"),
        )], fontsize=7, loc="upper right", frameon=False)
    axes[0].set(title="Distribuição acumulada da LST", xlabel="LST mediana por célula (°C)",
                ylabel="Fração acumulada")
    if axes[0].get_legend_handles_labels()[0]:
        axes[0].legend(frameon=False, fontsize=7)
    axes[1].set(title="Cenas térmicas L2SP", ylabel="Cenas",
                xticks=[0, 1], xticklabels=list(SEASONS.values()))
    axes[1].legend(frameon=False, fontsize=7)
    axes[2].set_title("Suporte terrestre por época")
    fig.suptitle("Comparação exploratória · 5 K / 1 km / ≥3 observações")
    return [_save(fig, results / "seasonal_comparison_2025.png")]


def rural_figures(results):
    manifest = json.loads((results / "rural_manifest_2025.json").read_text(encoding="utf-8"))
    grid = Grid(**manifest["grid"])
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 6.0), layout="constrained")
    with np.load(results / "rural_aligned_2025.npz", allow_pickle=False) as data:
        admin, ring = data["aoi"], data["ring"]
        for ax in axes:
            extent = _axes_map(ax, grid, ring)
            ax.imshow(np.where(admin, 1, np.nan), extent=extent, origin="upper",
                      cmap=ListedColormap([DARK]), vmin=0, vmax=1, interpolation="nearest")
        axes[0].imshow(np.where(data["stable"], 1, np.nan), extent=extent, origin="upper",
                       cmap=ListedColormap(["#819784"]), vmin=0, vmax=1, interpolation="nearest")
        axes[0].imshow(np.where(data["matching"], 1, np.nan), extent=extent, origin="upper",
                       cmap=ListedColormap([GREEN]), vmin=0, vmax=1, interpolation="nearest")
        axes[1].imshow(np.where(data["blocks"] > 0, 1, np.nan), extent=extent, origin="upper",
                       cmap=ListedColormap([GREEN]), vmin=0, vmax=1, interpolation="nearest")
    axes[0].set_title("Estabilidade e semelhança ambiental")
    axes[0].set_ylabel("Norte UTM (km)", fontsize=8)
    axes[1].set_title(f"Pegadas elegíveis em {manifest['candidate_count']} células de 1 km")
    fig.legend(handles=[Patch(color=c, label=n) for c, n in (
        (DARK, "Maputo"), ("#e6ebee", "Faixa 5–30 km"),
        ("#819784", "Cobertura estável e suporte óptico"),
        (GREEN, "Correspondência ambiental ou pegada candidata"),
    )], loc="outside lower center", ncol=2, fontsize=8, frameon=False)
    fig.suptitle("Triagem rural exploratória · EPSG:32736 · sem selecção definitiva")
    return [_save(fig, results / "rural_candidates_2025.png")]
