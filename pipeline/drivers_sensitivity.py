"""Post-hoc RF sensitivity. Keep a fixed thermal reference across both buffer widths."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor

from pipeline.drivers_data import annual, static
from pipeline.drivers_models import BASE, LCZ, SEED, centred, metrics, partition
from pipeline.drivers_sources import YEARS
from pipeline.validation_grid import validation_grid

VARIANTS = {"base": [], "ndmi": ["ndmi"], "bsi": ["bsi"], "ndvi": ["ndvi20"],
            "spectral": ["ndmi", "bsi"], "full": ["ndmi", "bsi", "ndvi20"]}


def evaluate(study, land, reference):
    output = []
    mask = (study[2025][0].sector == "SOUTH").to_numpy()
    xy = study[2025][0].loc[mask, ["x","y"]].to_numpy()
    region = xy[:, 0]//5000*10000 + xy[:, 1]//5000
    for fold in range(4):
        common, test, _ = partition(xy, fold, 2000)
        sets = {}
        for year, (frame, p) in study.items():
            values = np.where(p.tier[:, land][:, mask] >= 3, p.lst[:, land][:, mask], np.nan)
            y, _ = centred(values, [entry["date"] for entry in p.passes], common)
            f = frame.loc[mask].copy()
            f["target"] = y
            f["area"] = region
            for n, col in enumerate(LCZ):
                f[col] = f.lcz.eq(n).astype(int)
            sets[year] = f
        hold = sets[2026]
        hold = hold[test & hold.complete & hold.target.notna()]
        for width in (1000, 2000):
            train, same, _ = partition(xy, fold, width)
            np.testing.assert_array_equal(test, same)
            fit = pd.concat([sets[y][train & sets[y].complete & sets[y].target.notna()]
                             for y in (2023, 2025)])
            for variant, extra in VARIANTS.items():
                features = BASE + LCZ + extra
                rf = RandomForestRegressor(n_estimators=120, max_depth=6, min_samples_leaf=10,
                                           random_state=SEED, n_jobs=3)
                rf.fit(fit[features].to_numpy(float), fit.target.to_numpy())
                pred = rf.predict(hold[features].to_numpy(float))
                actual = hold.target.to_numpy()
                if width == 2000 and variant in ("base", "spectral", "full"):
                    previous = reference[(reference.buffer == width) & (reference.fold == fold)
                                         & (reference.model == "RF") & (reference.features == variant)]
                    np.testing.assert_allclose(metrics(actual, pred)["mae"], previous.mae.item(),
                                               rtol=0, atol=1e-8)
                for area, ix in hold.groupby("area").indices.items():
                    output.append({"buffer": width, "fold": fold, "region": area,
                                   "features": variant, **metrics(actual[ix], pred[ix])})
            print("Fixed reference", fold, width, flush=True)
    return pd.DataFrame(output)


if __name__ == "__main__":
    root = Path.cwd()
    context = validation_grid(root)
    f = static(root, context)
    study = {y: annual(root, context, f, y)[:2] for y in YEARS}
    output = root/"results/stage12b"
    table = evaluate(study, context.vector(context.land), pd.read_csv(output/"scores.csv"))
    table.to_csv(output/"fixed_reference.csv", mode="x", index=False)
