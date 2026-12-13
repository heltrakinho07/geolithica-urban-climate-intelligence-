"""Stage 12B. Produce auditable evidence, no fitted model exports or SUHI."""
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from pipeline.drivers_data import static, annual
from pipeline.drivers_models import evaluate, SETS, SEED
from pipeline.drivers_pairs import audit, detector_audit, RULES
from pipeline.drivers_sources import YEARS
from pipeline.experiment import provenance, save_json
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.validation_grid import validation_grid


def decisions(scores):
    rows = []
    for width, part in scores[scores.fold >= 0].groupby("buffer"):
        m = part.pivot(index="fold", columns=["model", "features"], values="mae")
        if len(m) != 4 or m.isna().any().any() or part.n.min() < 100:
            raise ValueError("Incomplete holdout comparison")
        for method in ("RF", "XGB"):
            full = m[method, "full"]
            zero = int((full < m["zero","none"]).sum())
            base = int((full < m[method,"base"]).sum())
            rows.append({"buffer": width, "model": method, "beats_zero": zero, "beats_base": base,
                         "beats_no_ndvi": int((full < m[method,"spectral"]).sum()),
                         "screen": zero == 4 and base >= 3})
    return pd.DataFrame(rows)


def run(root, name="stage12b"):
    if not name.isidentifier() or not name.startswith("stage12b") or name == "stage12b_cache":
        raise ValueError("Use a new 12B destination")
    out = root/"results"/name
    if out.exists():
        raise FileExistsError(out)
    context = validation_grid(root)
    f = static(root, context)
    land = context.vector(context.land)
    study, sources, optical = {}, {}, []
    for year in YEARS:
        data, period, info, rows = annual(root, context, f, year)
        study[year] = (data, period)
        sources[str(year)] = info
        optical.extend(rows)
    tables = {"optical": pd.DataFrame(optical)}
    folder = root/"results/stage12a"
    tables["sample"], tables["detector_blocks"] = detector_audit(f, folder)
    tables["matching"], tables["pairs"] = audit(*study[2025], land)
    tables.update(evaluate(study, land))
    tables["screen"] = decisions(tables["scores"])
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"results"
        dest.mkdir()
        for key, frame in tables.items():
            frame.to_csv(dest/(key+".csv"), index=False)
        metadata = provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS})
        for lib in ("scipy", "xgboost", "scikit-learn"):
            metadata["versions"][lib] = version(lib)
        files = ["docs/drivers-protocol.md", "results/stage12a/manifest.json",
                 "results/stage12a/review_sample.csv", "results/stage12a/sampling_key.csv",
                 "results/stage11b_design/design.json"]
        save_json(dest/"manifest.json", {
            **metadata, "suhi": False, "operational": False, "independent_labels": False,
            "test_year": 2026, "training_years": [2023, 2025], "sector_model": "SOUTH",
            "sets": SETS, "seed": SEED, "constraints": RULES, "archives": sources,
            "inputs": {k: sha(root/k) for k in files},
            "outputs": {p.name: sha(p) for p in dest.iterdir()}})
        dest.rename(out)
    print(tables["scores"].query("fold == -1").round(4).to_string(index=False))
    print(tables["screen"].to_string(index=False))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", default="stage12b")
    run(Path.cwd(), parser.parse_args().folder)
