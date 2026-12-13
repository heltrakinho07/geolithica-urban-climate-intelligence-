"""Offline integrity checks for the complete local stage 10B product."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from pipeline.expanded_evidence import read_json
from pipeline.expanded_validation import validate_counts
from pipeline.reference_validation import sha
from pipeline.validation_grid import SECTORS


def verify(out):
    out = Path(out)
    meta = read_json(out / "expanded_validation_manifest.json")
    if meta["approved"] is not False or meta["suhi_computed"] is not False:
        raise ValueError("This review must be independent of approval or SUHI")
    for name, digest in meta["outputs_sha256"].items():
        if Path(name).name != name or sha(out / name) != digest:
            raise ValueError(f"Changed review product {name}")
    inventory = pd.read_csv(out / "expanded_block_review.csv")
    if (inventory.block_id.duplicated().any() or len(inventory) != meta["unique_blocks"]
            or inventory.initial_cells.sum() != meta["distinct_cells"]
            or inventory.optically_stable.sum() != meta["stable_cells"]):
        raise ValueError("Block inventory inconsistent with manifest")
    qa = pd.read_csv(out / "cross_grid_audit.csv")
    if qa.differences.sum() or meta["cross_grid_differences"]:
        raise ValueError("Review cross-grid discrepancies before interpreting the data")
    support = pd.read_csv(out / "expanded_paired_support.csv")
    limited = pd.read_csv(out / "paired_support_under_30km.csv")
    key = ["year", "season", "scenario", "sector", "variant"]
    if not support[key].equals(limited[key]):
        raise ValueError("Unmatched sensitivity rows")
    expected_shape = (meta["grid"]["height"], meta["grid"]["width"])
    with np.load(out / "expanded_fixed_cores.npz", allow_pickle=False) as stored:
        masks = {k: stored[f"EXP_{k}"] for k in SECTORS}
    for sector, mask in masks.items():
        if mask.dtype != np.bool_ or mask.shape != expected_shape:
            raise ValueError("Incompatible mask grid")
        rows = inventory[(inventory.nearest_sector == sector)
                         & (inventory.decision == "provisional_match")]
        if mask.sum() != meta["matched_cells"][sector] or mask.sum() != rows.fixed_cells.sum():
            raise ValueError(f"Sector membership mismatch for {sector}")
        for frame, blocks in [(support, rows), (limited, rows[rows.core_under_30km])]:
            selected = frame[frame.sector == sector]
            if not (selected.rural_cells.eq(blocks.fixed_cells.sum()).all()
                    and selected.rural_blocks.eq(len(blocks)).all()):
                raise ValueError(f"Rural denominator changed for {sector}")
            if not len(blocks) and (selected.reporting_gate.any() or selected.paired_dates.any()):
                raise ValueError("Reported support with no rural reference")
    validate_counts(inventory, masks, np.ones(expected_shape, bool), support)
    return meta, inventory, support, limited


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?", default=Path("results/stage10b"))
    result, *_ = verify(parser.parse_args().folder)
    print("Verified provisional external cells:", result["matched_cells"])
