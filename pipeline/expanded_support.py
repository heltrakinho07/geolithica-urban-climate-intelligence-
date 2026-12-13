"""Deduplicated QA tiers in the remaining five experimental years."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from pipeline.expanded_evidence import cache_dir, expansion, extract
from pipeline.validation_grid import YEARS


def fetch_support(root, workers=3):
    folder = cache_dir(root, expansion(root)[0])
    folder.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tasks = [pool.submit(extract, root, folder, season, (year,))
                 for year in YEARS if year != 2025 for season in ("warm", "cool")]
        for future in as_completed(tasks):
            print(future.result(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args()
    fetch_support(args.root.resolve())
