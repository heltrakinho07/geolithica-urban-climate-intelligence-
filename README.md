# GeoClimate Urban | GEOLÍTHICA
GEO-RDI-2027-001 — Integrating GeoAI and WebGIS for Urban Heat Island Monitoring and Climate-Resilient Planning in Maputo, Mozambique.
Research period 2015–2026; target MSCC 2027. No empirical findings yet.

## Quick start
Python 3.11+: create a virtual environment and install `pip install -r requirements.txt`. Copy config/study.example.json to config/study.json. Convert verified boundaries using `python -m pipeline.boundaries path/to/boundaries.shp data/validation/maputo.geojson` (select Maputo features beforehand). Supply separately reviewed rural reference GeoJSON. Record provenance in data/metadata. Set boundary_reviewed only after review and provide your Earth Engine Cloud project. Authenticate with `earthengine authenticate`.
- Pilot: `python -m pipeline.export --year 2025 --season warm`. Add `--submit` to start Drive exports. Inspect pilot then use `--all --submit` to process 24 seasons. Download TIFF/CSV files into data/raw.
- Analysis: `python -m pipeline.analyze`
- GeoAI: `python -m pipeline.model`
- WebGIS: `python -m pipeline.publish` then `uvicorn backend.main:app --reload`; open http://127.0.0.1:8000.
- Tests: `python -m pytest`.
See docs/data-contract.md, research/protocol.md and research/manuscript.md. This is a starter implementation, not a validated research result. Public repository: do not upload credentials, proprietary source data or confidential findings. GeoMoz integration awaits API and licence review. No licence for code reuse has yet been selected.
