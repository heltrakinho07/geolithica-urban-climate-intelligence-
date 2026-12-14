# GeoClimate Urban | GEOLÍTHICA

GEO-RDI-2027-001 — Integrating GeoAI and WebGIS for Urban Heat Island Monitoring and Climate-Resilient Planning in Maputo, Mozambique.

Research period 2015–2026. Target MSCC 2027.

## Python and Jupyter on Windows

Run these commands in PowerShell from the repository root. Select the **GeoClimate Urban** kernel when opening the notebooks in VS Code or JupyterLab.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-notebooks.txt
.\.venv\Scripts\python.exe -m ipykernel install --user --name geoclimate --display-name "GeoClimate Urban"
.\.venv\Scripts\earthengine.exe authenticate --auth_mode=localhost
```

Authenticate with a Google account that can read the Maputo districts table and use the Cloud project configured in [study.example.json](config/study.example.json). The [Earth Engine authentication guide](https://developers.google.com/earth-engine/guides/auth) describes project registration and API access. For command-line processing without Jupyter, install `requirements.txt`.

## Resultados publicados

Consulte o [índice de resultados experimentais](docs/resultados-2025/README.md) para os
relatórios científicos, tabelas, mapas, inventários e máscaras rurais provisórias.
Os notebooks 01–09 e os manifestos documentam como os resultados foram produzidos.
O piloto SUHI 2025 aguarda uma referência rural utilizável e aprovação científica.

**Etapa 12E** · [Vegetação e temperatura em Maputo](docs/resultados-2025/stage12e/relatorio_12e.md) · [Artigo 06 em revisão](docs/resultados-2025/stage12e/article_06.md) · [Notebook](notebooks/12e_green_infrastructure.ipynb)

A integração com GeoMoz permitiu verificar os sete distritos. Em Junho–Agosto de 2025 os locais com menor NDVI foram mais quentes em 2,23 °C nos blocos observados do norte e 1,80 °C em KaTembe. Não houve núcleos suficientes para medir o arrefecimento de parques.

**Etapa 12D** · [Morfologia e regressão espacial](docs/resultados-2025/stage12d/relatorio_12d.md) · [Mapas](docs/resultados-2025/stage12d/errors.png) · [Intervalos de ganho](docs/resultados-2025/stage12d/gain.png) · [Notebook](notebooks/12d_spatial_drivers.ipynb)

Em 2024, a vizinhança de 500 m reduziu o erro médio absoluto em 0,005 °C no norte e aumentou-o em 0,042 °C em KaTembe. Mantemos a regressão linear como referência experimental. A cobertura costeira no norte foi de apenas 12,0%.

**Etapa 12C** · [Transferência espacial e estabilidade temporal](docs/resultados-2025/stage12c/relatorio_12c.md) · [Mapas](docs/resultados-2025/stage12c/maps.png) · [Notebook](notebooks/12c_spatial_transfer.ipynb)

Treinámos modelos em KaTembe e avaliámos 2022 e 2026 em KaTembe e no norte continental. Os erros persistem em zonas semelhantes. A avaliação é retrospectiva e limitada às células observadas.

**Etapa 12B** · [Factores ambientais e viabilidade GeoAI](docs/resultados-2025/stage12b/relatorio_12b.md) · [Notebook de revisão](notebooks/12b_environmental_drivers.ipynb)

Em KaTembe, os índices espectrais melhoraram a estimativa da variação térmica relativa. Faltaram pares para isolar o efeito da vegetação sob condições espectrais semelhantes. A avaliação é exploratória, com teste espacial em 2026. Para repetir os ajustes usar `requirements-drivers.txt`.

**Etapa 12A** · [Temperatura de superfície dentro de Maputo](docs/resultados-2025/stage12a/relatorio_12a.md) · [Notebook de revisão](notebooks/12a_intraurban_feasibility.ipynb)

Em KaTembe, as áreas de NDVI baixo apresentaram maior temperatura de superfície na época fresca nos 24 blocos comuns a 2023, 2025 e 2026. A avaliação da classificação com rótulos independentes continua pendente. Não foi calculada SUHI.

**Etapa 11B** · [Parecer sobre as referências externas](docs/resultados-2025/stage11b/relatorio_11b.md) · [Notebook de revisão](notebooks/11b_environmental_matching.ipynb)

Em Junho–Agosto de 2024, 596 de 2 995 células do alvo de KaTembe tiveram dois parceiros rurais comparáveis em três datas. O limiar de 50% não foi alcançado. A recomendação é manter Maputo e avaliar a variação térmica dentro do município.

## Maputo pilot

1. Run [01_study_area.ipynb](notebooks/01_study_area.ipynb) to check the district count, area, fields and boundaries of the Maputo table.
2. Run [02_landsat_quality_control.ipynb](notebooks/02_landsat_quality_control.ipynb) for the January–March 2025 pilot. It reports per-scene cumulative pixel coverage, writes a CSV under `results/` and maps valid observation counts. Use `season = "cool"` for June–August and `landsat8_only = True` for the sensor sensitivity check.
3. Copy `config/study.example.json` to `config/study.json`. Review and record the study boundaries using [the Maputo setup guide](docs/maputo-setup.md). Supply a separately reviewed rural reference geometry at `reference` before running the seasonal LST/SUHI export. Set `boundary_reviewed` after documenting the review.

## 2025 mask, season and reference experiments

Run these notebooks in order using the **GeoClimate Urban** kernel. They use
the Python Earth Engine API and the Maputo districts asset.

1. [03_qa_sensitivity_analysis.ipynb](notebooks/03_qa_sensitivity_analysis.ipynb)
   runs 60 settings per season. It writes `results/qa_sensitivity_2025.csv`,
   coverage by district, the scene inventory, ST_QA distributions and matched pixel tables.
2. [04_seasonal_comparison.ipynb](notebooks/04_seasonal_comparison.ipynb)
   compares January–March with June–August in Landsat 8/9 on aligned rasters,
   with administrative and eligible-land denominators.
3. [05_rural_reference_selection.ipynb](notebooks/05_rural_reference_selection.ipynb)
   screens the 5–30 km belt and maps candidate footprints for scientific review.
   The screen does not set the production rural reference.

The processing notebooks reuse the existing local experiment outputs on re-run.
Set `reprocessar = True` in notebook 03 or 05 to recompute with Earth Engine.
See the [methodology](docs/experiment-methods-2025.md) for definitions, sources and
limitations. Keep run products and Earth Engine credentials local. Review coverage,
matched-pixel results and rural candidates before authorizing historical processing.

## Rural review and thermal robustness

Run [06_rural_reference_validation.ipynb](notebooks/06_rural_reference_validation.ipynb)
and [07_temporal_qa_validation.ipynb](notebooks/07_temporal_qa_validation.ipynb)
after the 2025 baseline. The 125 original blocks feed an auditable fixed-mask
screen, simultaneous-passage coverage and six-year seasonal QA tests. Review
the [published rural validation report](docs/resultados-2025/relatorio_validacao_rural.md), the candidate tables and the review map.

[08_suhi_pilot_2025.ipynb](notebooks/08_suhi_pilot_2025.ipynb) requires explicit
scientific approval bound to the reviewed mask hashes. See the
[validation methodology](docs/validation-methods.md) for the datasets,
selection rules, output definitions and approval record.

## Stage 09 — Availability-first reference redesign

Run [09_rural_reference_redesign.ipynb](notebooks/09_rural_reference_redesign.ipynb) or `python -m pipeline.reference_redesign` after notebooks 03, 05, 06 and 07. See [the redesign methodology](docs/reference-redesign.md). The optional expanded search is `python -m pipeline.reference_expansion`. Stage 09 writes separate unapproved products under results/stage09; stage 08 stays gated.

## Stage 10 — Urban targets and external references

[Stage 10A](docs/urban-benchmark-audit.md) compares ten built-area targets. The [stage 10B workflow](docs/expanded-validation.md) checks the 2–50 km expansion for optical stability, environmental similarity and simultaneous QA support across six sampled years. Use the [review notebook](notebooks/10b_expanded_reference_validation.ipynb) after running the Python modules. The data checks do not authorize SUHI or full historical processing.

## Stage 11A — Scientific review

The [KaTembe review](docs/resultados-2025/stage11a/parecer_cientifico.md) reproduces paired coverage and tests environmental overlap, grid sensitivity and seasonal optical evidence. The provisional external baseline remains unapproved. Run `python -m pipeline.scientific_audit` with the original local stage 10B inputs and Earth Engine access.

## Other project commands

Use the virtual environment's Python for each command below.

- Pilot export preview. `python -m pipeline.export --year 2025 --season warm`
- Drive pilot export. Add `--submit` to the pilot command after reviewing the reference and scientific parameters. Store the downloaded TIFF/CSV outputs in `data/raw/`.
- Analysis. `python -m pipeline.analyze`
- GeoAI. `python -m pipeline.model`
- WebGIS. Run `python -m pipeline.publish`, then `uvicorn backend.main:app --reload` and open [the local site](http://127.0.0.1:8000).
- Tests. `python -m pytest`

See the [data contract](docs/data-contract.md), [scientific protocol](research/protocol.md) and [manuscript](research/manuscript.md). The public repository contains the processing code and derived experimental results. Keep credentials, proprietary source data and confidential findings local. GeoMoz integration awaits API and licence review. A code reuse licence is pending.
