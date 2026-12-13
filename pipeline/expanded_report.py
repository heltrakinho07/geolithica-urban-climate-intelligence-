"""Map and decision tables for the 10B scientific review."""
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from pipeline.validation_grid import SECTOR_NAMES, YEARS, SCENARIOS, _map_on_grid

COLORS = {"NORTH": "#16467c", "SOUTH": "#08775e", "ISLAND": "#bc6213"}


def number(n):
    return f"{n:,.2f}".replace(",", " ").replace(".", ",")


def review_map(out, context, previous, stable, fixed):
    fig, axes = plt.subplots(1, 2, figsize=(11, 6.6), sharex=True, sharey=True)
    bounds = np.array(context.grid.extent) / 1000
    municipality = _map_on_grid(previous.grid, context.grid, previous.district) > 0
    x0, _, _, y1 = bounds
    r, c = np.nonzero(context.active)
    x, y = x0+(c+.5)/10, y1-(r+.5)/10
    for ax, title in zip(axes, ("A   Estabilidade óptica", "B   Correspondência ambiental")):
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=10)
        ax.set(aspect="equal", xlabel="Este UTM (km)", xlim=(396, 500), ylim=(7064, 7196))
        ax.contourf(municipality, levels=[.5, 1.5], colors=["#555560"],
                    origin="upper", extent=bounds)
        ax.scatter(x, y, s=.4, c="#d2d6dc", marker="s", linewidths=0)
        ax.grid(color="#d7dce1", linewidth=.4, alpha=.6)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_visible(False)
    axes[0].scatter(x[stable], y[stable], s=.45, c="#66539b", marker="s", linewidths=0)
    axes[0].set_ylabel("Norte UTM (km)")
    for sector, mask in fixed.items():
        axes[1].scatter(x[mask], y[mask], s=.65, c=COLORS[sector], marker="s", linewidths=0)
        if mask.any():
            from pipeline.reference_redesign import group_ids
            blocks = group_ids(context)
            for key in np.unique(blocks[mask]):
                cell = mask & (blocks == key)
                axes[1].scatter(x[cell].mean(), y[cell].mean(), s=45, linewidths=1,
                                edgecolor=COLORS[sector], facecolor="none")
    keys = [("#555560", "Município"), ("#d2d6dc", "Prospecção"), ("#66539b", "Estáveis")]
    keys += [(COLORS[k], f"{SECTOR_NAMES[k]} ({number(m.sum()/100)} km²)") for k, m in fixed.items()]
    fig.legend(handles=[Patch(color=c, label=t) for c, t in keys], loc="lower center",
               ncol=3, fontsize=9, frameon=False, bbox_to_anchor=(.5, .035))
    fig.suptitle("Maputo   /   Áreas externas em revisão", weight="bold", fontsize=16)
    fig.text(.5, .018, "Grelha de 100 m  ·  EPSG:32736  ·  Símbolos ampliados para leitura  ·  Sem aprovação",
             ha="center", fontsize=9)
    fig.subplots_adjust(top=.86, bottom=.22, left=.08, right=.98, wspace=.1)
    fig.savefig(out / "expanded_review_map.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def report(out, inventory, support, limited, history, count, fixed, groups, overlap, sources, clusters):
    stable = int(history["stable"].sum())
    passed = inventory.decision == "provisional_match"
    lines = [
        "# Maputo · Avaliação das referências externas",
        "", "GEO-RDI-2027-001 · Etapa 10B · Parecer para revisão científica", "",
        "**Nenhuma referência está aprovada.** Os resultados medem a estabilidade aparente, "
        "a semelhança ambiental e a possibilidade de observação simultânea. Não se calculou SUHI.",
        "", "## Selecção espacial", "",
        f"A união da prospecção inclui {len(groups)} células de 100 m em {len(inventory)} blocos "
        f"de 1 km. A triagem óptica reteve {stable} células ({number(stable/100)} km²). "
        f"Em {int((count == len(YEARS)).sum())} células há pelo menos uma cena com temperatura e "
        "emissividade nativas em cada um dos seis anos. A presença das bandas não garante céu limpo.",
        "", "![Mapa de revisão](expanded_review_map.png)", "",
        "| Sector mais próximo | Blocos examinados | Blocos comparáveis | Área (km²) | Blocos inteiros abaixo de 30 km |",
        "|---|---:|---:|---:|---:|",
    ]
    for key, mask in fixed.items():
        which = inventory.nearest_sector == key
        near = (which & inventory.core_under_30km).sum()
        lines.append(f"| {SECTOR_NAMES[key]} | {which.sum()} | {(which & passed).sum()} "
                     f"| {number(mask.sum()/100)} | {near} |")
    lines += ["", "O limite de 30 km mede a distância à construção de referência da etapa 09. "
              "O ensaio restrito exclui todo núcleo com uma célula na faixa de 30 a 50 km.",
              "", "### Motivos de exclusão", "",
              "Um bloco pode ter mais de um motivo. Um núcleo vazio impede o teste ambiental.",
              "", "| Motivo no inventário | Blocos |", "|---|---:|"]
    reasons = inventory.loc[~passed, "reasons"].str.split("|", regex=False).explode()
    for reason, n in reasons.value_counts().items():
        lines.append(f"| `{reason}` | {n} |")
    lines += [
        "", "## Observações simultâneas", "",
        "O quadro usa DW2025_10 para continuidade com a auditoria urbana. "
        "As dez variantes permanecem disponíveis nas tabelas. As três configurações usam "
        "os mesmos núcleos rurais. O mínimo exploratório exige 100 células urbanas com três "
        "datas distintas, 50% de cobertura urbana e dois blocos rurais. Uma passagem exige "
        "5% de cobertura urbana e pelo menos 100 células e 50% da referência rural.",
        "", "| Sector | Época 2025 | QA | Datas | Células urbanas | Cobertura | Anos que cumprem o mínimo (total / restrito) |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for sector in fixed:
        for season, name in (("warm", "Jan–Mar"), ("cool", "Jun–Ago")):
            for qa in SCENARIOS:
                def subset(frame):
                    return frame[(frame.variant == "DW2025_10") & (frame.sector == sector)
                                 & (frame.season == season) & (frame.scenario == qa)]
                series = subset(support)
                row = series[series.year == 2025].iloc[0]
                cover = number(row.coverage_pct) + "%" if row.target_cells else "sem alvo"
                if not row.rural_cells:
                    continue
                lines.append(f"| {SECTOR_NAMES[sector]} | {name} | {qa} | {row.paired_dates} | "
                             f"{row.supported_cells}/{row.target_cells} | {cover} | "
                             f"{series.reporting_gate.sum()}/6 · {subset(limited).reporting_gate.sum()}/6 |")
    lines += [
        "", "O quadro apresenta apenas sectores com referência provisória. "
        "Nos CSV, zero datas com área rural nula significa ausência de referência comparável. "
        "O cenário principal usa 3 K e 1 km. A e B usam 5 K com 1 e 0,5 km, respectivamente.",
    ]
    lines += ["", "## Dependência espacial · Junho–Agosto de 2025", "",
              "Agrupam-se quadrículas de 1 km contíguas por lado ou vértice. O teste retira "
              "cada agrupamento por inteiro, recalcula a admissão rural no cenário principal "
              "e mantém o alvo urbano DW2025_10. As datas medem simultaneidade ao nível "
              "da passagem, antes do mínimo por célula urbana.", "",
              "| Sector | Blocos contíguos | Células | Contribuição nas passagens admitidas | Datas sem o grupo |",
              "|---|---|---:|---:|---:|"]
    if not clusters.empty:
        for (sector, ids), part in clusters.groupby(["sector", "block_ids"]):
            share = part.loc[part.paired_full, "share_pct"]
            interval = f"{number(share.min())}–{number(share.max())}%" if len(share) else "sem pares"
            dates = part.loc[part.paired_without_cluster, "date"].nunique()
            lines.append(f"| {SECTOR_NAMES[sector]} | {ids.replace('|', ', ')} | "
                         f"{part.cluster_cells.iloc[0]} | {interval} | {dates} |")
    lines += ["", "[Detalhe por passagem](cluster_support_2025.csv)", ""]
    for key, mask in fixed.items():
        enough = inventory[(inventory.nearest_sector == key)
                           & ~inventory.reasons.str.contains("small_fixed_core")]
        if not mask.any() and len(enough):
            reasons = enough.reasons.str.split("|", regex=False).explode().value_counts()
            lines.append(f"**{SECTOR_NAMES[key]}** — Dos {len(enough)} blocos com área suficiente, "
                         f"{reasons.iloc[0]} falharam o critério `{reasons.index[0]}`. "
                         "Manter o sector sem referência externa nesta configuração.")
            lines.append("")
        if not mask.any():
            continue
        n = int(limited[limited.sector == key].rural_cells.iloc[0])
        series = support[(support.sector == key) & (support.scenario == "PRIMARY")]
        cool = series[series.season == "cool"]
        pilot = cool[cool.year == 2025]
        years = cool[(cool.variant == "DW2025_10") & cool.reporting_gate].year
        lines.append(f"**{SECTOR_NAMES[key]}** — Na época fresca, o alvo DW2025_10 cumpriu "
                     f"o mínimo nos seguintes anos experimentais {', '.join(map(str, years)) or 'nenhum'}. "
                     f"Em 2025, {pilot.reporting_gate.sum()} dos {len(pilot)} alvos cumpriram o mínimo, "
                     f"com cobertura de {number(pilot.coverage_pct.min())}% a "
                     f"{number(pilot.coverage_pct.max())}%.")
        if n < 100:
            lines += ["", f"Sem os núcleos que atingem a faixa de 30–50 km restam {n} células. "
                      "Mesmo em céu totalmente limpo, o mínimo de 100 seria inatingível. "
                      "O resultado depende, portanto, da inclusão de áreas distantes. "
                      "Recomenda-se inspeccionar esses núcleos e avaliar a sua exposição costeira "
                      "antes de considerar um piloto limitado à época fresca."]
        lines.append("")
    lines += [
        "", "## Controlo independente da grelha", "",
        f"Em {overlap.comparisons.min()} centros comuns às etapas 06 e 10B, a nova extracção "
        f"registou {overlap.differences.sum()} divergências em {overlap.comparisons.sum()} "
        "comparações de variáveis e níveis QA. Esta verificação detecta diferenças de "
        "extracção e alinhamento, sem substituir observações de campo.",
        "", f"O catálogo Dynamic World devolveu {len(sources['dw_2015']['2015'])} cenas para "
        "Junho–Agosto de 2015 nesta área. Períodos sem dados não contam como evidência "
        "de estabilidade. A verificação Landsat começa em 2015.",
        "", f"{int((~history['cover']).sum())} células da prospecção falharam a verificação "
        "da classe no centro ou da água histórica. Foram excluídas antes da comparação ambiental.",
        "", f"Em {int(history['invalid_composite'].sum())} células, uma composição óptica com "
        "contagem suficiente apresentou um índice não finito ou fora de [−1, 1]. "
        "Essas células foram excluídas por precaução, sem truncar nem substituir os índices.",
        "", "[Auditoria entre grelhas](cross_grid_audit.csv)", "",
        "## Decisão e limitações", "",
        "Manter o cenário principal e rever as máscaras externas sobre imagens independentes. "
        "Verificar a influência da distância, do uso agrícola e da exposição costeira antes de "
        "decidir. Os cenários A e B apenas medem sensibilidade. Uma maior cobertura, isoladamente, "
        "não justifica alterar o protocolo.", "",
        "A prospecção já depende da disponibilidade térmica de Junho–Agosto de 2025. "
        "Esse período não constitui validação independente. Os seis anos usam a geometria "
        "urbana fixa de 2025 e avaliam suporte retrospectivo. A estabilidade óptica sazonal "
        "pode omitir mudanças breves ou pequenas. Os perfis ambientais são os das áreas "
        "vegetadas de cada sector e as distâncias usam cartografia generalizada. "
        "Os blocos próximos podem ter dependência espacial. O teste de cobertura não mede "
        "a incerteza da diferença térmica.", "",
        "[Inventário](expanded_block_review.csv) · [Suporte](expanded_paired_support.csv) · "
        "[Restrição espacial](paired_support_under_30km.csv) · [Sensibilidade histórica](native_year_sensitivity.csv) · "
        "[Geometrias](expanded_review.geojson) · [Manifesto](expanded_validation_manifest.json)",
    ]
    (out / "relatorio_referencias_externas.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
