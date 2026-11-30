#!/usr/bin/env python3
import argparse
import csv
import html
import json
from collections import Counter
from pathlib import Path

import plotly.graph_objects as go

PLOT_CONFIG = {"displaylogo": False, "responsive": True}


def as_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def as_float(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def load_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_config(path):
    with open(path) as handle:
        return json.load(handle)


def escape(value):
    return html.escape(str(value))


def table_html(columns, rows, table_id):
    parts = [f'<table id="{escape(table_id)}" class="data-table">', "<thead><tr>"]
    for label, _ in columns:
        parts.append(f"<th>{escape(label)}</th>")
    parts.append("</tr></thead><tbody>")
    for row in rows:
        parts.append("<tr>")
        for _, key in columns:
            parts.append(f"<td>{escape(row.get(key, 'NA'))}</td>")
        parts.append("</tr>")
    parts.append("</tbody></table>")
    return "".join(parts)


def reference_rank(row):
    return as_int(row.get("hierarchical_rank"), 10 ** 9)


def composite_rank(row):
    return as_int(row.get("composite_rank"), 10 ** 9)


def rank_figure(top_refs):
    displayed = list(reversed(top_refs))
    labels = [
        f"#{row.get('hierarchical_rank', 'NA')} {row.get('ref_id', 'NA')}"
        for row in displayed
    ]
    scores = [as_float(row.get("composite_score")) for row in displayed]
    customdata = [
        [
            row.get("organism_name", "NA"),
            as_int(row.get("mapped_query_bp")),
            as_int(row.get("mapped_contigs")),
            as_float(row.get("identity")),
            as_int(row.get("composite_rank"))
        ]
        for row in displayed
    ]
    figure = go.Figure(go.Bar(
        x=scores,
        y=labels,
        orientation="h",
        marker=dict(color=scores, colorscale="Viridis", cmin=0, cmax=max(scores or [1])),
        customdata=customdata,
        hovertemplate=(
            "%{customdata[0]}<br>"
            "mapped bp: %{customdata[1]:,}<br>"
            "contigs: %{customdata[2]}<br>"
            "identity: %{customdata[3]:.3f}<br>"
            "composite rank: %{customdata[4]}<br>"
            "score: %{x:.4f}<extra></extra>"
        )
    ))
    figure.update_layout(
        title="Top references by hierarchical rank",
        xaxis_title="weighted composite score",
        yaxis_title="",
        height=max(420, len(displayed) * 24),
        margin=dict(l=180, r=30, t=60, b=50),
        template="plotly_white"
    )
    return figure


def breadth_identity_figure(reference_rows):
    plotted = [
        row for row in reference_rows
        if row.get("status") == "ok" and as_int(row.get("mapped_query_bp")) > 0
    ]
    figure = go.Figure(go.Scatter(
        x=[as_int(row.get("mapped_query_bp")) for row in plotted],
        y=[as_float(row.get("identity")) for row in plotted],
        mode="markers",
        marker=dict(
            size=[max(6, min(30, as_int(row.get("mapped_contigs")) / 3)) for row in plotted],
            color=[as_float(row.get("composite_score")) for row in plotted],
            colorscale="Viridis",
            cmin=0,
            cmax=1,
            line=dict(width=0.5, color="gray"),
            showscale=True,
            colorbar=dict(title="score")
        ),
        text=[row.get("organism_name", "NA") for row in plotted],
        customdata=[
            [row.get("ref_id", "NA"), as_int(row.get("mapped_contigs"))]
            for row in plotted
        ],
        hovertemplate=(
            "%{text}<br>"
            "%{customdata[0]}<br>"
            "mapped bp: %{x:,}<br>"
            "identity: %{y:.3f}<br>"
            "contigs: %{customdata[1]}<extra></extra>"
        )
    ))
    figure.update_layout(
        title="Mapped breadth vs identity",
        xaxis_title="mapped query bp (log scale)",
        yaxis_title="identity",
        xaxis_type="log",
        height=520,
        margin=dict(l=70, r=40, t=60, b=60),
        template="plotly_white"
    )
    return figure


def component_figure(top_refs, weights):
    displayed = list(reversed(top_refs))
    components = [
        ("mapped bp", "query_cov", "mapped_query_fraction", 1),
        ("identity", "identity", "identity", 1),
        ("mapped contigs", "contig", "mapped_contig_fraction", 1),
        ("collinearity", "order", "order_concordant_fraction", 1),
        ("ref breadth", "breadth", "ref_breadth", 1),
        ("secondary penalty", "secondary", "secondary_hit_rate", -1)
    ]
    figure = go.Figure()
    labels = [row.get("ref_id", "NA") for row in displayed]
    for name, weight_key, metric_key, sign in components:
        values = [
            sign * as_float(row.get(metric_key)) * as_float(weights.get(weight_key))
            for row in displayed
        ]
        figure.add_trace(go.Bar(
            name=name,
            y=labels,
            x=values,
            orientation="h",
            hovertemplate=f"{name}: %{{x:.4f}}<extra></extra>"
        ))
    figure.update_layout(
        title="Weighted score components (top references)",
        xaxis_title="score contribution",
        yaxis_title="",
        barmode="relative",
        height=max(420, len(displayed) * 24),
        margin=dict(l=180, r=30, t=60, b=140),
        template="plotly_white",
        legend=dict(orientation="h", yanchor="top", y=-0.20, xanchor="center", x=0.5)
    )
    return figure


def best_ref_figure(contig_rows):
    counter = Counter(
        row.get("best_ref_id", "NA")
        for row in contig_rows
        if row.get("status") == "mapped" and row.get("best_ref_id", "NA") != "NA"
    )
    top = counter.most_common(20)
    displayed = list(reversed(top))
    figure = go.Figure(go.Bar(
        x=[count for _, count in displayed],
        y=[ref_id for ref_id, _ in displayed],
        orientation="h",
        marker_color="steelblue",
        hovertemplate="%{y}<br>best-hit contigs: %{x}<extra></extra>"
    ))
    figure.update_layout(
        title="Per-contig best hits by reference",
        xaxis_title="contigs",
        yaxis_title="",
        height=max(360, len(displayed) * 24),
        margin=dict(l=180, r=30, t=60, b=50),
        template="plotly_white"
    )
    return figure


def summary_cards(reference_rows, contig_rows):
    valid_refs = [row for row in reference_rows if row.get("status") == "ok"]
    top = sorted(valid_refs, key=reference_rank)[0] if valid_refs else {}
    mapped = sum(1 for row in contig_rows if row.get("status") == "mapped")
    ambiguous = sum(1 for row in contig_rows if as_int(row.get("ambiguous")) == 1)
    cards = [
        ("References", len(valid_refs)),
        ("Mapped contigs", f"{mapped}/{len(contig_rows)}"),
        ("Ambiguous contigs", ambiguous),
        ("Top reference", top.get("organism_name", "NA")),
        ("Top score", top.get("composite_score", "NA"))
    ]
    parts = ['<div class="cards">']
    for label, value in cards:
        parts.append(
            f'<div class="card"><div class="card-label">{escape(label)}</div>'
            f'<div class="card-value">{escape(value)}</div></div>'
        )
    parts.append("</div>")
    return "".join(parts)


def write_comparison_html(comparison_dir, output_path=None):
    comparison_dir = Path(comparison_dir)
    reference_rows = load_tsv(comparison_dir / "reference_metrics.tsv")
    ranked_rows = load_tsv(comparison_dir / "closest_references.tsv")
    contig_rows = load_tsv(comparison_dir / "contig_best_hits.tsv")
    config = load_config(comparison_dir / "run_config.json")

    ranked_rows = sorted(ranked_rows, key=reference_rank)
    top_refs = ranked_rows[:25]
    weights = config.get("weights", {})

    reference_columns = [
        ("Rank", "hierarchical_rank"),
        ("Comp", "composite_rank"),
        ("Reference", "ref_id"),
        ("Organism", "organism_name"),
        ("Mapped bp", "mapped_query_bp"),
        ("Contigs", "mapped_contigs"),
        ("Identity", "identity"),
        ("Order", "order_concordant_fraction"),
        ("Secondary", "secondary_hit_count"),
        ("Score", "composite_score")
    ]
    contig_columns = [
        ("Contig", "contig"),
        ("Length", "contig_length"),
        ("Status", "status"),
        ("Best ref", "best_ref_id"),
        ("Organism", "best_organism_name"),
        ("Mapped bp", "best_mapped_query_bp"),
        ("Query cov", "best_query_coverage"),
        ("Identity", "best_identity"),
        ("Span", "best_q_span_fraction"),
        ("Order", "best_order_concordant_fraction"),
        ("Regions", "best_region_count"),
        ("Score", "best_composite_score"),
        ("Runner-up", "runner_up_ref_id"),
        ("Margin", "score_margin"),
        ("Ambiguous", "ambiguous")
    ]

    figures = [
        ("rank_plot", rank_figure(top_refs)),
        ("breadth_plot", breadth_identity_figure(reference_rows)),
        ("components_plot", component_figure(top_refs, weights)),
        ("best_ref_plot", best_ref_figure(contig_rows))
    ]

    if output_path is None:
        output_path = comparison_dir / "comparison_dashboard.html"
    output_path = Path(output_path)

    parts = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Reference comparison dashboard</title>",
        '<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>',
        "<style>",
        "body{font-family:Arial,Helvetica,sans-serif;margin:0;background:#f5f7fa;color:#1f2933}",
        "header{background:#102a43;color:#fff;padding:24px 32px}",
        "header h1{margin:0 0 6px;font-size:26px}",
        "header p{margin:0;color:#cbd5e1}",
        "main{padding:24px 32px;max-width:1600px;margin:0 auto}",
        ".cards{display:flex;flex-wrap:wrap;gap:12px;margin-bottom:20px}",
        ".card{background:#fff;border:1px solid #d9e2ec;border-radius:8px;padding:14px 18px;min-width:170px;box-shadow:0 1px 2px rgba(0,0,0,.05)}",
        ".card-label{font-size:12px;text-transform:uppercase;color:#627d98;letter-spacing:.04em}",
        ".card-value{font-size:20px;font-weight:600;margin-top:4px;word-break:break-word}",
        ".panel{background:#fff;border:1px solid #d9e2ec;border-radius:8px;padding:18px;margin-bottom:22px;box-shadow:0 1px 2px rgba(0,0,0,.05)}",
        ".grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(520px,1fr));gap:20px}",
        ".data-table{border-collapse:collapse;width:100%;font-size:12px}",
        ".table-wrap{max-height:520px;overflow:auto;border:1px solid #d9e2ec;border-radius:6px}",
        ".data-table th,.data-table td{padding:6px 8px;border-bottom:1px solid #e4e7eb;text-align:left;white-space:nowrap}",
        ".data-table th{position:sticky;top:0;background:#eef2f6;z-index:1}",
        ".data-table tbody tr:nth-child(even){background:#f8fafc}",
        ".filter{width:320px;max-width:100%;padding:8px 10px;margin-bottom:12px;border:1px solid #bcccdc;border-radius:6px}",
        ".meta{font-size:12px;color:#627d98;margin-top:8px}",
        "</style></head><body>",
        "<header><h1>Reference comparison dashboard</h1>",
        f'<p>{escape(config.get("contigs", "NA"))} | preset {escape(config.get("preset", "NA"))} | '
        f'{escape(config.get("total_references", "NA"))} references</p></header>',
        "<main>",
        summary_cards(ranked_rows, contig_rows),
        '<div class="grid">'
    ]
    for div_id, figure in figures:
        parts.append(f'<div class="panel"><div id="{div_id}"></div></div>')
    parts.append("</div>")

    parts.append('<div class="panel"><h2>Top references</h2><div class="table-wrap">')
    parts.append(table_html(reference_columns, top_refs, "referenceTable"))
    parts.append("</div></div>")

    parts.append('<div class="panel"><h2>Per-contig best hits</h2>')
    parts.append('<input id="contigFilter" class="filter" placeholder="Filter by contig, reference, or status">')
    parts.append('<div class="table-wrap">')
    parts.append(table_html(contig_columns, contig_rows, "contigTable"))
    parts.append("</div>")
    parts.append(
        f'<div class="meta">Weights: {escape(json.dumps(weights))} | '
        f'{escape(config.get("score_formula", "NA"))}</div>'
    )
    parts.append("</div>")

    parts.append("<script>")
    parts.append(
        "function applyFilter(inputId, tableId){"
        "var value=document.getElementById(inputId).value.toLowerCase();"
        "var rows=document.querySelectorAll('#'+tableId+' tbody tr');"
        "rows.forEach(function(row){row.style.display=row.textContent.toLowerCase().indexOf(value)>-1?'':'none';});"
        "}"
        "document.getElementById('contigFilter').addEventListener('input',function(){"
        "applyFilter('contigFilter','contigTable');"
        "});"
    )
    parts.append("</script>")
    for div_id, figure in figures:
        parts.append(figure.to_html(
            full_html=False,
            include_plotlyjs=False,
            div_id=div_id,
            config=PLOT_CONFIG
        ))
    parts.append("</main></body></html>")

    output_path.write_text("".join(parts))
    return output_path


def main():
    parser = argparse.ArgumentParser(description="Visualize multi-reference comparison outputs")
    parser.add_argument("comparison_dir", help="Directory containing comparison TSVs and run_config.json")
    parser.add_argument("--out", default=None, help="Output HTML path")
    args = parser.parse_args()

    output_path = write_comparison_html(args.comparison_dir, args.out)
    print(output_path)


if __name__ == "__main__":
    main()
