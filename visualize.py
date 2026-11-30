#!/usr/bin/env python3
import csv
import os
from bisect import bisect_left
from collections import Counter
from html import escape as html_escape

import plotly.graph_objects as go
from plotly.subplots import make_subplots

PLOT_CONFIG = {"displaylogo": False, "responsive": True}


def escape(value):
    return html_escape(str(value))


def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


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


def ratio(numerator, denominator, default=0.0):
    if not denominator:
        return default
    return numerator / denominator


def filter_primary_alignments(alignments):
    seen = set()
    primary = []
    for alignment in alignments:
        key = (alignment["query"], alignment["ref"], alignment["start"])
        if key not in seen:
            seen.add(key)
            primary.append(alignment)
    return primary


def region_panel_data(region_rows, summary_rows):
    contigs = {}
    for row in region_rows:
        contig = row["contig"]
        entry = contigs.setdefault(contig, {"length": 0, "regions": []})
        entry["length"] = max(entry["length"], as_int(row.get("q_length")))
        entry["regions"].append(row)
    summaries = {row["contig"]: row for row in summary_rows}
    return contigs, summaries


def contig_color(index):
    return f"hsl({(index * 137) % 360}, 70%, 50%)"


def downsample_coverage(values, max_points=1000):
    length = len(values)
    if length <= max_points:
        return list(range(1, length + 1)), values
    bin_size = (length + max_points - 1) // max_points
    positions = []
    depths = []
    for start in range(0, length, bin_size):
        chunk = values[start:start + bin_size]
        positions.append(start + (len(chunk) + 1) / 2)
        depths.append(sum(chunk) / len(chunk))
    return positions, depths


def median_from_counter(counter):
    total = sum(counter.values())
    if not total:
        return 0.0
    if total % 2:
        targets = [total // 2 + 1]
    else:
        targets = [total // 2, total // 2 + 1]
    values = []
    target_index = 0
    running = 0
    for depth in sorted(counter):
        running += counter[depth]
        while target_index < len(targets) and running >= targets[target_index]:
            values.append(depth)
            target_index += 1
        if target_index == len(targets):
            break
    return sum(values) / len(values)


def bin_depths(counter, max_bins=60):
    if not counter:
        return [], []
    max_depth = max(counter)
    if max_depth <= max_bins:
        labels = list(range(1, max_depth + 1))
        return labels, [counter.get(depth, 0) for depth in labels]
    edges = [1]
    value = 1
    while value < max_depth:
        next_value = min(max_depth, int(value * 1.6) + 1)
        edges.append(next_value)
        value = next_value
    edges.append(max_depth + 1)
    labels = [f"{edges[index]}-{edges[index + 1] - 1}" for index in range(len(edges) - 1)]
    counts = [
        sum(counter.get(depth, 0) for depth in range(edges[index], edges[index + 1]))
        for index in range(len(edges) - 1)
    ]
    return labels, counts


def covered_fraction_by_depth(counter, ref_bp):
    if not counter or not ref_bp:
        return [], []
    max_depth = max(counter)
    thresholds = [1, 2, 5, 10, 20, 50, 100]
    while thresholds[-1] < max_depth and len(thresholds) < 20:
        thresholds.append(thresholds[-1] * 2)
    thresholds = [threshold for threshold in thresholds if threshold <= max_depth]
    depths = sorted(counter)
    suffix = [0] * (len(depths) + 1)
    for index in range(len(depths) - 1, -1, -1):
        suffix[index] = suffix[index + 1] + counter[depths[index]]
    fractions = [
        ratio(suffix[bisect_left(depths, threshold)], ref_bp)
        for threshold in thresholds
    ]
    return thresholds, fractions


def empty_figure(title, message):
    figure = go.Figure()
    figure.add_annotation(
        text=message,
        xref="paper",
        yref="paper",
        x=0.5,
        y=0.5,
        showarrow=False,
        font=dict(size=14, color="gray")
    )
    figure.update_layout(
        title=title,
        height=320,
        template="plotly_white",
        xaxis=dict(visible=False),
        yaxis=dict(visible=False)
    )
    return figure


def overview_figure(coverage, alignments, ref_lengths, region_rows, summary_rows):
    refs = list(ref_lengths.keys())
    alignments = filter_primary_alignments(alignments)
    region_contigs, contig_summaries = region_panel_data(region_rows, summary_rows)

    ref_count = len(refs)
    coverage_start = 1
    alignment_start = ref_count + 1
    region_row = ref_count * 2 + 1
    subplot_titles = (
        [f"{ref} coverage (reads vs position)" for ref in refs]
        + [f"{ref} aligned contigs" for ref in refs]
        + ["Mapped regions across contigs (query coordinates)"]
    )
    vertical_spacing = min(0.02, 0.5 / max(1, region_row - 1))
    figure = make_subplots(
        rows=region_row,
        cols=1,
        shared_xaxes=False,
        vertical_spacing=vertical_spacing,
        subplot_titles=subplot_titles
    )

    contig_colors = {}
    color_index = 0

    for offset, ref in enumerate(refs):
        cov = coverage.get(ref, [])
        if not cov:
            continue
        x_positions, y_depths = downsample_coverage(cov)
        figure.add_trace(
            go.Scatter(
                x=x_positions,
                y=y_depths,
                mode="lines",
                fill="tozeroy",
                name=f"{ref} coverage",
                line=dict(color="steelblue", width=1),
                fillcolor="rgba(70, 130, 180, 0.3)",
                showlegend=False,
                hovertemplate="%{x:,.0f} bp<br>mean depth: %{y:.1f}<extra></extra>"
            ),
            row=coverage_start + offset,
            col=1
        )

    for offset, ref in enumerate(refs):
        ref_alignments = [alignment for alignment in alignments if alignment["ref"] == ref]
        for alignment in ref_alignments:
            query = alignment["query"]
            if query not in contig_colors:
                contig_colors[query] = contig_color(color_index)
                color_index += 1
            figure.add_trace(
                go.Scatter(
                    x=[alignment["start"] + 1, alignment["end"]],
                    y=[0.3, 0.3],
                    mode="lines",
                    line=dict(color=contig_colors[query], width=15),
                    name=query[:30],
                    legendgroup=query,
                    showlegend=True,
                    hovertext=(
                        f"{query}<br>"
                        f"{alignment['start'] + 1}-{alignment['end']}<br>"
                        f"len: {alignment['length']}"
                    ),
                    hoverinfo="text"
                ),
                row=alignment_start + offset,
                col=1
            )

    region_order = sorted(region_contigs)
    for contig in region_order:
        info = region_contigs[contig]
        contig_length = info["length"]
        regions = sorted(info["regions"], key=lambda row: as_int(row.get("q_start")))
        if contig_length <= 0:
            contig_length = max([as_int(row.get("q_end")) for row in regions] or [0])
        if contig not in contig_colors:
            contig_colors[contig] = contig_color(color_index)
            color_index += 1

        figure.add_trace(
            go.Scatter(
                x=[1, contig_length],
                y=[contig, contig],
                mode="lines",
                line=dict(color="rgba(150, 150, 150, 0.45)", width=4),
                hoverinfo="skip",
                showlegend=False
            ),
            row=region_row,
            col=1
        )

        summary = contig_summaries.get(contig, {})
        for region in regions:
            q_start = as_int(region.get("q_start"))
            q_end = as_int(region.get("q_end"))
            if q_end < q_start:
                continue
            hovertext = (
                f"{contig}<br>"
                f"region {region.get('region_index', 'NA')} "
                f"({region.get('alignment_type', 'NA')}, {region.get('strand', 'NA')})<br>"
                f"query {q_start:,}-{q_end:,} of {contig_length:,}<br>"
                f"ref {region.get('ref', 'NA')}:{region.get('r_start', 'NA')}-{region.get('r_end', 'NA')}<br>"
                f"gaps: query {region.get('gap_q_to_prev', 'NA')} bp / "
                f"ref {region.get('gap_r_to_prev', 'NA')} bp<br>"
                f"ordered: {region.get('ordered_vs_prev', 'NA')}<br>"
                f"regions: {summary.get('region_count', 'NA')} | "
                f"ref segments: {summary.get('ref_ids', 'NA')}"
            )
            figure.add_trace(
                go.Scatter(
                    x=[q_start, q_end],
                    y=[contig, contig],
                    mode="lines",
                    line=dict(color=contig_colors[contig], width=10),
                    name=contig,
                    legendgroup=contig,
                    showlegend=False,
                    hovertext=hovertext,
                    hoverinfo="text"
                ),
                row=region_row,
                col=1
            )

    for offset, ref in enumerate(refs):
        figure.update_xaxes(
            title_text=f"position on {ref} (bp)",
            row=coverage_start + offset,
            col=1
        )
        figure.update_yaxes(
            title_text="depth",
            row=coverage_start + offset,
            col=1
        )

    for offset, ref in enumerate(refs):
        row = alignment_start + offset
        figure.update_xaxes(title_text=f"position on {ref} (bp)", row=row, col=1)
        figure.update_yaxes(range=[0, 1], showticklabels=False, title_text="", row=row, col=1)

    figure.update_xaxes(title_text="position on contig (bp)", row=region_row, col=1)
    figure.update_yaxes(
        title_text="contig",
        categoryorder="array",
        categoryarray=list(reversed(region_order)),
        row=region_row,
        col=1
    )

    if not region_order:
        figure.add_annotation(
            text="No mapped regions found",
            xref="paper",
            yref="paper",
            x=0.5,
            y=0.02,
            showarrow=False,
            font=dict(size=14, color="gray")
        )

    figure.update_layout(
        title_text="Coverage, aligned contigs, and mapped regions",
        height=max(700, ref_count * 350 + len(region_order) * 35),
        showlegend=True,
        legend=dict(
            title="Contigs",
            yanchor="top",
            y=0.99,
            xanchor="left",
            x=1.02,
            bgcolor="rgba(255, 255, 255, 0.85)"
        ),
        template="plotly_white",
        margin=dict(t=90, r=230, b=90, l=90),
        hovermode="closest",
        font=dict(size=11)
    )
    return figure


def depth_histogram_figure(depth_counter):
    labels, counts = bin_depths(depth_counter)
    if not labels:
        return empty_figure("Coverage depth distribution", "No covered reference bases")
    figure = go.Figure(go.Bar(
        x=labels,
        y=counts,
        marker_color="steelblue",
        hovertemplate="depth: %{x}<br>bases: %{y:,}<extra></extra>"
    ))
    figure.update_layout(
        title="Coverage depth distribution",
        xaxis_title="depth per reference base",
        yaxis_title="reference bases",
        height=360,
        margin=dict(l=70, r=30, t=60, b=60),
        template="plotly_white"
    )
    return figure


def covered_fraction_figure(depth_counter, ref_bp):
    thresholds, fractions = covered_fraction_by_depth(depth_counter, ref_bp)
    if not thresholds:
        return empty_figure("Reference covered by minimum depth", "No covered reference bases")
    figure = go.Figure(go.Scatter(
        x=thresholds,
        y=[fraction * 100 for fraction in fractions],
        mode="lines+markers",
        line=dict(color="darkslateblue", width=2),
        hovertemplate="minimum depth: %{x}<br>covered: %{y:.2f}%<extra></extra>"
    ))
    figure.update_layout(
        title="Reference covered by minimum depth",
        xaxis_title="minimum depth",
        yaxis_title="reference bases covered (%)",
        height=360,
        margin=dict(l=70, r=30, t=60, b=60),
        template="plotly_white"
    )
    return figure


def histogram_figure(values, title, xaxis_title, bins=None):
    if not values:
        return empty_figure(title, "No values available")
    options = dict(x=values, marker_color="steelblue")
    if bins is None:
        options["nbinsx"] = 30
    else:
        options["xbins"] = bins
    figure = go.Figure(go.Histogram(**options))
    figure.update_layout(
        title=title,
        xaxis_title=xaxis_title,
        yaxis_title="contigs",
        height=360,
        margin=dict(l=70, r=30, t=60, b=60),
        template="plotly_white"
    )
    return figure


def top_contigs_figure(region_summary_rows):
    rows = sorted(region_summary_rows, key=lambda row: as_int(row.get("q_covered_bp")), reverse=True)[:20]
    if not rows:
        return empty_figure("Top mapped contigs", "No mapped contigs")
    displayed = list(reversed(rows))
    figure = go.Figure(go.Bar(
        x=[as_int(row.get("q_covered_bp")) for row in displayed],
        y=[row.get("contig", "NA") for row in displayed],
        orientation="h",
        marker_color="seagreen",
        customdata=[
            [
                as_float(row.get("q_span_fraction")),
                as_int(row.get("region_count")),
                as_int(row.get("secondary_hit_count"))
            ]
            for row in displayed
        ],
        hovertemplate=(
            "%{y}<br>"
            "mapped bp: %{x:,}<br>"
            "span fraction: %{customdata[0]:.3f}<br>"
            "regions: %{customdata[1]}<br>"
            "secondary hits: %{customdata[2]}<extra></extra>"
        )
    ))
    figure.update_layout(
        title="Top mapped contigs",
        xaxis_title="mapped query bp",
        yaxis_title="",
        height=max(360, len(displayed) * 22),
        margin=dict(l=180, r=30, t=60, b=60),
        template="plotly_white"
    )
    return figure


def bar_counts_figure(counter, title, xaxis_title):
    if not counter:
        return empty_figure(title, "No values available")
    items = sorted(counter.items(), key=lambda item: (-item[1], item[0]))
    figure = go.Figure(go.Bar(
        x=[label for label, _ in items],
        y=[count for _, count in items],
        marker_color="slateblue",
        hovertemplate="%{x}<br>contigs: %{y:,}<extra></extra>"
    ))
    figure.update_layout(
        title=title,
        xaxis_title=xaxis_title,
        yaxis_title="contigs",
        height=360,
        margin=dict(l=70, r=30, t=60, b=60),
        template="plotly_white"
    )
    return figure


def summary_cards_html(cards):
    parts = ['<div class="cards">']
    for label, value in cards:
        parts.append(
            f'<div class="card"><div class="card-label">{escape(label)}</div>'
            f'<div class="card-value">{escape(value)}</div></div>'
        )
    parts.append("</div>")
    return "".join(parts)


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


def contig_table_rows(summary_rows, region_summaries, q_lengths):
    rows = []
    for base in summary_rows:
        contig = base.get("contig", "NA")
        region = region_summaries.get(contig, {})
        length = as_int(base.get("length")) or q_lengths.get(contig, 0)
        mapped_bp = as_int(region.get("q_covered_bp"))
        ordered_pairs = as_int(region.get("order_total_pairs"))
        rows.append({
            "contig": contig,
            "status": base.get("status", "NA"),
            "length": f"{length:,}" if length else "NA",
            "mapped_bp": f"{mapped_bp:,}",
            "mapped_fraction": f"{ratio(mapped_bp, length):.3f}" if length else "NA",
            "q_span_fraction": f"{as_float(region.get('q_span_fraction'), default=float('nan')):.3f}"
            if region.get("q_span_fraction", "NA") != "NA" else "NA",
            "q_gap_bp": f"{as_int(region.get('q_gap_bp')):,}",
            "q_gap_max": f"{as_int(region.get('q_gap_max')):,}",
            "region_count": as_int(region.get("region_count")),
            "secondary_hits": as_int(region.get("secondary_hit_count")),
            "ref_segments": as_int(region.get("ref_segment_count")),
            "multi_segment": as_int(region.get("multi_segment")),
            "strands": region.get("strands", "NA"),
            "strand_changes": as_int(region.get("strand_changes")),
            "order_fraction": f"{as_float(region.get('order_concordant_fraction')):.3f}"
            if region.get("order_concordant_fraction", "NA") != "NA" else "NA",
            "mapq": base.get("mapq", "NA")
        })
    return rows


def generate_html(coverage, alignments, ref_lengths, output_path, regions_tsv=None, region_summary_tsv=None, summary_tsv=None):
    refs = list(ref_lengths.keys())
    region_rows = read_tsv(regions_tsv)
    region_summary_rows = read_tsv(region_summary_tsv)
    summary_rows = read_tsv(summary_tsv)

    q_lengths = {}
    for row in region_rows:
        contig = row["contig"]
        q_lengths[contig] = max(q_lengths.get(contig, 0), as_int(row.get("q_length")))
    for alignment in alignments:
        query = alignment["query"]
        q_lengths[query] = max(q_lengths.get(query, 0), as_int(alignment.get("length")))

    if not summary_rows:
        summary_rows = [
            {
                "contig": contig,
                "status": "mapped",
                "length": str(q_lengths.get(contig, "NA")),
                "mapq": "NA"
            }
            for contig in sorted(q_lengths)
        ]

    region_summaries = {row["contig"]: row for row in region_summary_rows}
    summary_by_contig = {row["contig"]: row for row in summary_rows}

    depth_counter = Counter()
    for values in coverage.values():
        depth_counter.update(depth for depth in values if depth > 0)

    ref_bp = sum(ref_lengths.values())
    covered_ref_bp = sum(depth_counter.values())
    total_depth = sum(depth * count for depth, count in depth_counter.items())
    mean_depth = ratio(total_depth, ref_bp)
    median_depth = median_from_counter(depth_counter)

    total_query_bp = 0
    for row in summary_rows:
        length = as_int(row.get("length")) or q_lengths.get(row.get("contig"), 0)
        total_query_bp += length
    mapped_bp = sum(as_int(row.get("q_covered_bp")) for row in region_summary_rows)
    mapped_contigs = sum(1 for row in summary_rows if row.get("status") == "mapped")
    secondary_hits = sum(as_int(row.get("secondary_hit_count")) for row in region_summary_rows)
    multi_segment = sum(as_int(row.get("multi_segment")) for row in region_summary_rows)
    strand_changes = sum(as_int(row.get("strand_changes")) for row in region_summary_rows)
    ordered_pairs = sum(as_int(row.get("order_concordant_pairs")) for row in region_summary_rows)
    total_order_pairs = sum(as_int(row.get("order_total_pairs")) for row in region_summary_rows)
    order_fraction = ratio(ordered_pairs, total_order_pairs)

    cards = [
        ("Input contigs", f"{len(summary_rows):,}"),
        ("Mapped contigs", f"{mapped_contigs:,} / {len(summary_rows):,}"),
        ("Mapped query", f"{mapped_bp:,} bp ({ratio(mapped_bp, total_query_bp):.1%})"),
        ("Reference covered", f"{covered_ref_bp:,} bp ({ratio(covered_ref_bp, ref_bp):.1%})"),
        ("Mean depth", f"{mean_depth:.2f}x"),
        ("Median covered depth", f"{median_depth:.0f}x"),
        ("Mapped regions", f"{len(region_rows):,}"),
        ("Secondary hits", f"{secondary_hits:,}"),
        ("Multi-segment contigs", f"{multi_segment:,}"),
        ("Order concordance", f"{order_fraction:.1%}" if total_order_pairs else "NA")
    ]

    covered_bp_values = [as_int(row.get("q_covered_bp")) for row in region_summary_rows]
    coverage_fraction_values = []
    for row in region_summary_rows:
        contig = row.get("contig")
        length = as_int(summary_by_contig.get(contig, {}).get("length")) or q_lengths.get(contig, 0)
        if length:
            coverage_fraction_values.append(ratio(as_int(row.get("q_covered_bp")), length))
    region_count_values = [as_int(row.get("region_count")) for row in region_summary_rows]
    gap_values = [as_int(row.get("q_gap_bp")) for row in region_summary_rows if as_int(row.get("q_gap_bp")) > 0]
    order_values = [
        as_float(row.get("order_concordant_fraction"))
        for row in region_summary_rows
        if row.get("order_concordant_fraction", "NA") != "NA"
    ]
    strand_counter = Counter(row.get("strands", "NA") for row in region_summary_rows)

    figures = [
        ("overview_plot", overview_figure(coverage, alignments, ref_lengths, region_rows, region_summary_rows)),
        ("depth_hist_plot", depth_histogram_figure(depth_counter)),
        ("covered_fraction_plot", covered_fraction_figure(depth_counter, ref_bp)),
        ("mapped_bp_hist_plot", histogram_figure(
            covered_bp_values,
            "Mapped bp per contig",
            "mapped query bp"
        )),
        ("contig_fraction_hist_plot", histogram_figure(
            coverage_fraction_values,
            "Contig coverage fraction",
            "fraction of contig covered",
            bins=dict(start=0, end=1, size=0.05)
        )),
        ("top_contigs_plot", top_contigs_figure(region_summary_rows)),
        ("regions_hist_plot", histogram_figure(
            region_count_values,
            "Mapped regions per contig",
            "regions per contig",
            bins=dict(start=0.5, end=max(region_count_values or [1]) + 0.5, size=1)
        )),
        ("gap_hist_plot", histogram_figure(
            gap_values,
            "Internal query gaps per contig",
            "total internal gap bp"
        )),
        ("strand_plot", bar_counts_figure(strand_counter, "Strand patterns", "strands")),
        ("order_hist_plot", histogram_figure(
            order_values,
            "Order concordance per contig",
            "order-concordant fraction",
            bins=dict(start=0, end=1, size=0.05)
        ))
    ]

    reference_label = " | ".join(refs[:5])
    if len(refs) > 5:
        reference_label += f" (+{len(refs) - 5} more)"

    table_columns = [
        ("Contig", "contig"),
        ("Status", "status"),
        ("Length", "length"),
        ("Mapped bp", "mapped_bp"),
        ("Mapped fraction", "mapped_fraction"),
        ("Span fraction", "q_span_fraction"),
        ("Gap bp", "q_gap_bp"),
        ("Max gap", "q_gap_max"),
        ("Regions", "region_count"),
        ("Secondary", "secondary_hits"),
        ("Ref segments", "ref_segments"),
        ("Multi-segment", "multi_segment"),
        ("Strands", "strands"),
        ("Strand changes", "strand_changes"),
        ("Order", "order_fraction"),
        ("MapQ", "mapq")
    ]

    parts = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Single-reference mapping dashboard</title>",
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
        "<header><h1>Single-reference mapping dashboard</h1>",
        f"<p>{escape(reference_label or 'NA')} | Ref segments: {len(refs)} | "
        f"Strand changes: {strand_changes:,}</p></header>",
        "<main>",
        summary_cards_html(cards),
        '<div class="panel"><div id="overview_plot"></div></div>',
        '<div class="grid">'
    ]
    for div_id, figure in figures[1:]:
        parts.append(f'<div class="panel"><div id="{div_id}"></div></div>')
    parts.append("</div>")
    parts.append('<div class="panel"><h2>Per-contig metrics</h2>')
    parts.append('<input id="contigFilter" class="filter" placeholder="Filter by contig, status, or reference segment">')
    parts.append('<div class="table-wrap">')
    parts.append(table_html(table_columns, contig_table_rows(summary_rows, region_summaries, q_lengths), "contigTable"))
    parts.append("</div></div>")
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

    with open(output_path, "w") as handle:
        handle.write("".join(parts))
