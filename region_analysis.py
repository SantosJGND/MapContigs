import csv
import os
from collections import Counter, defaultdict

import pysam

QUERY_OPS = {0, 1, 4, 5, 7, 8}
ALIGNED_OPS = {0, 1, 7, 8}
CLIP_OPS = {4, 5}
REFERENCE_OPS = {0, 2, 3, 7, 8}

REGION_COLUMNS = [
    "contig", "ref", "ref_index", "strand", "alignment_type", "region_index",
    "q_start", "q_end", "q_length", "aligned_bp", "r_start", "r_end",
    "oriented_r_start", "oriented_r_end", "mapq", "score", "nm", "tp",
    "gap_q_to_prev", "gap_r_to_prev", "ordered_vs_prev"
]

SEGMENT_COLUMNS = [
    "contig", "ref", "ref_index", "strands", "strand_changes", "region_count",
    "secondary_hit_count", "q_start_min", "q_end_max", "q_span",
    "q_span_fraction", "q_covered_bp", "q_gap_bp", "q_gap_max",
    "q_leading_gap", "q_trailing_gap", "r_start_min", "r_end_max", "r_span",
    "r_span_fraction", "r_covered_bp", "r_gap_bp", "r_gap_max",
    "r_leading_gap", "r_trailing_gap", "order_concordant_pairs",
    "order_total_pairs", "order_concordant_fraction"
]

SUMMARY_COLUMNS = [
    "contig", "ref_ids", "ref_segment_count", "multi_segment", "strands",
    "strand_changes", "region_count", "secondary_hit_count", "q_start_min",
    "q_end_max", "q_span", "q_span_fraction", "q_covered_bp", "q_gap_bp",
    "q_gap_max", "q_leading_gap", "q_trailing_gap", "r_span_sum",
    "order_concordant_pairs", "order_total_pairs", "order_concordant_fraction"
]


def fraction(numerator, denominator):
    if not denominator:
        return "NA"
    return round(numerator / denominator, 6)


def cigar_query_length(read):
    return sum(n for op, n in (read.cigartuples or []) if op in QUERY_OPS)


def query_interval(read):
    q_pos = 0
    q_start = None
    q_end = None
    aligned_bp = 0
    for op, n in (read.cigartuples or []):
        if op in CLIP_OPS:
            q_pos += n
        elif op in ALIGNED_OPS:
            if q_start is None:
                q_start = q_pos
            q_pos += n
            aligned_bp += n
            q_end = q_pos
    if q_start is None:
        return None, None, 0
    return q_start + 1, q_end, aligned_bp


def reference_interval(read):
    r_start = read.reference_start + 1
    r_end = read.reference_end
    if r_end is None:
        r_bp = sum(n for op, n in (read.cigartuples or []) if op in REFERENCE_OPS)
        r_end = r_start + r_bp - 1 if r_bp else None
    return r_start, r_end


def read_length(read):
    length = read.query_length
    if not length:
        length = cigar_query_length(read)
    return length


def collect_regions(sam_path):
    regions = []
    secondary_counts = Counter()
    contig_lengths = {}
    ref_lengths = {}
    with pysam.AlignmentFile(sam_path, "r") as sam:
        ref_indices = {name: index for index, name in enumerate(sam.references)}
        for name, length in zip(sam.references, sam.lengths):
            ref_lengths[name] = length

        for read in sam:
            q_length = read_length(read)
            if q_length and read.query_name not in contig_lengths:
                contig_lengths[read.query_name] = q_length

            if read.is_unmapped:
                continue

            contig = read.query_name
            ref = read.reference_name
            if read.is_secondary:
                secondary_counts[(contig, ref)] += 1
                continue

            q_start, q_end, aligned_bp = query_interval(read)
            r_start, r_end = reference_interval(read)
            if q_start is None or r_end is None:
                continue

            regions.append({
                "contig": contig,
                "ref": ref,
                "ref_index": ref_indices.get(ref, -1),
                "strand": "-" if read.is_reverse else "+",
                "alignment_type": "supplementary" if read.is_supplementary else "primary",
                "q_start": q_start,
                "q_end": q_end,
                "q_length": q_length,
                "aligned_bp": aligned_bp,
                "r_start": r_start,
                "r_end": r_end,
                "mapq": read.mapping_quality,
                "score": read.get_tag("AS") if read.has_tag("AS") else "NA",
                "nm": read.get_tag("NM") if read.has_tag("NM") else "NA",
                "tp": read.get_tag("tp") if read.has_tag("tp") else "NA"
            })

    return regions, secondary_counts, contig_lengths, ref_lengths


def oriented_interval(region, ref_length):
    if region["strand"] == "-":
        return ref_length - region["r_end"] + 1, ref_length - region["r_start"] + 1
    return region["r_start"], region["r_end"]


def annotate_regions(regions, ref_length):
    annotated = []
    for region in sorted(
        regions,
        key=lambda r: (r["q_start"], r["q_end"], oriented_interval(r, ref_length)[0])
    ):
        oriented_start, oriented_end = oriented_interval(region, ref_length)
        row = dict(region)
        row["oriented_r_start"] = oriented_start
        row["oriented_r_end"] = oriented_end
        row["region_index"] = len(annotated) + 1
        row["gap_q_to_prev"] = 0
        row["gap_r_to_prev"] = 0
        row["ordered_vs_prev"] = "NA"
        if annotated:
            previous = annotated[-1]
            row["gap_q_to_prev"] = max(0, row["q_start"] - previous["q_end"] - 1)
            row["gap_r_to_prev"] = max(0, oriented_start - previous["oriented_r_end"] - 1)
            row["ordered_vs_prev"] = 1 if oriented_start >= previous["oriented_r_start"] else 0
        annotated.append(row)
    return annotated


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        elif end > merged[-1][1]:
            merged[-1][1] = end
    return merged


def interval_stats(intervals, total_length, prefix):
    stats = {
        prefix + "_start_min": "NA",
        prefix + "_end_max": "NA",
        prefix + "_span": 0,
        prefix + "_span_fraction": "NA",
        prefix + "_covered_bp": 0,
        prefix + "_gap_bp": 0,
        prefix + "_gap_max": 0,
        prefix + "_leading_gap": "NA",
        prefix + "_trailing_gap": "NA"
    }
    merged = merge_intervals(intervals)
    if not merged:
        return stats

    gaps = [merged[i + 1][0] - merged[i][1] - 1 for i in range(len(merged) - 1)]
    start = merged[0][0]
    end = merged[-1][1]
    span = end - start + 1
    stats.update({
        prefix + "_start_min": start,
        prefix + "_end_max": end,
        prefix + "_span": span,
        prefix + "_span_fraction": fraction(span, total_length),
        prefix + "_covered_bp": sum(interval_end - interval_start + 1 for interval_start, interval_end in merged),
        prefix + "_gap_bp": sum(max(0, gap) for gap in gaps),
        prefix + "_gap_max": max([0] + [max(0, gap) for gap in gaps]),
        prefix + "_leading_gap": start - 1,
        prefix + "_trailing_gap": total_length - end if total_length else "NA"
    })
    return stats


def summarize_segment(contig, ref, rows, secondary_counts, contig_lengths, ref_lengths):
    strands = [row["strand"] for row in rows]
    pair_count = max(0, len(rows) - 1)
    ordered_pairs = sum(row["ordered_vs_prev"] == 1 for row in rows)
    summary = {
        "contig": contig,
        "ref": ref,
        "ref_index": rows[0]["ref_index"],
        "strands": ";".join(sorted(set(strands))),
        "strand_changes": sum(1 for first, second in zip(strands, strands[1:]) if first != second),
        "region_count": len(rows),
        "secondary_hit_count": secondary_counts.get((contig, ref), 0),
        "order_concordant_pairs": ordered_pairs,
        "order_total_pairs": pair_count,
        "order_concordant_fraction": fraction(ordered_pairs, pair_count) if pair_count else "NA"
    }
    summary.update(interval_stats(
        [(row["q_start"], row["q_end"]) for row in rows],
        contig_lengths.get(contig),
        "q"
    ))
    summary.update(interval_stats(
        [(row["oriented_r_start"], row["oriented_r_end"]) for row in rows],
        ref_lengths.get(ref),
        "r"
    ))
    return summary


def summarize_contig(contig, segments, contig_lengths):
    rows = [row for segment in segments for row in segment["rows"]]
    summaries = [segment["summary"] for segment in segments]
    strands = [row["strand"] for segment in segments for row in segment["rows"]]
    ordered_segments = sorted(segments, key=lambda segment: segment["summary"]["ref_index"])
    ordered_pairs = sum(summary["order_concordant_pairs"] for summary in summaries)
    pair_count = sum(summary["order_total_pairs"] for summary in summaries)

    summary = {
        "contig": contig,
        "ref_ids": ";".join(segment["summary"]["ref"] for segment in ordered_segments),
        "ref_segment_count": len(segments),
        "multi_segment": 1 if len(segments) > 1 else 0,
        "strands": ";".join(sorted(set(strands))),
        "strand_changes": sum(summary["strand_changes"] for summary in summaries),
        "region_count": len(rows),
        "secondary_hit_count": sum(summary["secondary_hit_count"] for summary in summaries),
        "r_span_sum": sum(summary["r_span"] for summary in summaries),
        "order_concordant_pairs": ordered_pairs,
        "order_total_pairs": pair_count,
        "order_concordant_fraction": fraction(ordered_pairs, pair_count) if pair_count else "NA"
    }
    summary.update(interval_stats(
        [(row["q_start"], row["q_end"]) for row in rows],
        contig_lengths.get(contig),
        "q"
    ))
    return summary


def write_tsv(path, columns, rows):
    directory = os.path.dirname(path)
    if directory:
        os.makedirs(directory, exist_ok=True)
    with open(path, "w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row.get(column, "NA") for column in columns])


def write_region_tables(sam_path, output_dir):
    regions, secondary_counts, contig_lengths, ref_lengths = collect_regions(sam_path)
    grouped = defaultdict(list)
    for region in regions:
        grouped[(region["contig"], region["ref"])].append(region)

    region_rows = []
    segment_summaries = []
    segments_by_contig = defaultdict(list)

    for (contig, ref), group in sorted(grouped.items(), key=lambda item: (item[0][0], item[1][0]["ref_index"])):
        rows = annotate_regions(group, ref_lengths.get(ref, 0))
        region_rows.extend(rows)
        summary = summarize_segment(
            contig, ref, rows, secondary_counts, contig_lengths, ref_lengths
        )
        segment_summaries.append(summary)
        segments_by_contig[contig].append({"contig": contig, "ref": ref, "rows": rows, "summary": summary})

    region_rows.sort(key=lambda row: (row["contig"], row["ref_index"], row["q_start"]))
    segment_summaries.sort(key=lambda row: (row["contig"], row["ref_index"]))
    contig_summaries = [
        summarize_contig(contig, segments, contig_lengths)
        for contig, segments in segments_by_contig.items()
    ]
    contig_summaries.sort(key=lambda row: row["contig"])

    paths = {
        "regions": os.path.join(output_dir, "mapped_regions.tsv"),
        "segments": os.path.join(output_dir, "region_segments.tsv"),
        "summary": os.path.join(output_dir, "region_summary.tsv")
    }
    write_tsv(paths["regions"], REGION_COLUMNS, region_rows)
    write_tsv(paths["segments"], SEGMENT_COLUMNS, segment_summaries)
    write_tsv(paths["summary"], SUMMARY_COLUMNS, contig_summaries)
    return paths, len(contig_summaries), len(region_rows)
