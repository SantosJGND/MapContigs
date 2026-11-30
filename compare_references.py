#!/usr/bin/env python3
import argparse
import csv
import gzip
import json
import os
import tempfile
from collections import defaultdict
from pathlib import Path

import pysam
from Bio import SeqIO

from map_contigs import run_minimap2
from region_analysis import write_region_tables, write_tsv
from visualize_comparison import write_comparison_html

WEIGHT_NAMES = ["query_cov", "identity", "contig", "order", "breadth", "secondary"]
DEFAULT_WEIGHTS = "0.35,0.25,0.15,0.15,0.10,0.10"
SCORE_FORMULA = (
    "0.35*mapped_query_fraction + 0.25*identity + 0.15*mapped_contig_fraction "
    "+ 0.15*order_concordant_fraction + 0.10*ref_breadth - 0.10*secondary_hit_rate"
)
HIERARCHY = [
    "mapped_query_bp",
    "mapped_contigs",
    "identity",
    "order_concordant_fraction",
    "secondary_hit_rate ascending",
    "ref_breadth"
]

REFERENCE_COLUMNS = [
    "status", "error", "ref_id", "assembly_accession", "organism_name", "taxid",
    "assembly_level", "refseq_category", "assembly_name", "ref_segments", "ref_bp",
    "ref_breadth_bp", "ref_breadth", "total_contigs", "mapped_contigs",
    "mapped_contig_fraction", "mapped_query_bp", "mapped_query_fraction",
    "aligned_bp", "compare_bp", "nm", "identity", "mapq_sum", "score_sum",
    "region_count", "secondary_hit_count", "secondary_hit_rate",
    "order_concordant_pairs", "order_total_pairs", "order_concordant_fraction",
    "multi_segment_contigs", "multi_segment_rate", "composite_score"
]

RANK_COLUMNS = ["hierarchical_rank", "composite_rank", "rank_delta"] + REFERENCE_COLUMNS

CONTIG_BEST_COLUMNS = [
    "contig", "contig_length", "status", "best_ref_id", "best_organism_name",
    "best_assembly_level", "best_mapped_query_bp", "best_query_coverage",
    "best_identity", "best_q_span_fraction", "best_order_concordant_fraction",
    "best_secondary_hit_rate", "best_region_count", "best_ref_ids",
    "best_composite_score", "runner_up_ref_id", "runner_up_organism_name",
    "runner_up_mapped_query_bp", "runner_up_identity",
    "runner_up_composite_score", "composite_best_ref_id",
    "composite_best_score", "score_margin", "rank_disagreement", "ambiguous"
]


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


def ratio(numerator, denominator):
    if not denominator:
        return 0.0
    return numerator / denominator


def parse_weights(text):
    try:
        values = [float(value) for value in text.split(",")]
    except ValueError as error:
        raise argparse.ArgumentTypeError(f"invalid weights: {error}")
    if len(values) != len(WEIGHT_NAMES):
        raise argparse.ArgumentTypeError(
            f"expected {len(WEIGHT_NAMES)} comma-separated weights"
        )
    return dict(zip(WEIGHT_NAMES, values))


def weighted_score(metrics, weights):
    score = (
        weights["query_cov"] * metrics["query_cov"]
        + weights["identity"] * metrics["identity"]
        + weights["contig"] * metrics["contig"]
        + weights["order"] * metrics["order"]
        + weights["breadth"] * metrics["breadth"]
        - weights["secondary"] * metrics["secondary"]
    )
    return round(max(0.0, min(1.0, score)), 6)


def load_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_manifest(path):
    manifest = {}
    if not path or not os.path.exists(path):
        return manifest
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            manifest[row["assembly_accession"]] = row
    return manifest


def load_failed(path):
    failed = set()
    if not path or not os.path.exists(path):
        return failed
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            failed.add(row["assembly_accession"])
    return failed


def reference_id(path):
    return path.name[:-len("_genomic.fna.gz")]


def discover_references(ref_dir, failed, max_refs=None):
    selected = []
    for path in sorted(ref_dir.glob("*_genomic.fna.gz")):
        identifier = reference_id(path)
        if identifier in failed:
            continue
        selected.append((identifier, path))
        if max_refs and len(selected) >= max_refs:
            break
    return selected


def fasta_lengths(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    lengths = {}
    with opener(path, "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            lengths[record.id] = len(record.seq)
    return lengths


def sam_reference_lengths(sam_path):
    with pysam.AlignmentFile(str(sam_path), "r") as sam:
        return dict(zip(sam.references, sam.lengths))


def empty_quality():
    return {
        "aligned_bp": 0,
        "compare_bp": 0,
        "nm": 0,
        "mapq_sum": 0,
        "score_sum": 0,
        "records": 0
    }


def sam_quality_stats(sam_path):
    overall = empty_quality()
    per_contig = defaultdict(empty_quality)
    with pysam.AlignmentFile(str(sam_path), "r") as sam:
        for read in sam:
            if read.is_unmapped or read.is_secondary:
                continue
            aligned_bp = 0
            compare_bp = 0
            for operation, length in (read.cigartuples or []):
                if operation in (0, 7, 8):
                    compare_bp += length
                    aligned_bp += length
                elif operation == 1:
                    aligned_bp += length
            values = {
                "aligned_bp": aligned_bp,
                "compare_bp": compare_bp,
                "nm": read.get_tag("NM") if read.has_tag("NM") else 0,
                "mapq_sum": read.mapping_quality if read.mapping_quality >= 0 else 0,
                "score_sum": read.get_tag("AS") if read.has_tag("AS") else 0,
                "records": 1
            }
            for target in (overall, per_contig[read.query_name]):
                for key, value in values.items():
                    target[key] += value
    return overall, per_contig


def identity_from_quality(quality):
    compare_bp = quality.get("compare_bp", 0)
    if not compare_bp:
        return 0.0
    identity = 1 - quality.get("nm", 0) / compare_bp
    return round(max(0.0, min(1.0, identity)), 6)


def error_reference_row(identifier, metadata, error):
    row = {column: "NA" for column in REFERENCE_COLUMNS}
    row.update({
        "status": "error",
        "error": str(error),
        "ref_id": identifier,
        "assembly_accession": metadata.get("assembly_accession", identifier),
        "organism_name": metadata.get("organism_name", "NA"),
        "taxid": metadata.get("taxid", "NA"),
        "assembly_level": metadata.get("assembly_level", "NA"),
        "refseq_category": metadata.get("refseq_category", "NA"),
        "assembly_name": metadata.get("assembly_name", "NA")
    })
    return row


def process_reference(args, weights, identifier, ref_path, metadata, query_lengths):
    with tempfile.TemporaryDirectory(prefix=".reference_", dir=str(args.out)) as temp_dir:
        sam_path = Path(temp_dir) / "alignments.sam"
        run_minimap2(
            str(args.contigs),
            str(ref_path),
            str(sam_path),
            preset=args.preset,
            threads=args.threads
        )

        ref_lengths = sam_reference_lengths(sam_path)
        region_paths, _, _ = write_region_tables(str(sam_path), temp_dir)
        summary_rows = load_tsv(region_paths["summary"])
        segment_rows = load_tsv(region_paths["segments"])
        quality_overall, quality_by_contig = sam_quality_stats(sam_path)

    total_query_bp = sum(query_lengths.values())
    total_contigs = len(query_lengths)
    mapped_contigs = len(summary_rows)
    mapped_query_bp = sum(as_int(row.get("q_covered_bp")) for row in summary_rows)
    region_count = sum(as_int(row.get("region_count")) for row in summary_rows)
    secondary_hit_count = sum(as_int(row.get("secondary_hit_count")) for row in summary_rows)
    secondary_hit_rate = ratio(secondary_hit_count, region_count + secondary_hit_count)
    order_pairs = sum(as_int(row.get("order_total_pairs")) for row in summary_rows)
    order_hits = sum(as_int(row.get("order_concordant_pairs")) for row in summary_rows)
    order_fraction = ratio(order_hits, order_pairs) if order_pairs else 1.0
    ref_bp = sum(ref_lengths.values())
    ref_breadth_bp = sum(as_int(row.get("r_covered_bp")) for row in segment_rows)
    ref_breadth = ratio(ref_breadth_bp, ref_bp)
    mapped_query_fraction = ratio(mapped_query_bp, total_query_bp)
    mapped_contig_fraction = ratio(mapped_contigs, total_contigs)
    identity = identity_from_quality(quality_overall)
    multi_segment_contigs = sum(as_int(row.get("multi_segment")) for row in summary_rows)
    composite_score = weighted_score({
        "query_cov": mapped_query_fraction,
        "identity": identity,
        "contig": mapped_contig_fraction,
        "order": order_fraction,
        "breadth": ref_breadth,
        "secondary": secondary_hit_rate
    }, weights)

    row = {
        "status": "ok",
        "error": "NA",
        "ref_id": identifier,
        "assembly_accession": metadata.get("assembly_accession", identifier),
        "organism_name": metadata.get("organism_name", "NA"),
        "taxid": metadata.get("taxid", "NA"),
        "assembly_level": metadata.get("assembly_level", "NA"),
        "refseq_category": metadata.get("refseq_category", "NA"),
        "assembly_name": metadata.get("assembly_name", "NA"),
        "ref_segments": len(ref_lengths),
        "ref_bp": ref_bp,
        "ref_breadth_bp": ref_breadth_bp,
        "ref_breadth": round(ref_breadth, 6),
        "total_contigs": total_contigs,
        "mapped_contigs": mapped_contigs,
        "mapped_contig_fraction": round(mapped_contig_fraction, 6),
        "mapped_query_bp": mapped_query_bp,
        "mapped_query_fraction": round(mapped_query_fraction, 6),
        "aligned_bp": quality_overall["aligned_bp"],
        "compare_bp": quality_overall["compare_bp"],
        "nm": quality_overall["nm"],
        "identity": identity,
        "mapq_sum": quality_overall["mapq_sum"],
        "score_sum": quality_overall["score_sum"],
        "region_count": region_count,
        "secondary_hit_count": secondary_hit_count,
        "secondary_hit_rate": round(secondary_hit_rate, 6),
        "order_concordant_pairs": order_hits,
        "order_total_pairs": order_pairs,
        "order_concordant_fraction": round(order_fraction, 6),
        "multi_segment_contigs": multi_segment_contigs,
        "multi_segment_rate": round(ratio(multi_segment_contigs, mapped_contigs), 6),
        "composite_score": composite_score
    }

    contig_rows = []
    for summary in summary_rows:
        contig = summary["contig"]
        contig_length = query_lengths.get(contig, as_int(summary.get("q_span")))
        contig_mapped_bp = as_int(summary.get("q_covered_bp"))
        contig_region_count = as_int(summary.get("region_count"))
        contig_secondary = as_int(summary.get("secondary_hit_count"))
        contig_secondary_rate = ratio(contig_secondary, contig_region_count + contig_secondary)
        contig_order = as_float(summary.get("order_concordant_fraction"), default=1.0)
        contig_identity = identity_from_quality(quality_by_contig.get(contig, empty_quality()))
        contig_breadth_bp = sum(
            as_int(segment.get("r_covered_bp"))
            for segment in segment_rows
            if segment.get("contig") == contig
        )
        contig_breadth = ratio(contig_breadth_bp, ref_bp)
        contig_query_fraction = ratio(contig_mapped_bp, contig_length)
        contig_score = weighted_score({
            "query_cov": contig_query_fraction,
            "identity": contig_identity,
            "contig": as_float(summary.get("q_span_fraction")),
            "order": contig_order,
            "breadth": contig_breadth,
            "secondary": contig_secondary_rate
        }, weights)
        contig_rows.append({
            "contig": contig,
            "ref_id": identifier,
            "organism_name": metadata.get("organism_name", "NA"),
            "assembly_level": metadata.get("assembly_level", "NA"),
            "contig_length": contig_length,
            "mapped_query_bp": contig_mapped_bp,
            "query_coverage": round(contig_query_fraction, 6),
            "identity": contig_identity,
            "q_span_fraction": as_float(summary.get("q_span_fraction")),
            "q_gap_bp": as_int(summary.get("q_gap_bp")),
            "q_gap_max": as_int(summary.get("q_gap_max")),
            "r_covered_bp": contig_breadth_bp,
            "ref_breadth": round(contig_breadth, 6),
            "compare_bp": quality_by_contig.get(contig, empty_quality())["compare_bp"],
            "nm": quality_by_contig.get(contig, empty_quality())["nm"],
            "mapq_sum": quality_by_contig.get(contig, empty_quality())["mapq_sum"],
            "score_sum": quality_by_contig.get(contig, empty_quality())["score_sum"],
            "region_count": contig_region_count,
            "secondary_hit_count": contig_secondary,
            "secondary_hit_rate": round(contig_secondary_rate, 6),
            "order_concordant_fraction": round(contig_order, 6),
            "multi_segment": as_int(summary.get("multi_segment")),
            "ref_ids": summary.get("ref_ids", "NA"),
            "composite_score": contig_score
        })

    return row, contig_rows


def hierarchical_key(row):
    return (
        row["mapped_query_bp"],
        row["mapped_contigs"],
        row["identity"],
        row["order_concordant_fraction"],
        -row["secondary_hit_rate"],
        row["ref_breadth"]
    )


def contig_hierarchical_key(row):
    return (
        row["mapped_query_bp"],
        row["identity"],
        row["q_span_fraction"],
        row["order_concordant_fraction"],
        -row["secondary_hit_rate"],
        row["ref_breadth"]
    )


def finalize_rankings(reference_rows):
    valid_rows = [row for row in reference_rows if row["status"] == "ok"]
    for rank, row in enumerate(
        sorted(valid_rows, key=hierarchical_key, reverse=True), start=1
    ):
        row["hierarchical_rank"] = rank
    for rank, row in enumerate(
        sorted(valid_rows, key=lambda item: item["composite_score"], reverse=True), start=1
    ):
        row["composite_rank"] = rank
    for row in reference_rows:
        if row["status"] == "ok":
            row["rank_delta"] = row["hierarchical_rank"] - row["composite_rank"]
        else:
            row["hierarchical_rank"] = "NA"
            row["composite_rank"] = "NA"
            row["rank_delta"] = "NA"


def finalize_contig_hits(contig_rows, query_lengths):
    grouped = defaultdict(list)
    for row in contig_rows:
        grouped[row["contig"]].append(row)

    hits = []
    for contig, contig_length in query_lengths.items():
        candidates = grouped.get(contig, [])
        if not candidates:
            hits.append({
                "contig": contig,
                "contig_length": contig_length,
                "status": "no_hit",
                "best_ref_id": "NA",
                "best_organism_name": "NA",
                "best_assembly_level": "NA",
                "best_mapped_query_bp": 0,
                "best_query_coverage": 0,
                "best_identity": 0,
                "best_q_span_fraction": 0,
                "best_order_concordant_fraction": 0,
                "best_secondary_hit_rate": 0,
                "best_region_count": 0,
                "best_ref_ids": "NA",
                "best_composite_score": 0,
                "runner_up_ref_id": "NA",
                "runner_up_organism_name": "NA",
                "runner_up_mapped_query_bp": 0,
                "runner_up_identity": 0,
                "runner_up_composite_score": 0,
                "composite_best_ref_id": "NA",
                "composite_best_score": 0,
                "score_margin": 0,
                "rank_disagreement": 0,
                "ambiguous": 0
            })
            continue

        by_hierarchy = sorted(candidates, key=contig_hierarchical_key, reverse=True)
        by_composite = sorted(candidates, key=lambda item: item["composite_score"], reverse=True)
        best = by_hierarchy[0]
        runner_up = by_hierarchy[1] if len(by_hierarchy) > 1 else None
        composite_best = by_composite[0]
        margin = (
            round(best["composite_score"] - runner_up["composite_score"], 6)
            if runner_up else 0.0
        )
        rank_disagreement = 1 if best["ref_id"] != composite_best["ref_id"] else 0
        ambiguous = 1 if rank_disagreement or (runner_up and abs(margin) < 0.01) else 0

        hits.append({
            "contig": contig,
            "contig_length": contig_length,
            "status": "mapped",
            "best_ref_id": best["ref_id"],
            "best_organism_name": best["organism_name"],
            "best_assembly_level": best["assembly_level"],
            "best_mapped_query_bp": best["mapped_query_bp"],
            "best_query_coverage": best["query_coverage"],
            "best_identity": best["identity"],
            "best_q_span_fraction": best["q_span_fraction"],
            "best_order_concordant_fraction": best["order_concordant_fraction"],
            "best_secondary_hit_rate": best["secondary_hit_rate"],
            "best_region_count": best["region_count"],
            "best_ref_ids": best["ref_ids"],
            "best_composite_score": best["composite_score"],
            "runner_up_ref_id": runner_up["ref_id"] if runner_up else "NA",
            "runner_up_organism_name": runner_up["organism_name"] if runner_up else "NA",
            "runner_up_mapped_query_bp": runner_up["mapped_query_bp"] if runner_up else 0,
            "runner_up_identity": runner_up["identity"] if runner_up else 0,
            "runner_up_composite_score": runner_up["composite_score"] if runner_up else 0,
            "composite_best_ref_id": composite_best["ref_id"],
            "composite_best_score": composite_best["composite_score"],
            "score_margin": margin,
            "rank_disagreement": rank_disagreement,
            "ambiguous": ambiguous
        })

    hits.sort(key=lambda row: (row["status"] != "mapped", -row["best_mapped_query_bp"], row["contig"]))
    return hits


def main():
    parser = argparse.ArgumentParser(
        description="Map contigs against many references and rank closest genomes"
    )
    parser.add_argument("contigs", help="Contigs FASTA file (plain or .gz)")
    parser.add_argument("--ref-dir", required=True, help="Directory of *_genomic.fna.gz references")
    parser.add_argument("--manifest", required=True, help="NCBI manifest.tsv")
    parser.add_argument("--out", required=True, help="Output directory")
    parser.add_argument("--preset", default="asm20", help="minimap2 preset (default: asm20)")
    parser.add_argument("--threads", type=int, default=4, help="minimap2 threads (default: 4)")
    parser.add_argument("--max-refs", type=int, default=None, help="Only process first N references")
    parser.add_argument("--weights", default=DEFAULT_WEIGHTS, help="Six comma-separated score weights")
    args = parser.parse_args()

    weights = parse_weights(args.weights)
    args.contigs = Path(args.contigs).resolve()
    args.ref_dir = Path(args.ref_dir).resolve()
    args.manifest = Path(args.manifest).resolve()
    args.out = Path(args.out).resolve()
    args.out.mkdir(parents=True, exist_ok=True)

    failed_path = args.ref_dir / "failed.tsv"
    manifest = load_manifest(args.manifest)
    failed = load_failed(failed_path)
    references = discover_references(args.ref_dir, failed, args.max_refs)
    query_lengths = fasta_lengths(args.contigs)

    reference_rows = []
    contig_rows = []
    total = len(references)
    for index, (identifier, ref_path) in enumerate(references, start=1):
        print(f"[{index}/{total}] {identifier}", flush=True)
        metadata = manifest.get(identifier, {})
        try:
            row, rows_for_contigs = process_reference(
                args, weights, identifier, ref_path, metadata, query_lengths
            )
        except Exception as error:
            print(f"  error: {error}", flush=True)
            row = error_reference_row(identifier, metadata, error)
            rows_for_contigs = []
        reference_rows.append(row)
        contig_rows.extend(rows_for_contigs)

    finalize_rankings(reference_rows)
    contig_hits = finalize_contig_hits(contig_rows, query_lengths)

    write_tsv(args.out / "reference_metrics.tsv", REFERENCE_COLUMNS, reference_rows)
    write_tsv(args.out / "closest_references.tsv", RANK_COLUMNS, reference_rows)
    write_tsv(args.out / "contig_best_hits.tsv", CONTIG_BEST_COLUMNS, contig_hits)

    config = {
        "contigs": str(args.contigs),
        "ref_dir": str(args.ref_dir),
        "manifest": str(args.manifest),
        "out": str(args.out),
        "preset": args.preset,
        "threads": args.threads,
        "max_refs": args.max_refs,
        "weights": weights,
        "score_formula": SCORE_FORMULA,
        "hierarchy": HIERARCHY,
        "total_references": total,
        "total_contigs": len(query_lengths),
        "total_query_bp": sum(query_lengths.values())
    }
    with open(args.out / "run_config.json", "w") as handle:
        json.dump(config, handle, indent=2)
        handle.write("\n")

    dashboard_path = write_comparison_html(args.out)

    ok_count = sum(1 for row in reference_rows if row["status"] == "ok")
    mapped_contigs = sum(1 for row in contig_hits if row["status"] == "mapped")
    print(f"\nDone: {ok_count}/{total} references processed", flush=True)
    print(f"Mapped contigs with at least one reference: {mapped_contigs}/{len(query_lengths)}", flush=True)
    print(f"  - {args.out / 'reference_metrics.tsv'}", flush=True)
    print(f"  - {args.out / 'closest_references.tsv'}", flush=True)
    print(f"  - {args.out / 'contig_best_hits.tsv'}", flush=True)
    print(f"  - {args.out / 'run_config.json'}", flush=True)
    print(f"  - {dashboard_path}", flush=True)


if __name__ == "__main__":
    main()
