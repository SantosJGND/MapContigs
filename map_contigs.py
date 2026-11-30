#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from pathlib import Path

import pysam
from Bio import SeqIO

from region_analysis import write_region_tables


def run_minimap2(contigs_fa, reference_fa, output_sam, preset="asm5", threads=1):
    cmd = [
        "minimap2", "-ax", preset,
        "-t", str(threads),
        "-o", output_sam,
        reference_fa, contigs_fa
    ]
    print(f"Running: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)
    return output_sam


def is_bgzipped(path):
    with open(path, "rb") as handle:
        header = handle.read(18)
    return len(header) >= 18 and header[:4] == b"\x1f\x8b\x08\x04" and header[12:14] == b"BC"


def ensure_reference_index(reference_fa):
    if not is_bgzipped(reference_fa):
        return
    fai_path = reference_fa + ".fai"
    gzi_path = reference_fa + ".gzi"
    if not os.path.exists(fai_path) or not os.path.exists(gzi_path):
        pysam.faidx(reference_fa)


def parse_sam_get_mapped(sam_path):
    mapped = {}
    with pysam.AlignmentFile(sam_path, "r") as sam:
        for read in sam:
            if read.is_unmapped:
                continue
            ref_name = sam.get_reference_name(read.reference_id)
            start = read.reference_start + 1
            end = read.reference_end
            mapped[read.query_name] = {
                "ref": ref_name,
                "start": start,
                "end": end,
                "cigar": read.cigartuples
            }
    return mapped


def parse_sam_summary(sam_path, ref_lengths):
    all_contigs = {}
    with pysam.AlignmentFile(sam_path, "r") as sam:
        for read in sam:
            qname = read.query_name
            if qname not in all_contigs:
                all_contigs[qname] = {
                    "query": qname,
                    "status": "unmapped",
                    "ref": "NA",
                    "start": "NA",
                    "end": "NA",
                    "length": read.query_length,
                    "mapq": "NA",
                    "score": "NA"
                }
            if not read.is_unmapped and all_contigs[qname]["status"] == "unmapped":
                ref_name = sam.get_reference_name(read.reference_id)
                all_contigs[qname].update({
                    "status": "mapped",
                    "ref": ref_name,
                    "start": read.reference_start + 1,
                    "end": read.reference_end,
                    "mapq": read.mapping_quality,
                    "score": read.get_tag("AS") if read.has_tag("AS") else "NA"
                })
    return all_contigs


def write_summary_tsv(contigs_info, output_tsv):
    with open(output_tsv, "w") as f:
        f.write("contig\tstatus\tref\tstart\tend\tlength\tmapq\tscore\n")
        for info in contigs_info.values():
            f.write(f"{info['query']}\t{info['status']}\t{info['ref']}\t{info['start']}\t{info['end']}\t{info['length']}\t{info['mapq']}\t{info['score']}\n")


def extract_mapped_contigs(contigs_fa, mapped_info, output_fa):
    import gzip
    
    count = 0
    opener = gzip.open if contigs_fa.endswith('.gz') else open
    with opener(contigs_fa, "rt") as f_in, open(output_fa, "w") as out:
        for record in SeqIO.parse(f_in, "fasta"):
            if record.id in mapped_info:
                info = mapped_info[record.id]
                new_header = f"{record.id}|{info['ref']}:{info['start']}-{info['end']}"
                out.write(f">{new_header}\n")
                out.write(str(record.seq) + "\n")
                count += 1
    return count


def get_coverage_data(sam_path, reference_fa):
    ref_lengths = {}
    with pysam.FastaFile(reference_fa) as f:
        for name, length in zip(f.references, f.lengths):
            ref_lengths[name] = length
    
    coverage = {name: [0] * length for name, length in ref_lengths.items()}
    alignments = []
    
    with pysam.AlignmentFile(sam_path, "r") as sam:
        for read in sam:
            if read.is_unmapped:
                continue
            ref_name = sam.get_reference_name(read.reference_id)
            for pos in read.get_reference_positions():
                coverage[ref_name][pos] += 1
            
            alignments.append({
                "query": read.query_name,
                "ref": ref_name,
                "start": read.reference_start,
                "end": read.reference_end,
                "length": read.query_length
            })
    
    return coverage, alignments, ref_lengths


def main():
    parser = argparse.ArgumentParser(
        description="Map contigs to reference, extract mapped, visualize"
    )
    parser.add_argument("contigs", help="Contigs FASTA file")
    parser.add_argument("reference", help="Reference FASTA file (.fai required)")
    parser.add_argument("-o", "--output-dir", default="output", help="Output directory")
    parser.add_argument("--preset", default="asm5", help="minimap2 preset (default: asm5)")
    
    args = parser.parse_args()
    
    output_dir = os.path.abspath(args.output_dir)
    os.makedirs(output_dir, exist_ok=True)
    
    contigs_path = os.path.abspath(args.contigs)
    reference_path = os.path.abspath(args.reference)
    ensure_reference_index(reference_path)
    
    sam_file = os.path.join(output_dir, "alignments.sam")
    mapped_fa = os.path.join(output_dir, "mapped.fa")
    html_file = os.path.join(output_dir, "visualization.html")
    tsv_file = os.path.join(output_dir, "summary.tsv")
    
    print(f"Mapping contigs to reference...")
    run_minimap2(contigs_path, reference_path, sam_file, args.preset)
    
    print(f"Extracting mapped contigs...")
    mapped_info = parse_sam_get_mapped(sam_file)
    count = extract_mapped_contigs(contigs_path, mapped_info, mapped_fa)
    print(f"Wrote {count} mapped contigs to {mapped_fa}")
    
    print(f"Generating summary...")
    ref_lengths = {}
    with pysam.FastaFile(reference_path) as f:
        for name, length in zip(f.references, f.lengths):
            ref_lengths[name] = length
    contigs_info = parse_sam_summary(sam_file, ref_lengths)
    write_summary_tsv(contigs_info, tsv_file)
    mapped_count = sum(1 for c in contigs_info.values() if c["status"] == "mapped")
    total_count = len(contigs_info)
    print(f"Summary: {mapped_count}/{total_count} contigs mapped")
    print(f"Wrote summary to {tsv_file}")
    
    print(f"Analyzing mapped regions...")
    region_paths, region_contigs, region_count = write_region_tables(sam_file, output_dir)
    print(f"Analyzed {region_count} regions across {region_contigs} contigs")
    
    print(f"Generating visualization...")
    from visualize import generate_html
    coverage, alignments, ref_lengths = get_coverage_data(sam_file, reference_path)
    generate_html(
        coverage,
        alignments,
        ref_lengths,
        html_file,
        region_paths["regions"],
        region_paths["summary"],
        tsv_file
    )
    print(f"Visualization saved to {html_file}")
    
    print(f"\nDone! Output files:")
    print(f"  - {mapped_fa}")
    print(f"  - {tsv_file}")
    print(f"  - {html_file}")
    print(f"  - {region_paths['regions']}")
    print(f"  - {region_paths['segments']}")
    print(f"  - {region_paths['summary']}")


if __name__ == "__main__":
    main()
