#!/usr/bin/env python3
"""
Convert tandem repeat BED from original assembly coordinates
to split reference coordinates.

Handles:
  - chr_neo-X (with dash) → split into chr_neo_X_0_2000000000
    and chr_neo_X_2000000000_2305695246 based on position
  - chr_N style names → chr_N_0_<length> using the .fai
  - scaffold_* entries → attempt name match via fai, skip if not found

Usage:
  python3 convert_bed_to_split_ref.py \
      --fai Pdec.reference.split.fasta.fai \
      --bed input.bed \
      --out output_split_ref.bed
"""

import argparse
import sys

def load_fai(fai_path):
    """Returns dict: original_name -> list of (split_contig_name, start_offset, length)"""
    contigs = []
    with open(fai_path) as f:
        for line in f:
            name = line.split()[0]
            length = int(line.split()[1])
            contigs.append((name, length))
    return contigs

def build_name_map(contigs):
    """
    Build mapping from source names to split contigs.
    Split contig names follow the pattern: origname_start_end
    e.g. chr_neo_X_0_2000000000 came from chr_neo_X spanning 0..2000000000
         chr_neo_X_2000000000_2305695246 came from chr_neo_X spanning 2000000000..end
         chr_1_0_1562257192 came from chr_1 spanning 0..end (unsplit)

    We parse the contig name to extract the base name and offset.
    """
    name_map = {}  # base_name -> list of (contig_name, offset_start, offset_end)

    for contig_name, length in contigs:
        parts = contig_name.rsplit('_', 2)
        # Try to parse last two parts as integers (start, end)
        try:
            offset_start = int(parts[-2])
            offset_end = int(parts[-1])
            base_name = '_'.join(parts[:-2])
        except (ValueError, IndexError):
            # No coordinate suffix — treat as unsplit, offset 0
            base_name = contig_name
            offset_start = 0
            offset_end = length

        if base_name not in name_map:
            name_map[base_name] = []
        name_map[base_name].append((contig_name, offset_start, offset_end))

    return name_map

def normalize_name(name):
    """
    Normalize chromosome names to match the base names derived from split contigs.
    e.g. chr_neo-X -> chr_neo_X
         chrX      -> chrX (unchanged)
         chr_1     -> chr_1
    """
    return name.replace('-', '_')

def convert_bed(fai_path, bed_path, out_path):
    contigs = load_fai(fai_path)
    name_map = build_name_map(contigs)

    skipped = 0
    converted = 0
    out_lines = []

    with open(bed_path) as f:
        for lineno, line in enumerate(f, 1):
            line = line.rstrip('\n')
            if not line or line.startswith('#'):
                out_lines.append(line)
                continue

            fields = line.split('\t')
            if len(fields) < 3:
                fields = line.split()
            if len(fields) < 3:
                skipped += 1
                continue

            orig_chrom = fields[0]
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError:
                skipped += 1
                continue

            norm = normalize_name(orig_chrom)

            if norm not in name_map:
                # Try direct match
                if orig_chrom in name_map:
                    norm = orig_chrom
                else:
                    print(f"  SKIP line {lineno}: '{orig_chrom}' not found in reference", file=sys.stderr)
                    skipped += 1
                    continue

            # Find which split contig(s) this interval falls in
            for (contig_name, offset_start, offset_end) in sorted(name_map[norm], key=lambda x: x[1]):
                # Overlap check
                ovl_start = max(start, offset_start)
                ovl_end = min(end, offset_end)
                if ovl_start >= ovl_end:
                    continue

                # Convert to contig-local coordinates
                local_start = ovl_start - offset_start
                local_end = ovl_end - offset_start

                new_fields = fields.copy()
                new_fields[0] = contig_name
                new_fields[1] = str(local_start)
                new_fields[2] = str(local_end)
                out_lines.append('\t'.join(new_fields))
                converted += 1

    with open(out_path, 'w') as f:
        f.write('\n'.join(out_lines))
        if out_lines:
            f.write('\n')

    print(f"Done: {converted} intervals converted, {skipped} skipped.", file=sys.stderr)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fai',  required=True, help='Split reference .fai index')
    parser.add_argument('--bed',  required=True, help='Input BED file')
    parser.add_argument('--out',  required=True, help='Output BED file')
    args = parser.parse_args()
    convert_bed(args.fai, args.bed, args.out)


