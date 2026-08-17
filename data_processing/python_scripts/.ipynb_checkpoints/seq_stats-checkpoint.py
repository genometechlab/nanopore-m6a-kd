#!/usr/bin/env python3
"""
Multithreaded Sequencing Statistics Calculator for BAM and FASTQ files
Outputs detailed alignment and read statistics to TSV file
"""

import sys
import os
import numpy as np
import pysam
import gzip
from Bio import SeqIO
import argparse
from collections import Counter, defaultdict
import pandas as pd
from multiprocessing import Pool, cpu_count, Queue
from functools import partial
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from queue import Queue as ThreadQueue

def calculate_n50(lengths):
    """Calculate N50 from a list of lengths"""
    if not lengths:
        return 0
    
    sorted_lengths = sorted(lengths , reverse=True)
    total_length = sum(sorted_lengths)
    target = total_length / 2
    
    cumsum = 0
    for length in sorted_lengths:
        cumsum += length
        if cumsum >= target:
            return length
    return sorted_lengths[-1]

def process_fastq_batch(records):
    """Process a batch of FASTQ records"""
    lengths = []
    count = 0
    for record in records:
        lengths.append(len(record.seq))
        count += 1
    return lengths, count

def read_fastq_stats_parallel(fastq_file, num_threads=4):
    """Calculate statistics for FASTQ file using multiple threads"""
    print(f"Processing FASTQ file with {num_threads} threads: {fastq_file}")
    
    if fastq_file.endswith('.gz'):
        handle = gzip.open(fastq_file, "rt")
    else:
        handle = open(fastq_file, "r")
    
    # Read in batches and process in parallel
    batch_size = 10000
    all_lengths = []
    total_reads = 0
    
    with ThreadPoolExecutor(max_workers=num_threads) as executor:
        futures = []
        batch = []
        
        for i, record in enumerate(SeqIO.parse(handle, "fastq")):
            batch.append(record)
            
            if len(batch) >= batch_size:
                futures.append(executor.submit(process_fastq_batch, batch))
                batch = []
                
            if i % 50000 == 0:
                print(f"  Submitted {i} reads for processing...", end='\r')
        
        # Submit final batch
        if batch:
            futures.append(executor.submit(process_fastq_batch, batch))
        
        # Collect results
        for future in as_completed(futures):
            lengths, count = future.result()
            all_lengths.extend(lengths)
            total_reads += count
    
    handle.close()
    print(f"\n  Total reads processed: {total_reads}")
    
    # Calculate N50
    read_n50 = calculate_n50(all_lengths)
    
    stats = {
        'total_reads': total_reads,
        'read_n50': read_n50,
        'mean_read_length': np.mean(all_lengths) if all_lengths else 0,
        'median_read_length': np.median(all_lengths) if all_lengths else 0,
        'min_read_length': min(all_lengths) if all_lengths else 0,
        'max_read_length': max(all_lengths) if all_lengths else 0
    }
    
    return stats

def calculate_alignment_identity(read):
    """Calculate alignment identity using standard formula (matches / reference_aligned_length)"""
    if read.is_unmapped:
        return None
    
    # Parse CIGAR to get aligned reference length and operation counts
    ref_aligned_length = 0
    query_aligned_length = 0
    insertions = 0
    deletions = 0
    matches = 0
    mismatches = 0
    
    # First, calculate reference aligned length (M/=/X/D operations)
    for op, length in read.cigartuples:
        if op in [0, 7, 8]:  # M, =, X (alignment match/mismatch)
            ref_aligned_length += length
            query_aligned_length += length
            if op == 7:  # = (match)
                matches += length
            elif op == 8:  # X (mismatch)
                mismatches += length
            # op == 0 (M) will be handled below with NM/MD tags
        elif op == 1:  # I (insertion)
            insertions += length
            query_aligned_length += length
        elif op == 2:  # D (deletion)
            deletions += length
            ref_aligned_length += length
    
    # Calculate matches and mismatches from tags
    if read.has_tag('NM'):
        # NM tag = edit distance (mismatches + insertions + deletions)
        nm_value = read.get_tag('NM')
        # If we have = and X operations, we already know matches/mismatches
        if matches == 0 and mismatches == 0:
            # We only have M operations, need to calculate
            # mismatches = NM - insertions - deletions
            mismatches = nm_value - insertions - deletions
            matches = ref_aligned_length - deletions - mismatches
    elif read.has_tag('MD'):
        # Parse MD tag to count matches and mismatches
        # MD describes mismatches and deletions in reference
        md_string = read.get_tag('MD')
        matches_from_md = 0
        current_num = ''
        
        for i, char in enumerate(md_string):
            if char.isdigit():
                current_num += char
            else:
                if current_num:
                    matches_from_md += int(current_num)
                    current_num = ''
                if char == '^':
                    # Deletion - skip the deleted bases
                    j = i + 1
                    while j < len(md_string) and md_string[j] not in '0123456789^':
                        j += 1
                # Single character = mismatch (already counted in ref_aligned_length)
        
        if current_num:
            matches_from_md += int(current_num)
        
        if matches == 0:  # Only use MD if we don't have =/X operations
            matches = matches_from_md
            mismatches = ref_aligned_length - deletions - matches
    else:
        # No tags available, can't accurately calculate identity
        # Assume all M operations are matches (optimistic)
        if matches == 0 and mismatches == 0:
            matches = ref_aligned_length - deletions
            mismatches = 0
    
    # Standard identity calculation: matches / reference_aligned_length
    if ref_aligned_length > 0:
        identity = matches / ref_aligned_length
        
        # Calculate indel rate (relative to reference length, standard method)
        indel_rate = (insertions + deletions) / ref_aligned_length
        
        return identity, indel_rate, insertions, deletions, ref_aligned_length
    
    return None, None, 0, 0, 0

def process_bam_chunk(args):
    """Process a chunk of BAM file defined by region"""
    bam_file, region, reference_file = args
    
    bamfile = pysam.AlignmentFile(bam_file, "rb")
    
    # Initialize local counters
    local_stats = {
        'total_reads': 0,
        'primary_aligned_reads': 0,
        'identities': [],
        'indel_rates': [],
        'aligned_lengths': [],
        'total_insertions': 0,
        'total_deletions': 0,
        'total_aligned_bases': 0
    }
    
    # Process reads in this region
    try:
        if region:
            iterator = bamfile.fetch(region=region)
        else:
            iterator = bamfile.fetch(until_eof=True)
    except:
        # If fetch fails, try to read all
        iterator = bamfile
    
    for read in iterator:
        local_stats['total_reads'] += 1
        
        # Skip secondary and supplementary alignments
        if read.is_secondary or read.is_supplementary:
            continue
        
        # Count primary alignments
        if not read.is_unmapped:
            local_stats['primary_aligned_reads'] += 1
            
            # Calculate identity and indel rates
            result = calculate_alignment_identity(read)
            if result[0] is not None:
                identity, indel_rate, ins, dels, aligned_len = result
                local_stats['identities'].append(identity)
                local_stats['indel_rates'].append(indel_rate)
                local_stats['aligned_lengths'].append(aligned_len)
                local_stats['total_insertions'] += ins
                local_stats['total_deletions'] += dels
                local_stats['total_aligned_bases'] += aligned_len
    
    bamfile.close()
    return local_stats

def process_misclass_chunk(args):
    """Process a chunk for base misclassification"""
    bam_file, reference_file, region, max_reads = args
    
    ref_fasta = pysam.FastaFile(reference_file)
    bamfile = pysam.AlignmentFile(bam_file, "rb")
    
    # Initialize confusion matrix (read_base -> reference_base)
    bases = ['A', 'C', 'G', 'T']
    confusion_matrix = defaultdict(lambda: defaultdict(int))
    
    processed = 0
    
    try:
        if region:
            iterator = bamfile.fetch(region=region)
        else:
            iterator = bamfile.fetch(until_eof=True)
    except:
        iterator = bamfile
    
    for read in iterator:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
            
        if processed >= max_reads:
            break
        
        # Get reference sequence
        try:
            ref_seq = ref_fasta.fetch(read.reference_name, read.reference_start, read.reference_end)
        except:
            continue
        
        # Get aligned pairs
        aligned_pairs = read.get_aligned_pairs(with_seq=False)
        
        for read_pos, ref_pos in aligned_pairs:
            if read_pos is not None and ref_pos is not None:
                read_base = read.query_sequence[read_pos].upper()
                ref_base = ref_seq[ref_pos - read.reference_start].upper()
                
                if read_base in bases and ref_base in bases:
                    # Changed: read_base as first key, ref_base as second
                    confusion_matrix[read_base][ref_base] += 1
        
        processed += 1
    
    bamfile.close()
    ref_fasta.close()
    
    return dict(confusion_matrix)

def merge_confusion_matrices(matrices):
    """Merge multiple confusion matrices"""
    bases = ['A', 'C', 'G', 'T']
    merged = defaultdict(lambda: defaultdict(int))
    
    for matrix in matrices:
        for ref_base in matrix:
            for read_base in matrix[ref_base]:
                merged[ref_base][read_base] += matrix[ref_base][read_base]
    
    return dict(merged)

def get_bam_regions(bam_file, num_chunks):
    """Split BAM file into regions for parallel processing"""
    bamfile = pysam.AlignmentFile(bam_file, "rb")
    
    # Get all reference sequences
    all_refs = list(bamfile.references)
    
    # Always process ALL chromosomes
    regions = all_refs
    
    bamfile.close()
    return regions

def read_bam_stats_parallel(bam_file, reference_file=None, num_threads=4):
    """Calculate comprehensive statistics for BAM file using multiple threads"""
    print(f"Processing BAM file with {num_threads} threads: {bam_file}")
    
    # Check if BAM is indexed
    has_index = os.path.exists(bam_file + '.bai') or os.path.exists(bam_file[:-4] + '.bai')
    
    if has_index:
        # Get regions for parallel processing
        regions = get_bam_regions(bam_file, num_threads)
        if not regions:
            regions = [None]  # Process whole file
    else:
        print("  Note: BAM file is not indexed, using single-threaded mode for main processing")
        regions = [None]
    
    # Process BAM in parallel chunks
    pool_size = min(num_threads, len(regions))
    args_list = [(bam_file, region, reference_file) for region in regions]
    
    all_stats = {
        'total_reads': 0,
        'primary_aligned_reads': 0,
        'identities': [],
        'indel_rates': [],
        'aligned_lengths': [],
        'total_insertions': 0,
        'total_deletions': 0,
        'total_aligned_bases': 0
    }
    
    print("Calculating alignment statistics...")
    if pool_size > 1:
        with Pool(pool_size) as pool:
            results = pool.map(process_bam_chunk, args_list)
        
        # Merge results
        for local_stats in results:
            all_stats['total_reads'] += local_stats['total_reads']
            all_stats['primary_aligned_reads'] += local_stats['primary_aligned_reads']
            all_stats['identities'].extend(local_stats['identities'])
            all_stats['indel_rates'].extend(local_stats['indel_rates'])
            all_stats['aligned_lengths'].extend(local_stats['aligned_lengths'])
            all_stats['total_insertions'] += local_stats['total_insertions']
            all_stats['total_deletions'] += local_stats['total_deletions']
            all_stats['total_aligned_bases'] += local_stats['total_aligned_bases']
    else:
        # Single-threaded fallback
        result = process_bam_chunk(args_list[0])
        all_stats = result
    
    print(f"\n  Total reads processed: {all_stats['total_reads']}")
    
    # Calculate statistics
    stats = {
        'total_reads': all_stats['total_reads'],
        'primary_aligned_reads': all_stats['primary_aligned_reads'],
        'proportion_aligned': all_stats['primary_aligned_reads'] / all_stats['total_reads'] if all_stats['total_reads'] > 0 else 0,
        'mean_identity': np.mean(all_stats['identities']) if all_stats['identities'] else 0,
        'median_identity': np.median(all_stats['identities']) if all_stats['identities'] else 0,
        'std_identity': np.std(all_stats['identities']) if all_stats['identities'] else 0,
        'mean_indel_rate': np.mean(all_stats['indel_rates']) if all_stats['indel_rates'] else 0,
        'proportion_insertions': all_stats['total_insertions'] / all_stats['total_aligned_bases'] if all_stats['total_aligned_bases'] > 0 else 0,
        'proportion_deletions': all_stats['total_deletions'] / all_stats['total_aligned_bases'] if all_stats['total_aligned_bases'] > 0 else 0,
        'proportion_indels': (all_stats['total_insertions'] + all_stats['total_deletions']) / all_stats['total_aligned_bases'] if all_stats['total_aligned_bases'] > 0 else 0,
        'aligned_n50': calculate_n50(all_stats['aligned_lengths']),
        'mean_aligned_length': np.mean(all_stats['aligned_lengths']) if all_stats['aligned_lengths'] else 0,
        'median_aligned_length': np.median(all_stats['aligned_lengths']) if all_stats['aligned_lengths'] else 0
    }
    
    # Add base misclassification if reference provided
    if reference_file:
        try:
            print("Calculating base misclassification matrix...")
            
            # Split work for misclassification
            max_reads_per_chunk = 10000 // max(1, pool_size)
            misclass_args = [(bam_file, reference_file, region, max_reads_per_chunk) 
                            for region in regions[:pool_size]]
            
            if pool_size > 1:
                with Pool(pool_size) as pool:
                    confusion_results = pool.map(process_misclass_chunk, misclass_args)
                
                # Merge confusion matrices
                merged_confusion = merge_confusion_matrices(confusion_results)
            else:
                confusion_result = process_misclass_chunk(misclass_args[0])
                merged_confusion = confusion_result
            
            # Calculate proportions (read -> reference)
            bases = ['A', 'C', 'G', 'T']
            for read_base in bases:
                total = sum(merged_confusion.get(read_base, {}).values())
                if total > 0:
                    for ref_base in bases:
                        key = f"{read_base}_to_{ref_base}"
                        count = merged_confusion.get(read_base, {}).get(ref_base, 0)
                        stats[key] = count / total
                else:
                    for ref_base in bases:
                        key = f"{read_base}_to_{ref_base}"
                        stats[key] = 0.0
            
        except Exception as e:
            print(f"Warning: Could not calculate base misclassification: {e}")
            # Add empty classification stats
            for ref_base in ['A', 'C', 'G', 'T']:
                for read_base in ['A', 'C', 'G', 'T']:
                    stats[f"{ref_base}_to_{read_base}"] = 0.0
    
    return stats

def save_stats(stats, output_file, file_type):
    """Save statistics to TSV file"""
    
    # Create DataFrame
    df = pd.DataFrame([stats])
    
    # Add file type column
    df.insert(0, 'file_type', file_type)
    
    # Reorder columns for better readability
    priority_cols = ['file_type']
    
    if file_type == 'BAM':
        priority_cols.extend([
            'total_reads',
            'primary_aligned_reads',
            'proportion_aligned',
            'median_identity',
            'mean_identity',
            'proportion_indels',
            'proportion_insertions',
            'proportion_deletions',
            'aligned_n50',
            'mean_aligned_length',
            'median_aligned_length'
        ])
        
        # Add base classification columns in order
        for ref_base in ['A', 'C', 'G', 'T']:
            for read_base in ['A', 'C', 'G', 'T']:
                col_name = f"{ref_base}_to_{read_base}"
                if col_name in df.columns:
                    priority_cols.append(col_name)
    else:  # FASTQ
        priority_cols.extend([
            'total_reads',
            'read_n50',
            'mean_read_length',
            'median_read_length',
            'min_read_length',
            'max_read_length'
        ])
    
    # Add any remaining columns
    remaining_cols = [col for col in df.columns if col not in priority_cols]
    ordered_cols = priority_cols + remaining_cols
    
    # Filter to only include existing columns
    ordered_cols = [col for col in ordered_cols if col in df.columns]
    df = df[ordered_cols]
    
    # Save to TSV
    df.to_csv(output_file, sep='\t', index=False, float_format='%.6f')
    print(f"\nStatistics saved to: {output_file}")
    
    # Also print summary to console
    print("\n" + "="*50)
    print("SUMMARY STATISTICS")
    print("="*50)
    
    if file_type == 'BAM':
        print(f"Total reads: {stats['total_reads']:,}")
        print(f"Primary aligned reads: {stats['primary_aligned_reads']:,}")
        print(f"Proportion aligned: {stats['proportion_aligned']:.4f}")
        print(f"Median identity: {stats['median_identity']:.4f}")
        print(f"Mean identity: {stats['mean_identity']:.4f}")
        print(f"Proportion indels: {stats['proportion_indels']:.6f}")
        print(f"  - Insertions: {stats['proportion_insertions']:.6f}")
        print(f"  - Deletions: {stats['proportion_deletions']:.6f}")
        print(f"Aligned N50: {stats['aligned_n50']:,} bp")
        
        # Print base misclassification matrix if available
        if 'A_to_A' in stats:
            print("\nBase Classification Matrix (Reference → Read):")
            print("     A      C      G      T")
            for ref_base in ['A', 'C', 'G', 'T']:
                values = [stats[f"{ref_base}_to_{read_base}"] for read_base in ['A', 'C', 'G', 'T']]
                print(f"{ref_base}: {values[0]:.4f} {values[1]:.4f} {values[2]:.4f} {values[3]:.4f}")
    else:  # FASTQ
        print(f"Total reads: {stats['total_reads']:,}")
        print(f"Read N50: {stats['read_n50']:,} bp")
        print(f"Mean read length: {stats['mean_read_length']:.1f} bp")
        print(f"Median read length: {stats['median_read_length']:.1f} bp")
        print(f"Min read length: {stats['min_read_length']:,} bp")
        print(f"Max read length: {stats['max_read_length']:,} bp")

def main():
    parser = argparse.ArgumentParser(description='Calculate sequencing statistics for FASTQ or BAM files (multithreaded)')
    parser.add_argument('input_file', help='Input FASTQ or BAM file')
    parser.add_argument('-o', '--output', required=True, 
                       help='Output TSV file for statistics')
    parser.add_argument('-r', '--reference', default=None,
                       help='Reference FASTA file (required for base misclassification in BAM)')
    parser.add_argument('-n', '--max_reads', type=int, default=100000000,
                       help='Maximum reads for misclassification analysis (default: 10000)')
    parser.add_argument('-t', '--threads', type=int, default=4,
                       help='Number of threads to use (default: 4)')
    
    args = parser.parse_args()
    
    # Limit threads to available CPUs
    args.threads = min(args.threads, cpu_count())
    
    # Determine file type and calculate statistics
    if args.input_file.endswith(('.fastq', '.fq', '.fastq.gz', '.fq.gz')):
        stats = read_fastq_stats_parallel(args.input_file, args.threads)
        file_type = 'FASTQ'
    elif args.input_file.endswith(('.bam', '.sam')):
        stats = read_bam_stats_parallel(args.input_file, args.reference, args.threads)
        file_type = 'BAM'
    else:
        print("Error: File must be FASTQ (.fastq, .fq, .fastq.gz) or BAM/SAM (.bam, .sam)")
        sys.exit(1)
    
    # Save statistics
    save_stats(stats, args.output, file_type)

if __name__ == "__main__":
    main()