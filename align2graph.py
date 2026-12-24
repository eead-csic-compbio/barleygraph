#!/usr/bin/env python3

# Aligns arbitrary DNA sequences to a gmap+PHG pangenome in up to 2 steps:
# i) hierarchically gmap input sequences to included genomes, starting from reference,
# ii) queries PHG haplotypes to obtain precomputed matches in other included genomes
# Returns 1-based reference-based coordinates of matched sequence
# 
# With --kmer-presorting, gmap hierarchically scans genomes sorted by k-mer similarity to each query,
# meaning that the reference genome is not always visited first.
#
# J Sarria, B Contreras-Moreira
# Copyright [2024-26] Estacion Experimental de Aula Dei-CSIC

import argparse
import subprocess
import os
from pathlib import Path
import functools
import sys
import re
import tempfile
import uuid
import time
import yaml
import json
from shutil import which
from version import __version__ , __versiondate__

# %%

# GLOBAL VARIABLES
PADDING_PERCENT_DEFAULT = 0.05
MIN_PADDING_DEFAULT = 1000 # padding when cutting range sequences for alignment with -add_ranges, in bp
#cached funtions
CACHE_SIZE = 100
# --kmer-presorting
KMER_SIZE_DEFAULT = 31       # k-mer size and min MEM length, ropebwt3 mem -l (fixed)
KMER_STEP_DEFAULT = 1        # step between consecutive query k-mers (kmer mode)
KMER_MODE_DEFAULT = 'mem'    # mem: bp covered by MEMs of whole query
KMER_MAX_HITS_DEFAULT = 500  # ropebwt3 mem -p; k-mers with more hits ignored as repetitive
MAX_PATHS_DEFAULT = 5        # gmap -n, max alignments (copies) reported per query and genome
MAXRANGEHITS = MAX_PATHS_DEFAULT # num 2ary alignments for minimap2/gmap for local range alignments

@functools.lru_cache(maxsize=CACHE_SIZE)
def cached_grep(grep_path, key, path):
    """Runs `grep -F key path` (fixed string) and returns the matching lines as a tuple, empty if there is none
    or grep fails. Repeated calls with the same arguments return the cached result."""
    result = subprocess.run(f"{grep_path} -F {key} {path}", shell=True, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return tuple(result.stdout.splitlines())

# this could be replaced with appropriate functions in https://pyranges1.readthedocs.io
@functools.lru_cache(maxsize=CACHE_SIZE)
def cached_bedtools_intersect(command, interval):
    """Runs a `bedtools intersect ... -b stdin` command with interval (chrom<TAB>start<TAB>end) as
    input and returns the output lines as a tuple. Repeated calls with the same command and
    interval return the cached result. Raises CalledProcessError if bedtools fails."""
    result = subprocess.run(command, shell=True, check=True, text=True, input=interval,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return tuple(result.stdout.splitlines())

def parse_fasta_file(fasta, verbose=False):
    """Takes a FASTA filename and parses sequence names before 1st space.
    Returns: i) list of sequence names in input order, 
    ii) dictionary with sequence names as keys and sequences (without whitespace) as values"""

    if verbose == True:
        print("# INFO(parse_fasta_file) parsing FASTA file:", fasta)

    names = []
    lines = {}  # lines of each sequence, joined once at the end
    name = ''

    try:
        with open(fasta) as file:
            for line in file:
                if line.startswith('>'):
                    seq_name_match = re.search(r"^>(\S+)", line)
                    if seq_name_match:
                        name = seq_name_match.group(1)
                        names.append(name)
                        lines.setdefault(name, [])
                    else:
                        print("# ERROR(parse_fasta_file): cannot parse header:", line.strip())
                else:
                    lines.setdefault(name, []).append(line.strip())
    except OSError as error:
        print("# ERROR(parse_fasta_file): cannot open/read file:", fasta, error)
        return [],{}

    sequences = {n: ''.join(l) for n, l in lines.items()}
    return names, sequences


# %%
def check_gmap_version(gmap_path):
    """Returns version of GMAP binary/executable."""

    version_exe = '?'
    command = f"{gmap_path} --version"
    try:
        result = subprocess.run(command,
                                shell=True,text=True,
                                stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL)

        #Part of GMAP package, version 2024-11-20
        data = result.stdout.splitlines()
        version_exe = data[2].split()[5]

    except subprocess.CalledProcessError as e:
        print(f'# ERROR(check_gmap_version): {e.cmd} failed: {e.stderr}')

    return version_exe

# %%
def write_temp_fasta_file(names, seqs, prefix_string="temp",
                     temp_path="/tmp/", suffix_string=".fna",
                     verbose=False):
    """Takes up to 5 strings + 1 Boolean: 
    i) list if sequence names, ii) dictionary of sequences, 
    iii) temp prefix, iv) temp path, v) temp suffix/extension, 
    vi) verbose
    Creates a temporary FASTA file with passed sequences.
    Returns path to created temp file."""
   
    with tempfile.NamedTemporaryFile(prefix=prefix_string,suffix=suffix_string,
                                     dir=temp_path,delete=False) as temp:
        for name in names:
            temp.write(b">" + name.encode() + b"\n" + seqs[name].encode() + b"\n") 
        temp.close()

    file_path = Path(temp.name)
    if file_path.exists() and file_path.stat().st_size > 0:
        if verbose == True:
            print(f"# INFO(get_temp_fasta_file) created {temp.name}")
        return temp.name
    else:
        print("# ERROR(get_temp_fasta_file): cannot write temp file")
        return ''

# %%
def valid_matches(gff_file, genome_name, query_sequences, min_identity, min_coverage, verbose=False):
    """Checks if GMAP-output GFF3 contains gene & mRNA features with required identity and coverage.
    Assumes 1st match is best, but counts all matches satisfying identity and coverage.
    Returns dictionary of lists with sequence names as 1ary key and the following 2ary keys:
    i) genome (string),
    ii) sequences (dictionary),
    iii) ident (float), 
    iv) cover (float), 
    v) chrom (string),
    vi) start (int),
    vii) end (int),
    viii) strand (string)"""

    matches = {}
    pattern1 = r'coverage=([^;]+);identity=([^;]+)'
    pattern2 = r'identity=([^;]+);coverage=([^;]+)'
    pattern3 = r'Name=([^;]+)'

    if not os.path.isfile(gff_file):
        print(f"# ERROR(valid_matches): file {gff_file} does not exist")
        return matches
    
    else:
        with open (gff_file) as f:
            for line in f:
                if not line.startswith('#'):
                             
                    fields = line.split("\t")
                    
                    if fields[2] == "mRNA":
                    #gmap-2024-11-20
                    #ID=query.mrna1;Name=name;Parent=genome.path1;Dir=na;coverage=100.0;identity=98.9;
                    #gmap-2013-08-31
                    #ID=m84096...mrna1;Name=m84096..;Parent=m84096...path1;coverage=38.1;identity=99.3

                        match1 = re.search(pattern1, fields[-1])
                        if match1:
                            coverage = float(match1.group(1))
                            identity = float(match1.group(2))

                        else: # try other order
                            match2 = re.search(pattern2, fields[-1])
                            if match2: 
                                identity = float(match2.group(1))
                                coverage = float(match2.group(2)) 
                            else:
                                coverage = -1.0
                                identity = -1.0
                                if verbose == True: 
                                    print(f"# ERROR(valid_matches): cannot parse coverage/identity: {fields[-1]}")                               

                        if identity >=0 and identity >= min_identity and coverage >= min_coverage:
                            
                            match3 = re.search(pattern3, fields[-1])
                            if match3:
                                seqname = match3.group(1)
                                if seqname not in matches:
                                    matches[seqname] = []
                                    
                                matches[seqname].append({
                                    'query':seqname,
                                    'genome':genome_name,
                                    'sequence':query_sequences.get(seqname, ''),
                                    'ident':identity,
                                    'cover':coverage,
                                    'chrom':fields[0],
                                    'start':int(fields[3]),
                                    'end':int(fields[4]),
                                    'strand':fields[6]
                                })
                                if verbose == True:                    
                                    print("#",line)
                                               
    return matches


# %%
def get_rank(range_str, ranked_genomes):
    """
    Helper function to determine the rank of a range string based on a sorted genome list.
    range_str format is typically: chr2H@GDB_136:452737005-452738007(+)
    """
    if not ranked_genomes:
        return 0

    # extract genome: GDB_136
    match = re.search(r"@([^:]+):", range_str)
    if match:
        genome = match.group(1)
        try:
            return ranked_genomes.index(genome)
        except ValueError:
            return 99999    # Send it to the end if genome not found in the ranked list
    return 99999


def parse_graph_range_string(range_str):
    match = re.search(r"^(\S+)@(\S+):(\d+)-(\d+)\(([+-])\)$", range_str)
    if not match:
        return None
    return {
        'chrom': match.group(1),
        'genome': match.group(2),
        'start': int(match.group(3)),
        'end': int(match.group(4)),
        'strand': match.group(5)
    }


def merge_wider_range(range_a, range_b):
    parsed_a = parse_graph_range_string(range_a)
    parsed_b = parse_graph_range_string(range_b)
    if not parsed_a or not parsed_b:
        return range_a

    if (parsed_a['chrom'] == parsed_b['chrom'] and
        parsed_a['genome'] == parsed_b['genome'] and
        parsed_a['strand'] == parsed_b['strand']):

        wider_start = min(parsed_a['start'], parsed_b['start'])
        wider_end = max(parsed_a['end'], parsed_b['end'])
        return f"{parsed_a['chrom']}@{parsed_a['genome']}:{wider_start}-{wider_end}({parsed_a['strand']})"

    len_a = parsed_a['end'] - parsed_a['start']
    len_b = parsed_b['end'] - parsed_b['start']
    return range_a if len_a >= len_b else range_b


# %%
def align_sequence_to_ranges(agc_path, agc_db_path, gmap_path, 
                             sequence, agc_ranges, ranked_genomes=None, 
                             aligner_tool='gmap', minimap_path='minimap2', 
                             min_identity=0.0,
                             temp_path='/tmp/',
                             verbose=False):
    """
    Calls agc to cut genome fragments corresponding to list of ranges in appropriate agc format.
    Then aligns input sequence to these ranges using either GMAP (pairwise) or Minimap2 (splice).
    If aligner_tool is GMAP and min_identity > 0, ranges below this identity are filtered out.
    Returns 
    i) alignment-corrected ranges in CSV string.
    ii) list with range strings
    iii) list with range sequences
    """

    aligned_ranges  = []
    range_seqnames  = []
    range_sequences = {}
    name = ''

    if verbose:
        print(f"# INFO(align_sequence_to_ranges): agc_ranges: {agc_ranges} using {aligner_tool}")

    # --- Step 1: Cut sequences from AGC database and save in temp file ---
    # agc is called on chunks of ranges: repetitive queries can overlap thousands of ranges and a
    # single command would exceed the OS limit for one argument (Errno 7, Argument list too long)
    agc_chunk = 500
    try:
        agc_stdout = ''
        for c in range(0, len(agc_ranges), agc_chunk):
            command = f"{agc_path} getctg -p {agc_db_path} {' '.join(agc_ranges[c:c + agc_chunk])}"
            result = subprocess.run(command,
                                    shell=True, check=True, text=True,
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.DEVNULL)
            agc_stdout += result.stdout

        range_lines = {}
        for line in agc_stdout.splitlines():
            if line.startswith('>'):
                name = line.replace('>','')
                name = name.replace(' ','_')
                range_seqnames.append(name)
                range_lines[name] = []
            else:
                range_lines[name].append(line)
        range_sequences = {n: ''.join(l) for n, l in range_lines.items()}

    except subprocess.CalledProcessError as e:
        print(f'# ERROR(align_sequence_to_ranges): agc failed ({command}), return unchecked ranges')
        return ";".join(agc_ranges)

    def keep_non_overlapping_ranges(range_results):
        """Keep only non-overlapping ranges while preserving the original order.
        Overlap is checked only within the same chromosome and genome, and when two intervals overlap the first one is kept.
        This avoids redundant nearby hits in `graph_ranges` after re-alignment."""

        kept = []
        kept_parsed = []

        for range_result in range_results:
            parsed = parse_graph_range_string(range_result)
            if not parsed:
                continue

            overlaps = False
            for kp in kept_parsed:
                if parsed['chrom'] != kp['chrom']:
                    continue
                if parsed['genome'] != kp['genome']:
                    continue

                # overlap if intervals intersect
                if not (parsed['end'] < kp['start'] or parsed['start'] > kp['end']):
                    overlaps = True
                    break

            if not overlaps:
                kept.append(range_result)
                kept_parsed.append(parsed)

        return kept

    def align_single_range_minimap(seqname, query_temp_file_name):
        ref_temp_file_name = write_temp_fasta_file([seqname], {seqname:range_sequences[seqname]},
                                                   temp_path=temp_path)
        range_results = []
        seen_ranges = set()

        command = [minimap_path, "-ax", "splice", "-N", str(MAXRANGEHITS), ref_temp_file_name, query_temp_file_name]
        try:
            result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=True)

            if verbose:
                print(f"# INFO(align_sequence_to_ranges): minimap2 finished for {seqname}")

            for line in result.stdout.splitlines():
                if line.startswith("@"):
                    continue

                cols = line.split("\t")
                if len(cols) < 6:
                    continue

                flag = int(cols[1])
                if flag & 4:
                    continue

                pos = int(cols[3])
                cigar = cols[5]

                aligned_bases = 0
                for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                    if op in "MIDX=":
                        aligned_bases += int(length)

                minimap_identity = None
                nm_tag = None
                for field in cols[11:]:
                    if field.startswith("NM:i:"):
                        try:
                            nm_tag = int(field.split(":")[-1])
                        except ValueError:
                            nm_tag = None
                        break

                if aligned_bases > 0 and nm_tag is not None:
                    minimap_identity = (1.0 - (nm_tag / aligned_bases)) * 100.0

                if minimap_identity is None and min_identity > 0:
                    if verbose:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, cannot parse minimap identity and min_identity={min_identity}")
                    continue

                if minimap_identity is not None and minimap_identity < min_identity:
                    if verbose:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, minimap identity {minimap_identity:.2f} < min_identity {min_identity}")
                    continue

                ref_len = 0
                for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                    if op in "MDN=X":
                        ref_len += int(length)

                rangematch = re.search(r"(chr\d[a-zA-Z])_sampleName=([^:]+):(\d+)-(\d+)", seqname)
                if rangematch:
                    contig = rangematch.group(1)
                    genome = rangematch.group(2)
                    chunk_start = int(rangematch.group(3))

                    final_start = chunk_start + pos
                    final_end = final_start + ref_len - 1
                    strand = '-' if (flag & 16) else '+'
                    range_result = f'{contig}@{genome}:{final_start}-{final_end}({strand})'
                    if range_result not in seen_ranges:
                        seen_ranges.add(range_result)
                        range_results.append(range_result)

            raw_hits = len(range_results)
            range_results = keep_non_overlapping_ranges(range_results)
            if verbose:
                print(f"# INFO(align_sequence_to_ranges): {seqname} minimap kept {len(range_results)} non-overlapping hit(s) in this range (raw={raw_hits})")

        except subprocess.CalledProcessError:
            print(f'# ERROR(align_sequence_to_ranges): minimap2 failed')

        finally:
            os.remove(ref_temp_file_name)

        return range_results

    def align_single_range_gmap(seqname):
        range_results = []
        seen_ranges = set()
        range_start = 0
        range_end = 0
        range_strand = '+'

        temp_file_name = write_temp_fasta_file([seqname,'query'],
                                               {seqname:range_sequences[seqname], 
                                                'query':sequence},
                                               temp_path=temp_path)

        # empty range sequences are skipped before this call (see Step 2 loop): gmap -2 aborts on them
        # Avoid storaging GMAP error logs that eventually are big in size...
        command = f"cat {temp_file_name} | {gmap_path} -t 1 -n {MAXRANGEHITS} -2"
        try:
            result = subprocess.run(command,
                                    shell=True, check=False, text=True,
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE)

            if result.returncode != 0:
                if verbose:
                    stderr_txt = (result.stderr or '').strip()
                    if stderr_txt:
                        print(f"# WARN(align_sequence_to_ranges): gmap pairwise exited {result.returncode} for {seqname}: {stderr_txt}")
                    else:
                        print(f"# WARN(align_sequence_to_ranges): gmap pairwise exited {result.returncode} for {seqname} (no stderr)")
                return []

            if verbose == True:
                print(f"# INFO(align_sequence_to_ranges): gmap result for {seqname}:\n{result.stdout}")

            paths = re.search(r"Paths \([123456789]+", result.stdout)
            if paths:
                gmap_identity = None
                identity_match = re.search(r"Percent identity:\s*([\d.]+)", result.stdout)
                if not identity_match:
                    identity_match = re.search(r"Identity:\s*([\d.]+)%", result.stdout)
                if identity_match:
                    gmap_identity = float(identity_match.group(1))

                if gmap_identity is None and min_identity > 0:
                    if verbose == True:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, cannot parse GMAP identity and min_identity={min_identity}")
                    return []

                if gmap_identity is not None and gmap_identity < min_identity:
                    if verbose == True:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, identity {gmap_identity:.2f} < min_identity {min_identity}")
                    return []

                rangematch = re.search(r"(chr\d[a-zA-Z])_sampleName=([^:]+):(\d+)-(\d+)", seqname)
                if rangematch:
                    range_prefix = f'{rangematch.group(1)}@{rangematch.group(2)}'
                    range_start = int(rangematch.group(3))
                    range_end = int(rangematch.group(4))
                else:
                    return []

                pos_matches = re.findall(r"Genomic pos: ([\d,]+)..([\d,]+) \(([+-])", result.stdout)
                for pos_match in pos_matches:
                    gmap_start = int(pos_match[0].replace(',',''))
                    gmap_end = int(pos_match[1].replace(',',''))
                    gmap_strand = pos_match[2]
                    range_strand = '+'
                    if gmap_strand == '-':
                        range_strand = '-'
                        gmap_start, gmap_end = gmap_end, gmap_start

                    final_start = range_start + gmap_start
                    final_end = final_start + (gmap_end - gmap_start)
                    range_result = f'{range_prefix}:{final_start}-{final_end}({range_strand})'
                    if range_result not in seen_ranges:
                        seen_ranges.add(range_result)
                        range_results.append(range_result)

                raw_hits = len(range_results)
                range_results = keep_non_overlapping_ranges(range_results)
                if verbose:
                    print(f"# INFO(align_sequence_to_ranges): {seqname} gmap kept {len(range_results)} non-overlapping hit(s) in this range (raw={raw_hits})")
                return range_results

            if verbose == True:
                print(f"# INFO(align_sequence_to_ranges): no valid alignment for {seqname}")

        except Exception as e:
            print(f'# ERROR(align_sequence_to_ranges): gmap pairwise exception for {seqname}: {e}')

        finally:
            os.remove(temp_file_name)

        return []

    def reverse_complement(seq):
            complement = str.maketrans('ACGTacgt', 'TGCAtgca')
            return seq.translate(complement)[::-1]  

    # --- Step 2: Align using selected tool ---
    if aligner_tool in ('minimap', 'both'):
        query_temp_file_name = write_temp_fasta_file(['query'], {'query':sequence}, temp_path=temp_path)
    else:
        query_temp_file_name = ''

    for seqname in range_seqnames:
        minimap_ranges = []
        gmap_ranges = []

        # agc returns an empty sequence when the range starts past the end of the contig, which
        # happens when a genome's .h.bed has blocks beyond its assembly dimensions, near chr  ends). 
        # Avoid storaging GMAP error logs that eventually are big in size...
        if not range_sequences[seqname]:
            if verbose:
                print(f"# WARN(align_sequence_to_ranges): empty agc sequence for {seqname}, range beyond contig end, skipped")
            continue

        if aligner_tool in ('minimap', 'both'):
            minimap_ranges = align_single_range_minimap(seqname, query_temp_file_name)

        if aligner_tool in ('gmap', 'both'):
            gmap_ranges = align_single_range_gmap(seqname)

        if aligner_tool == 'both':
            # If both tools produced at most one hit, keep old behavior: merge to wider range
            if len(gmap_ranges) <= 1 and len(minimap_ranges) <= 1:
                if gmap_ranges and minimap_ranges:
                    aligned_ranges.append(merge_wider_range(gmap_ranges[0], minimap_ranges[0]))
                elif gmap_ranges:
                    aligned_ranges.extend(gmap_ranges)
                elif minimap_ranges:
                    aligned_ranges.extend(minimap_ranges)
            # If any tool produced multiple hits, keep only tool with higher number of hits
            elif len(gmap_ranges) >= len(minimap_ranges):
                if verbose:
                    print(f"# INFO(align_sequence_to_ranges): {seqname} multi-hit decision in BOTH mode -> keep GMAP ({len(gmap_ranges)} hits) over minimap ({len(minimap_ranges)} hits)")
                aligned_ranges.extend(gmap_ranges)
            else:
                if verbose:
                    print(f"# INFO(align_sequence_to_ranges): {seqname} multi-hit decision in BOTH mode -> keep minimap ({len(minimap_ranges)} hits) over GMAP ({len(gmap_ranges)} hits)")
                aligned_ranges.extend(minimap_ranges)
        elif aligner_tool == 'gmap':
            if gmap_ranges:
                aligned_ranges.extend(gmap_ranges)
        else:
            if minimap_ranges:
                aligned_ranges.extend(minimap_ranges)

    if query_temp_file_name:
        os.remove(query_temp_file_name)

    # Sort aligned ranges using the global get_rank function
    if ranked_genomes:
        aligned_ranges.sort(key=lambda x: get_rank(x, ranked_genomes))


    # --- Step 3: cut sequence of aligned ranges and reverse if neg strand ---
    ranges = []
    range_seqs = {}
    for r in aligned_ranges:
        parsed = parse_graph_range_string(r)
        if not parsed:
            continue
    
        command = f"{agc_path} getctg -p {agc_db_path} {parsed['chrom']}@{parsed['genome']}:{parsed['start']}-{parsed['end']}"
        try:
            result = subprocess.run(command,
                                    shell=True, check=True, text=True, 
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.DEVNULL)
    
            seq_lines = []
            for line in result.stdout.splitlines():
                if not line.startswith('>'):
                    seq_lines.append(line.strip())
            seq_str = ''.join(seq_lines)
    
            if parsed['strand'] == '-':
                seq_str = reverse_complement(seq_str)
    
            range_seqs[r] = seq_str
            ranges.append(r)
    
        except subprocess.CalledProcessError as e:
            print(f'# ERROR(align_sequence_to_ranges): agc failed for {range}, skipping this range')
    
    return ";".join(aligned_ranges), ranges, range_seqs


# %%
def filter_nested_agc_ranges(agc_ranges):
    """Filter out AGC ranges that are nested inside other ranges for the same genome.
    Keeps only non-nested (containing) ranges to avoid redundant overlapping alignments.
    Args: list of agc_range strings like 'chr4H@Du_Li_Huang:605310496-605441755'
    Returns: filtered list with only non-nested ranges
    """
    if len(agc_ranges) <= 1:
        return agc_ranges
    
    # Parse AGC ranges by genome
    ranges_by_genome = {}
    for agc_range in agc_ranges:
        try:
            # Format: chr_locus@genome:start-end
            parts = agc_range.split('@')
            if len(parts) != 2:
                continue
            genome = parts[1].split(':')[0]
            coords = parts[1].split(':')[1]
            start, end = map(int, coords.split('-'))
            
            if genome not in ranges_by_genome:
                ranges_by_genome[genome] = []
            ranges_by_genome[genome].append((start, end, agc_range))
        except (ValueError, IndexError):
            # If parsing fails, keep the range as-is
            pass
    
    # Filter nested ranges within each genome
    filtered = []
    for genome, ranges in ranges_by_genome.items():
        non_nested = []
        for i, (start_i, end_i, range_i) in enumerate(ranges):
            is_nested = False
            for j, (start_j, end_j, _) in enumerate(ranges):
                if i != j:
                    # Check if range i is nested inside range j
                    if start_i >= start_j and end_i <= end_j:
                        is_nested = True
                        break
            if not is_nested:
                non_nested.append(range_i)
        filtered.extend(non_nested)
    
    return filtered if filtered else agc_ranges


def hapID_genomes(hapIDranges_lines, genomes):
    """Takes lines of hapIDranges (ref_chr, ref_start, ref_end, then one <hapID> or . per genome).
    Returns dictionary with hapIDs as keys and sets of genomes carrying them as values."""
    keys = {}
    for line in hapIDranges_lines:
        feature = line.rstrip('\n').split("\t")
        for c in range(0, len(genomes)):
            k = feature[c+3]
            if k != ".":
                keys.setdefault(k[1:-1], set()).add(genomes[c])  # remove <>

    return keys


def padded_agc_ranges(keys, bed_folder_path, grep_path='grep', min_padding=MIN_PADDING_DEFAULT, query=''):
    """Takes dictionary of hapIDs and genomes (see hapID_genomes) and looks up the blocks of each
    hapID in <genome>.h.bed. Blocks are padded (PADDING_PERCENT_DEFAULT, min min_padding bp)
    so that queries longer than short blocks (e.g. UTRs) are not clipped at block ends.
    Returns sorted list of non-nested agc ranges like chr4H@Du_Li_Huang:605310496-605441755."""
    agc_ranges = set()
    unplaced = set()
    for k in keys:
        for genome in keys[k]:
            for b in cached_grep(grep_path, k, f"{bed_folder_path}/{genome}.h.bed"):
                bed_data = b.split("\t")
                if len(bed_data) > 4 and not re.match(r"chr\d", bed_data[0]):   # skip scaffolds, only chrX blocks (avoid errors in Pan76)
                    unplaced.add(f'{genome} ({bed_data[0]}:{bed_data[1]}-{bed_data[2]})')
                elif len(bed_data) > 4:
                    bstart = int(bed_data[1])
                    bend = int(bed_data[2])
                    padding = max(int((bend - bstart) * PADDING_PERCENT_DEFAULT), min_padding)
                    agc_ranges.add(f'{bed_data[0]}@{genome}:{max(0, bstart - padding)}-{bend + padding}')
    
    if unplaced:
        print(f"# WARN(padded_agc_ranges): {query} overlaps a graph range with haplotypes outside chromosomes (unplaced contigs), "
              f"not aligned nor reported in graph_ranges: {', '.join(sorted(unplaced))}. "
              f"These genomes might still have the sequence, please check manually. (--force_ranges or --single_genome does not work with unplaced contigs, so would not fix it).")

    return filter_nested_agc_ranges(sorted(agc_ranges))


def get_overlap_ranges(gmap_match, hapIDranges, genomes, bed_folder_path, reference_name,
                       coverage=0.75, mult_mappings='No',
                       aligner_tool='gmap',
                       bedtools_path='bedtools', grep_path='grep',
                       agc_path='agc', agc_db_path='',
                       gmap_path='gmap', minimap_path='minimap',
                       ranked_genomes=None,
                       min_identity=0.0,
                       fasta_prefix='',
                       temp_path='/tmp/',
                       verbose=False,
                       min_padding=MIN_PADDING_DEFAULT):
    """Retrieves PHG keys for ranges overlapping gmap match, in the reference (hapIDranges) or in
    other pangenome assembly (<genome>.h.bed, sorted ranges extracted from PHG .h.vcf.gz files).
    Passed coverage is used to intersect ranges and match. Overlap does not consider strandness.
    With aligner_tool (--add_ranges), or when the match overlaps several ranges, the query is
    aligned to the haplotypes of each overlapping range (agc + gmap/minimap2) and the range with
    most aligned hits (or widest if tied) is chosen.
    Returns: string with matched coords in TSV format.
    Column order in TSV: ref_chr, ref_start, ref_end, ref_strand (. if absent in ref), 
    match_genome, match_chr, match_start, match_end, match_strand, 
    match_identity,match_coverage,other_matches (Yes/No),graph_ranges.
    Note: when fasta_prefix is not empty the last item in graph_ranges is a temporary FASTA path with range sequences."""

    chrom = gmap_match['chrom']
    genome = gmap_match['genome']
    start = gmap_match['start']
    end = gmap_match['end']
    strand = gmap_match['strand']
    ident = gmap_match['ident']
    cover = gmap_match['cover']

    is_reference = (genome == reference_name)
    bed_folder_path = bed_folder_path.rstrip('/')
    bedfile = hapIDranges if is_reference else f"{bed_folder_path}/{genome}.h.bed"

    if verbose == True:
        print(f"# Checking match for {chrom}:{start}-{end} at {bedfile}")

    no_ref_tsv = f'.\t.\t.\t.\t{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t'
    match_tsv = ''
    best_match = ''
    best_num_ranges = 0
    best_ref_coords = None
    best_range_width = 0

    # bedtools intersect to find overlapping ranges, no strand check, assume input coords are
    # sorted to avoid getBin errors with chroms > 512MB, see https://bedtools.readthedocs.io/en/latest
    # and https://github.com/arq5x/bedtools2/issues/679. Lines of a .h.bed look like this:
    # chr1H	975076	975705	+	3e9613a95...	HOR_13942	chr1H	76744	77373	35451ad1b6...
    command = f"{bedtools_path} intersect -a {bedfile} -b stdin -nonamecheck -e -F {coverage} -f {coverage} -sorted"
    match_interval = f'{chrom}\t{start}\t{end}'

    try:
        intersections = cached_bedtools_intersect(command, match_interval)
        if verbose == True:
            print(f"# INFO(get_overlap_ranges): {chr(10).join(intersections)}")

        if len(intersections) == 0:
            return no_ref_tsv + '.'

        elif len(intersections) > 1:
            print(f"# WARN(get_overlap_ranges): several overlaps, checking ranges to pick most accurate reference coords.")

        for intersection_idx, feature_str in enumerate(intersections):
            feature = feature_str.split("\t")
            # reference coords: hapIDranges lines start with them, .h.bed lines have them in cols 7-9
            if is_reference:
                ref_chr, ref_start, ref_end = feature[0], int(feature[1]), int(feature[2])
            else:
                ref_chr, ref_start, ref_end = feature[6], int(feature[7]), int(feature[8])
            range_width = ref_end - ref_start

            # Only evaluate when: (1) add_ranges requested OR (2) multiple intersections to choose between
            if not aligner_tool and len(intersections) == 1:
                best_ref_coords = (ref_chr, ref_start, ref_end)
                break

            # haplotypes of this range in all genomes: the hapIDranges line itself for the reference,
            # the hapIDranges line(s) with the checksum of the .h.bed block otherwise
            if is_reference:
                keys = hapID_genomes([feature_str], genomes)
            else:
                keys = hapID_genomes(cached_grep(grep_path, feature[4], hapIDranges), genomes)

            agc_ranges = padded_agc_ranges(keys, bed_folder_path, grep_path, min_padding,
                                           query=gmap_match.get('query', ''))
            if not agc_ranges:
                continue

            # Always use gmap for evaluation, regardless of add_ranges setting
            aligned_ranges, ranges, range_seqs = align_sequence_to_ranges(agc_path, agc_db_path, gmap_path,
                                                      gmap_match['sequence'], agc_ranges,
                                                      ranked_genomes=ranked_genomes,
                                                      aligner_tool=aligner_tool if aligner_tool else 'gmap',
                                                      minimap_path=minimap_path,
                                                      min_identity=min_identity,
                                                      temp_path=temp_path,
                                                      verbose=verbose)
            
            num_ranges = len([x for x in aligned_ranges.split(';') if x.strip()])

            # check whether same genome is matched more than once & update mult_mappings
            occurr = {}
            genome_matches = re.findall(r"@([^:]+)", aligned_ranges)
            for gname in genome_matches:
                if gname not in occurr:
                    occurr[gname] = 1
                else:    
                    occurr[gname] = occurr[gname] + 1
                    mult_mappings = 'Yes'
                    break
            
            # Pick best: most matches, or wider if tied
            if num_ranges > best_num_ranges or (num_ranges == best_num_ranges and range_width > best_range_width):
                best_num_ranges = num_ranges
                best_match = aligned_ranges
                best_ref_coords = (ref_chr, ref_start, ref_end)
                best_range_width = range_width
                if verbose:
                    print(f"# INFO(get_overlap_ranges): intersection {intersection_idx} has {num_ranges} matched ranges (width={range_width}bp)")

        if best_ref_coords:
            ref_chr, ref_start, ref_end = best_ref_coords
            ref_strand = strand if is_reference else '.'
            match_tsv = (
                f'{ref_chr}\t{ref_start}\t{ref_end}\t{ref_strand}\t'
                f'{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t')

            # Note: temp FASTA path is concatenated to ranges
            if fasta_prefix != '' and ranges and range_seqs:
                multifastafile = write_temp_fasta_file(ranges, range_seqs, 
                                                        fasta_prefix, temp_path)
                best_match = best_match + ";" + multifastafile
                        
        else:
            match_tsv = no_ref_tsv

    except subprocess.CalledProcessError as e:
        print(f'# ERROR(get_overlap_ranges): {e.cmd} failed: {e.stderr} input: {match_interval}')

    # Only return graph ranges if add_ranges was requested
    if is_reference:
        if not best_ref_coords:
            return match_tsv + ('' if match_tsv else '.')
        return match_tsv + (best_match if (best_match and aligner_tool) else '.')
    return match_tsv + (best_match if aligner_tool else '.')


# %%
def sort_genomes_by_range_number(hap_table_file, verbose=False):
    """Sorts the genomes in graph by number of ranges after parsing hap_table_file (max to min). 
    Returns list with genome names (without extension)."""

    # count how many ranges are supported by each genome contributing haplotypes
    hapnum = {}
    with open(hap_table_file) as hap:
        for line in hap:
            cols = line.split("\t")
            for g in cols[1].strip().split(","):
                if not g in hapnum:
                    hapnum[g] = 1
                else:
                    hapnum[g] += 1
    hap.close()
    
    # sort genomes
    if verbose == True:
        print("\n# genomes sorted by number of ranges:")

    pangenome_genomes = []
    for g in sorted(hapnum, key=hapnum.get, reverse=True):
        pangenome_genomes.append(g)
        if verbose == True:
            print(f'# {g} {hapnum[g]}')

    return pangenome_genomes


def genomes_from_graph(hapIDranges_filename):
    """Reads hapIDranges file and returns list of genomes in pangenome graph.
    Assumes that the 1st line starts with # and contains genome names."""

    genomes = []
    with open(hapIDranges_filename) as f:
        for line in f:
            if line.startswith('#'):
                genomes = line.split("\t")
                genomes = genomes[3:]  # skip first 3 columns
                genomes[-1] = genomes[-1].strip()  # remove newline
                break
    f.close()

    return genomes


# %%
def has_graph_overlap(match, reference_name, hapIDranges, hvcf_bed,
                      bedtools_path='bedtools', coverage=0.75):
    """Returns True if match overlaps any graph haplotype range."""

    chrom = match['chrom']
    start = match['start']
    end = match['end']
    genome = match['genome']
    match_interval = f'{chrom}\t{start}\t{end}'

    if genome == reference_name:
        bed_source = hapIDranges
    else:
        bed_source = f"{hvcf_bed}/{genome}.h.bed"

    if not os.path.isfile(bed_source):
        print(f"# WARN(has_graph_overlap): missing {bed_source}, matches in {genome} are out of graph")
        return False

    command = f"{bedtools_path} intersect -a {bed_source} -b stdin -nonamecheck -e -F {coverage} -f {coverage} -sorted"
    try:
        return len(cached_bedtools_intersect(command, match_interval)) > 0
    except subprocess.CalledProcessError as e:
        (f"# WARN(has_graph_overlap): bedtools failed on {bed_source}: {e.stderr.strip()}")
        return False


# %%
def run_gmap_genomes(pangenome_genomes, gmap_path, gmap_db, fasta_filename, 
                         min_identity, min_coverage,
                         cores=4, prefix='temp', path='/tmp/', 
                         genomic=False,
                         reference_name='', hapIDranges='', hvcf_bed='',
                         bedtools_path='bedtools', min_coverage_range=75.0,
                         seq_orders=None, max_paths=MAX_PATHS_DEFAULT, verbose=False):
    """Iteratively gmaps input FASTA file against list of genomes.
    Up to max_paths alignments (gmap -n) are reported per sequence and genome.
    By default all sequences follow the order of pangenome_genomes. With seq_orders (dictionary
    with sequence names as keys and lists of genomes as values, from k-mer presorting) each
    sequence follows its own order: at each step, sequences are grouped by their next genome.
    Returns two dictionaries with sequence names as keys:
    i) lists of GMAP matches (see valid_matches),
    ii) lists of genomes scanned with GMAP for that sequence, in scan order.
    """

    # regexes to parse gmap stderr
    pattern0 = r'Problem with sequence (\S+)'
    pattern1 = r'SIGSEGV'
    pattern2 = r'For big genomes of more than'
    pattern3 = r'This is a large genome of more than'

    # parse sequences and init dictionaries of matches and scanned genomes
    seqnames, sequences = parse_fasta_file(fasta_filename)
    gmap_matches = {seqname: [] for seqname in seqnames}
    searched_genomes = {seqname: [] for seqname in seqnames}
     
    pending_seqnames = set(seqnames)
    if seq_orders is None:
        seq_orders = {seqname: pangenome_genomes for seqname in seqnames}

    # loop over genomes hierarchically, step i uses the i-th genome in the order of each sequence
    for step in range(len(pangenome_genomes)):

        # only gmap sequences that still have no in-graph hit, grouped by genome
        groups = {}
        for seqname in seqnames:
            if seqname in pending_seqnames and step < len(seq_orders[seqname]):
                groups.setdefault(seq_orders[seqname][step], []).append(seqname)

        if len(groups) == 0:
            if verbose == True:
                print(f"# INFO(run_gmap_genomes): all sequences already have at least one in-graph hit\n")
            break

        for genome in sorted(groups, key=pangenome_genomes.index):
            g_seqnames = groups[genome]
            g_sequences = {seqname: sequences[seqname] for seqname in g_seqnames}
            for seqname in g_seqnames:
                searched_genomes[seqname].append(genome)

            if verbose == True:
                print(f"\n# INFO(run_gmap_genomes): gmap {len(g_seqnames)} sequences against {genome}")

            # create temp FASTA file with sequences to gmap        
            g_prefix = uuid.uuid4().hex
            g_fasta_filename = write_temp_fasta_file(g_seqnames, g_sequences, g_prefix, path) 

            g_gff_filename = f"{path}/{genome}.{g_prefix}.gff3"
        
            # try default gmap 
            gmap_command = (
                f"{gmap_path} -D {gmap_db} -d {genome} -t {cores} -n {max_paths} {g_fasta_filename} -f gff3_gene > {g_gff_filename}")
            if genomic == True:
                gmap_command = (
                    f"{gmap_path} --nosplicing -D {gmap_db} -d {genome} -t {cores} -n {max_paths} {g_fasta_filename} -f gff3_gene > {g_gff_filename}") 
            if verbose == True:
                print(f'# {gmap_command}')

            try:
                result = subprocess.run(gmap_command, shell=True, check=True, 
                                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                if verbose == True:
                    print(result.stdout.decode())

            except subprocess.CalledProcessError as e:

                # long reads ie m84096_250523_032626_s1/247992835/ccs might fail unless splicing is disabled,
                # sometimes this warning is never printed, only SIGSEGV occurs
                match0 = re.search(pattern0, e.stderr.decode())
                if match0:
                    print(f"# WARN: {match0.group(0)} ({genome}), consider using --genomic to disable splicing") 
                elif re.search(pattern1, e.stderr.decode()):
                    print(f"# WARN: SIGSEGV detected ({genome}), consider using --genomic to disable splicing")

                else:
                    # regexes to decide whether gmapl is needed (genomes > 4Gbp)
                    match2 = re.search(pattern2, e.stderr.decode())
                    match3 = re.search(pattern3, e.stderr.decode())

                    # try gmapl instead
                    if match2 or match3:
                        if verbose == True:
                            print(f"# Running gmapl for {genome}")

                        gmap_command = (
                            f"{gmap_path}l -D {gmap_db} -d {genome} -t {cores} -n {max_paths} {g_fasta_filename} -f gff3_gene > {g_gff_filename}")
                        if genomic == True:
                            gmap_command = (
                                f"{gmap_path}l --nosplicing -D {gmap_db} -d {genome} -t {cores} -n {max_paths} {g_fasta_filename} -f gff3_gene > {g_gff_filename}")
                    
                        try:
                            result = subprocess.run(gmap_command, shell=True, check=True, 
                                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                            if verbose == True:
                                print(result.stdout.decode())

                        except subprocess.CalledProcessError as e:
                            print(f"\nERROR(run_gmap_genomes): '{e.cmd}' (gmapl) returned non-zero exit status {e.returncode}.")

                    else:
                        print(f"\nERROR(run_gmap_genomes): '{e.cmd}' (gmap) returned non-zero exit status {e.returncode}.")

            genome_matches = valid_matches(g_gff_filename,genome,sequences,min_identity,min_coverage,verbose=verbose)
            for seqname in genome_matches:
                gmap_matches[seqname].extend(genome_matches[seqname])

                # gmap -n reports at most max_paths alignments: reaching it means there may be more copies
                if len(genome_matches[seqname]) >= max_paths:
                    print(f"# WARN(run_gmap_genomes): {seqname} has {len(genome_matches[seqname])} matches in {genome}, "
                          f"the --max_paths limit, more copies may exist: raise --max_paths to report them")

                # stop iterating this sequence only when at least one match overlaps graph ranges
                for match in genome_matches[seqname]:
                    has_overlap = has_graph_overlap(
                        match,
                        reference_name,
                        hapIDranges,
                        hvcf_bed,
                        bedtools_path=bedtools_path,
                        coverage=min_coverage_range/100)
                    if has_overlap:
                        pending_seqnames.discard(seqname)
                        break

            # clean up temp files
            os.remove(g_gff_filename)
            os.remove(g_fasta_filename)

    return gmap_matches, searched_genomes

# %%
# K-MER PRESORTING
def run_ropebwt3(ropebwt3_path, fmd_file, seqnames, sequences, fasta_filename,
                 mode=KMER_MODE_DEFAULT, kmer_size=KMER_SIZE_DEFAULT, kmer_step=KMER_STEP_DEFAULT,
                 max_hits=KMER_MAX_HITS_DEFAULT, cores=4, verbose=False):
    """Looks up queries as exact matches (at least kmer_size bp) in the FMD with ropebwt3 mem,
    memory-mapped (-M), reporting up to max_hits positions per hit. Two possible modes:
    mode kmer) each query is split in overlapping k-mers (size kmer_size, every kmer_step bases)
    by ropebwt3 fa2kmer, piped into mem. Every k-mer is looked up independently, so a genome
    with a few SNPs still shares most k-mers and gets a graded score.
    mode mem) whole queries, only maximal exact matches (MEMs) are reported, so a genome whose
    match is contained in a longer match of another genome gets no hit there. Faster, but
    scores of genomes other than the best ones are less informative.
    Hits with more than max_hits positions are skipped as repetitive.
    Returns two dictionaries with query names as keys:
    i) lists of hits (qstart, qend, [hapIDs]),
    ii) counts: total (k-mers of the query, or MEMs found), no_hit (k-mers without hits,
    including those with N; kmer mode only), repetitive, informative."""

    hits = {seqname: [] for seqname in seqnames}
    stats = {seqname: dict(total=0, no_hit=0, repetitive=0, informative=0) for seqname in seqnames}
    if mode == 'kmer':
        for seqname in seqnames:
            seq_len = len(sequences[seqname])
            n_kmers = max(0, (seq_len - kmer_size) // kmer_step + 1)
            stats[seqname].update(total=n_kmers, no_hit=n_kmers)

    kmer_command = [ropebwt3_path, 'fa2kmer', '-k', str(kmer_size), '-w', str(kmer_step), fasta_filename]
    mem_command = [ropebwt3_path, 'mem', '-M', '-t', str(cores), '-l', str(kmer_size),
                   '-p', str(max_hits), fmd_file, '-' if mode == 'kmer' else fasta_filename]
    if verbose:
        pipe = f"{' '.join(kmer_command)} | " if mode == 'kmer' else ''
        print(f"# INFO(run_ropebwt3): {pipe}{' '.join(mem_command)}")

    t0 = time.time()
    kmer_proc = None
    if mode == 'kmer':
        kmer_proc = subprocess.Popen(kmer_command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    result = subprocess.run(mem_command, stdin=kmer_proc.stdout if kmer_proc else None,
                            check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if kmer_proc:
        kmer_proc.stdout.close()
        if kmer_proc.wait() != 0:
            raise subprocess.CalledProcessError(kmer_proc.returncode, kmer_command)
    if verbose:
        print(f"# INFO(run_ropebwt3): ropebwt3 finished in {time.time() - t0:.1f}s, "
              f"{len(result.stdout.splitlines())} hits")

    # line format: qname qstart qend interval_size n_reported hapID:strand:pos ...
    # in kmer mode qname is seqname:start-end, with the 1-based position of the k-mer in the query
    for line in result.stdout.splitlines():
        cols = line.split('\t')
        if len(cols) < 5:
            continue
        seqname, qstart, qend = cols[0], int(cols[1]), int(cols[2])
        if mode == 'kmer':
            seqname, kmer_range = seqname.rsplit(':', 1)
            qstart = int(kmer_range.split('-')[0]) - 1
            qend = qstart + kmer_size
        if seqname not in stats:
            continue
        if mode == 'kmer':
            stats[seqname]['no_hit'] -= 1
        else:
            stats[seqname]['total'] += 1
        if int(cols[3]) > int(cols[4]) or len(cols) < 6:
            stats[seqname]['repetitive'] += 1
            continue
        hits[seqname].append((qstart, qend, [hit.split(':')[0] for hit in cols[5:]]))
        stats[seqname]['informative'] += 1

    if verbose:
        for seqname in seqnames:
            st = stats[seqname]
            no_hit = f"{st['no_hit']} without hits, " if mode == 'kmer' else ''
            print(f"# INFO(run_ropebwt3): {seqname} {st['total']} {'k-mers' if mode == 'kmer' else 'MEMs'}: "
                  f"{st['informative']} informative, {no_hit}{st['repetitive']} repetitive (>{max_hits} hits)")

    return hits, stats


def hap_ids_to_genomes(hap_table_file, hap_ids, verbose=False):
    """Streams hapIDtable (hapID<TAB>genome1,genome2,...) and returns dictionary
    with the genomes of each passed hapID. Only requested hapIDs are kept in memory."""

    hap2genomes = {}
    with open(hap_table_file) as hap:
        for line in hap:
            cols = line.rstrip('\n').split('\t')
            if len(cols) > 1 and cols[0] in hap_ids:
                hap2genomes[cols[0]] = cols[1].split(',')

    if verbose:
        missing = sorted(set(hap_ids) - set(hap2genomes))
        print(f"# INFO(hap_ids_to_genomes): {len(hap_ids)} hapIDs in k-mer hits, "
              f"{len(hap2genomes)} found in {hap_table_file}, {len(missing)} missing")
        if missing:
            print(f"# INFO(hap_ids_to_genomes): missing hapIDs: {','.join(missing)}")
    return hap2genomes


def covered_bases(intervals):
    """Returns number of bases in the union of half-open intervals [start,end)."""
    total = 0
    cur_start, cur_end = None, None
    for start, end in sorted(intervals):
        if cur_end is None or start > cur_end:
            if cur_end is not None:
                total += cur_end - cur_start
            cur_start, cur_end = start, end
        else:
            cur_end = max(cur_end, end)
    if cur_end is not None:
        total += cur_end - cur_start
    return total


def kmer_profile_genomes(hits, hap2genomes, genomes, mode=KMER_MODE_DEFAULT):
    """Takes list of hits (qstart, qend, [hapIDs]) of a query, k-mers or MEMs.
    Returns dictionary with genome names as keys and scores as values:
    mode kmer: number of query k-mers found in haplotypes of that genome (each k-mer
    counted once per genome, even if it hits several haplotypes or copies);
    mode mem: number of query bases covered by MEMs to haplotypes of that genome.
    Restricted to passed genomes."""

    allowed = set(genomes)
    intervals = {}
    for qstart, qend, hap_ids in hits:
        hit_genomes = set()
        for hap_id in hap_ids:
            for g in hap2genomes.get(hap_id, []):
                if g in allowed:
                    hit_genomes.add(g)
        for g in hit_genomes:
            intervals.setdefault(g, []).append((qstart, qend))

    if mode == 'mem':
        return {g: covered_bases(iv) for g, iv in intervals.items()}
    return {g: len(iv) for g, iv in intervals.items()}


def sort_genomes_by_kmer_profile(profile, base_order, reference_name=''):
    """Sorts genomes by k-mer support (max to min). Ties are broken by base_order
    (genomes sorted by number of ranges), with the reference always first in a tie."""
    rank = {g: i for i, g in enumerate(base_order)}
    return sorted(base_order,
                  key=lambda g: (-profile.get(g, 0), g != reference_name, rank[g]))


def print_kmer_profile(seqname, query_len, hits, stats, hap2genomes, profile, order, base_order,
                       reference_name='', mode=KMER_MODE_DEFAULT):
    """Prints, for verbose output, the k-mer/MEM hits of a query with their haplotypes and genomes,
    and the complete order of genomes with scores (shared k-mers or bp covered by MEMs),
    % of query, base rank and ties."""

    if mode == 'mem':
        denom = query_len
        print(f"\n# INFO(kmer_profile): {seqname} length={query_len} MEMs={stats['total']} "
              f"kept={stats['informative']} repetitive={stats['repetitive']}")
        for qstart, qend, hap_ids in sorted(hits):
            genomes = sorted({g for h in hap_ids for g in hap2genomes.get(h, ['?'])})
            print(f"# INFO(kmer_profile):   MEM [{qstart},{qend}) len={qend - qstart} "
                  f"hits={len(hap_ids)} hapIDs={len(set(hap_ids))} genomes={','.join(genomes)}")
        score_label = 'bp covered by MEMs, % query'
    else:
        denom = stats['total']
        print(f"\n# INFO(kmer_profile): {seqname} length={query_len} k-mers={stats['total']} "
              f"informative={stats['informative']} no_hit={stats['no_hit']} "
              f"repetitive={stats['repetitive']}")
        score_label = 'shared k-mers, % query k-mers'

    hap_scores = {}
    for qstart, qend, hap_ids in hits:
        for h in set(hap_ids):
            hap_scores.setdefault(h, []).append((qstart, qend))
    hap_scores = {h: covered_bases(iv) if mode == 'mem' else len(iv) for h, iv in hap_scores.items()}
    print(f"# INFO(kmer_profile): {seqname} {len(hap_scores)} hapIDs hit "
          f"(hapID, {score_label}, genomes):")
    for h, n in sorted(hap_scores.items(), key=lambda x: (-x[1], x[0])):
        pct = 100.0 * n / denom if denom else 0.0
        print(f"# INFO(kmer_profile):   {h}\t{n}\t{pct:.1f}%\t"
              f"{','.join(sorted(hap2genomes.get(h, ['?'])))}")

    base_rank = {g: i + 1 for i, g in enumerate(base_order)}

    print(f"# INFO(kmer_profile): {seqname} genome order "
          f"(rank, genome, {score_label}, rank by ranges):")
    for i, g in enumerate(order, 1):
        n = profile.get(g, 0)
        pct = 100.0 * n / denom if denom else 0.0
        ref = ' (reference)' if g == reference_name else ''
        print(f"# INFO(kmer_profile):   {i:3d} {g}{ref}\t{n}\t{pct:.1f}%\t"
              f"{base_rank[g]}")


def kmer_presort_genomes(pangenome_genomes, kmer_settings, fasta_filename,
                         cores=4, reference_name='', verbose=False):
    """Sorts genomes for each query by k-mer similarity to graph haplotypes (k-mer pre-sorting),
    to be passed to run_gmap_genomes as seq_orders.
    Returns dictionary with sequence names as keys and lists of genomes as values,
    or None if ropebwt3 fails, so that the default genome order is used."""

    seqnames, sequences = parse_fasta_file(fasta_filename)

    # k-mer profile of each query against graph haplotypes
    mode = kmer_settings.get('mode', KMER_MODE_DEFAULT)
    t0 = time.time()
    try:
        kmers, kstats = run_ropebwt3(kmer_settings['ropebwt3'], kmer_settings['fmd'],
                                     seqnames, sequences, fasta_filename, mode=mode,
                                     kmer_size=kmer_settings['kmer_size'],
                                     kmer_step=kmer_settings['kmer_step'],
                                     max_hits=kmer_settings['max_hits'],
                                     cores=cores, verbose=verbose)
    except (subprocess.CalledProcessError, OSError) as e:
        stderr = getattr(e, 'stderr', '') or str(e)
        print(f"# WARN(kmer_presorting): ropebwt3 failed, using default genome order: {stderr.strip()}")
        return None

    hap_ids = {h for qkmers in kmers.values() for _, _, hs in qkmers for h in hs}
    hap2genomes = hap_ids_to_genomes(kmer_settings['hapIDtable'], hap_ids, verbose=verbose)
    missing = len(hap_ids) - len(hap2genomes)
    if hap_ids and missing > 0.05 * len(hap_ids):
        print(f"# WARN(kmer_presorting): {missing}/{len(hap_ids)} hapIDs in k-mer hits are not "
              f"in hapIDtable, is the index built from this graph?")

    seq_orders = {}
    for seqname in seqnames:
        seq_kmers = kmers.get(seqname, [])
        profile = kmer_profile_genomes(seq_kmers, hap2genomes, pangenome_genomes, mode=mode)
        order = sort_genomes_by_kmer_profile(profile, pangenome_genomes, reference_name)
        seq_orders[seqname] = order

        if verbose:
            # all genomes, with details
            print_kmer_profile(seqname, len(sequences[seqname]), seq_kmers, kstats[seqname], hap2genomes,
                               profile, order,
                               pangenome_genomes, reference_name, mode=mode)

        if not seq_kmers:
            print(f"# WARN(kmer_presorting): {seqname} has no informative {'MEMs' if mode == 'mem' else 'k-mers'}, "
                  "default genome order is used")

    if verbose:
        print(f"\n# kmer_presorting time: {time.time() - t0:.1f}s for {len(seqnames)} sequences\n")
    return seq_orders


# %%
# REFERENCE REFINEMENT
def reference_hit_from_ranges(graph_ranges, ref_chr, ref_start, ref_end, reference_name):
    """Reuses the alignment already done by --add_ranges to the reference haplotype.
    graph_ranges is the ';'-separated list of chr@genome:start-end(strand) hits.
    Returns (start, end, strand) of the reference hit on ref_chr that overlaps most with
    the reference range ref_start-ref_end, or None if there is none."""

    best = None
    best_overlap = 0
    for range_str in graph_ranges.split(';'):
        parsed = parse_graph_range_string(range_str.strip())
        if not parsed or parsed['genome'] != reference_name or parsed['chrom'] != ref_chr:
            continue
        overlap = min(parsed['end'], ref_end) - max(parsed['start'], ref_start)
        if overlap > best_overlap:
            best_overlap = overlap
            best = (parsed['start'], parsed['end'], parsed['strand'])
    return best


def refine_reference_coords(sequence, ref_chr, ref_start, ref_end, reference_name,
                            agc_path, agc_db_path, minimap_path,
                            min_identity, min_coverage,
                            genomic=False, temp_path='/tmp/', verbose=False,
                            min_padding=MIN_PADDING_DEFAULT):
    """Aligns query to the reference haplotype of a graph range to get exact coordinates.
    The range (BED, 0-based start) is padded, cut from AGC and aligned with minimap2
    (-x splice, or -x asm20 for genomic queries). The best alignment must reach
    min identity and coverage (%), as GMAP matches do.
    Returns tuple (start, end, strand) with 1-based reference coordinates, or None."""

    padding = max(int((ref_end - ref_start) * PADDING_PERCENT_DEFAULT), min_padding)
    agc_start = max(0, ref_start - padding)
    agc_end = ref_end + padding
    agc_range = f"{ref_chr}@{reference_name}:{agc_start}-{agc_end}"

    result = subprocess.run([agc_path, 'getctg', '-p', agc_db_path, agc_range],
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    if result.returncode != 0 or not result.stdout.startswith('>'):
        if verbose:
            print(f"# WARN(refine_reference_coords): agc failed for {agc_range}")
        return None
    range_seq = ''.join(result.stdout.splitlines()[1:])

    ref_fa = write_temp_fasta_file(['range'], {'range': range_seq},
                                   prefix_string='refine.ref.', temp_path=temp_path)
    qry_fa = write_temp_fasta_file(['query'], {'query': sequence},
                                   prefix_string='refine.qry.', temp_path=temp_path)
    preset = 'asm20' if genomic else 'splice'
    try:
        result = subprocess.run([minimap_path, '-c', '-x', preset, ref_fa, qry_fa],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    finally:
        os.remove(ref_fa)
        os.remove(qry_fa)

    # PAF: qname qlen qstart qend strand tname tlen tstart tend matches block_len mapq
    best = None
    for line in result.stdout.splitlines():
        cols = line.split('\t')
        if len(cols) < 12:
            continue
        qlen, qstart, qend = int(cols[1]), int(cols[2]), int(cols[3])
        tstart, tend = int(cols[7]), int(cols[8])
        matches, block_len = int(cols[9]), int(cols[10])
        cover = 100.0 * (qend - qstart) / qlen
        ident = 100.0 * matches / block_len if block_len else 0.0
        if cover < min_coverage or ident < min_identity:
            continue
        if best is None or matches > best[0]:
            # agc range start is 0-based, PAF target coords are 0-based half-open
            best = (matches, agc_start + tstart + 1, agc_start + tend, cols[4], ident, cover)

    if best is None:
        if verbose:
            print(f"# INFO(refine_reference_coords): no alignment passing filters in {agc_range}, keep range bounds")
        return None
    if verbose:
        print(f"# INFO(refine_reference_coords): {agc_range} -> {ref_chr}:{best[1]}-{best[2]}"
              f"({best[3]}) ident={best[4]:.1f} cover={best[5]:.1f}")
    return best[1], best[2], best[3]


# %%
def main():

    parser = argparse.ArgumentParser(
        description="Map sequences within pangenome graph, returns 1-based coordinates.\n",
        epilog=f"Version: {__version__} {__versiondate__}\n"+
            "Citation: see https://github.com/eead-csic-compbio/barleygraph\n",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument(
        "fasta_file",
        help="path to FASTA file with sequences to map (required)."
    )

    parser.add_argument(
        "--graph_yaml",
        default="graph.yaml",
        help="path to YAML file with pangenome config, dafault: graph.yaml"
    )

    parser.add_argument(
        "--tmp_path",
        default='/tmp/',
        help="path to writable folder for temporary files, default: /tmp"
    )

    parser.add_argument(
        "--bedtools_exe",
        default='bedtools',
        help="path to bedtools executable, default: bedtools"
    )

    parser.add_argument(
        "--minimap_exe",
        default='minimap2',
        help=f"path to minimap executable, default: minimap2"
    )

    parser.add_argument('--ropebwt3_exe',
            default='ropebwt3',
            help='path to ropebwt3 executable, default: ropebwt3'
    )

    parser.add_argument(
        "--cor", 
        default=4, 
        help="number of cores for gmap, default: 4"
    )

    parser.add_argument(
        "--minident",
        default=98.0,
        help="min %%identity of gmap matches, default: 98.0"
    )

    parser.add_argument(
        "--mincover",
        default=95.0,
        help="min %%coverage of gmap matches, default: 95.0"
    )

    parser.add_argument(
        "--mincover_range",
        default=75.0,
        help="min %%coverage of gmap matches and pangenome ranges, default: 75.0"
    ) 

    parser.add_argument(
        "--single_genome",
        default='',
        help="selected genome to be scanned with GMAP, must be part of graph, default: all genomes. Note that --add_ranges may not work properly with this option."
    )

    parser.add_argument(
            "--resume_gmap",
            action='store_true',
            help="Use stored gmap results (.m.json & .g.json files); useful to resume from failed jobs, make sure same params where used though."
    )

    parser.add_argument(
        "--save_fasta",
        action='store_true',
        help="save sequences of aligned graph matches to FASTA file; filename is last element in ranges CSV, requires --add_ranges",
    )

    parser.add_argument(
        '--verb', 
        action='store_true', 
        help='Increase verbosity in output.'
    )
    
    parser.add_argument(
        '--genomic', 
        action='store_true', 
        help='Input sequences are genomic, turn off splicing.'
    )
    
    parser.add_argument('--add_ranges', 
        type=str,
        choices=['gmap', 'minimap', 'both'],
        help='Add all pangenome ranges matching input sequences using specified tool (gmap, minimap, or both), ' \
             'sometimes finding additional multiple mappings in case of tandem copies.'
    )
    
    parser.add_argument('--force_ranges',
        action='store_true',
        help='When no graph overlap is found, search across all genomes using gmap to find ranges.'
    )

    parser.add_argument('--kmer_presorting', '--kmer-presorting',
        dest='kmer_presorting', action='store_true',
        help='before GMAP, sort genomes for each query by k-mer similarity, using the ropebwt3 index '
             'of graph haplotypes (`phg rope-bwt-index`) given in the graph YAML with key '
             'ropebwt_fmd (prefix.fmd), default: off'
    )

    parser.add_argument('--kmer_mode',
        choices=['kmer', 'mem'], default=KMER_MODE_DEFAULT,
        help='only with --kmer-presorting: kmer scores genomes by shared sliding k-mers of the query '
             '(graded scores, slower); mem does it by maximal exact matches cover of the query '
             '(faster; only the genomes with the best, longest exact matches are scored, all other '
             f'genomes keep the default order), default: {KMER_MODE_DEFAULT}'
    )

    parser.add_argument('--kmer_step',
        type=int, default=KMER_STEP_DEFAULT,
        help=f'kmer mode only: the query is cut into {KMER_SIZE_DEFAULT}-mers starting every STEP bp '
             f'(1 = every position), so a query of length L gives ~L/STEP k-mers, each one index lookup. '
             f'Keep 1 for genes/cDNAs; use 5-20 for long genomic queries (tens-hundreds of kb) '
             f'to run faster with a sampled score, default: {KMER_STEP_DEFAULT}'
    )

    parser.add_argument('--kmer_max_hits',
        type=int, default=KMER_MAX_HITS_DEFAULT,
        help=f'k-mers with more hits are ignored as repetitive (ropebwt3 mem -p), default: {KMER_MAX_HITS_DEFAULT}'
    )

    parser.add_argument('--max_paths',
        type=int, default=MAX_PATHS_DEFAULT,
        help='max number of GMAP alignments (copies) reported per query in each genome (gmap -n); '
             'each one is reported in its own row. Raise it for gene families with more copies, '
             f'it is slower with --add_ranges, default: {MAX_PATHS_DEFAULT}'
    )

    parser.add_argument('--min_range_padding',
        type=int, default=MIN_PADDING_DEFAULT,
        help='minimum padding (bp) added to each side of graph ranges cut for alignment '
             f'(--add_ranges and reference refinement), default: {MIN_PADDING_DEFAULT}'
    )

    parser.add_argument('--no_ref_refine',
        action='store_true',
        help='only with --kmer-presorting or --single_genome: for matches in non-reference genomes report bounds of the '
             'reference range, instead of exact coordinates from aligning the query to the reference '
             'haplotype of that range (minimap2)'
    )

    args = parser.parse_args()

    # Sequential execution for now, parallelization could be implemented later if needed
    process_sequences_serial(args)


def process_sequences_serial(args):
    """Main processing logic for sequences (called by main or parallel workers)"""
    
    grep_exe = 'grep' # supposed to be available in PATH
    
    # required params
    fasta_file = args.fasta_file

    # parse graph YAML file
    chr_syns = {}
    try:
        f = open(args.graph_yaml, "r")
    except FileNotFoundError:
        print(f'# ERROR: cannot read file {args.graph_yaml}, please correct --graph_yaml')
        sys.exit(-1)
    else:
        with f:        
            config = yaml.load(f, Loader=yaml.FullLoader)

            hvcf_bed = config['hvcf_bed']
            agc_db = config['agc_assemblies']            
            gmap_db = config['gmap_db']
            reference_name = config['reference_name']
            hapIDtable  = config['hapIDtable']
            hapIDranges = config['hapIDranges']
            gmap_exe = config['gmap_exe']
            agc_exe = config['agc_exe']
            ropebwt_fmd = config['ropebwt_fmd']

            try:
                ropebwt_len = config['ropebwt_len']
            except KeyError:
                ropebwt_len = ropebwt_fmd + '.len.gz' 
            try:
                ropebwt_ssa = config['ropebwt_ssa']
            except KeyError:
                ropebwt_ssa = ropebwt_fmd + '.ssa'

            if 'chr_syns' in config:
                # if chr_syns is present, it is a dictionary with chromosome synonyms
                # e.g. {'chr1H': 'chr1H_LR890096.1', 'chr2H': 'chr2H_LR890097.1', ...}
                chr_syns = config['chr_syns']

    # get other optional params
    bedtools_exe  = args.bedtools_exe
    minimap_exe   = args.minimap_exe
    ropebwt3_exe  = args.ropebwt3_exe
    ncores        = int(args.cor)
    min_identity  = float(args.minident)
    min_coverage  = float(args.mincover)
    min_coverage_range = float(args.mincover_range)
    temp_path     = args.tmp_path
    verbose_out   = args.verb
    genomic       = args.genomic
    kmer_mode     = args.kmer_mode
    max_paths     = args.max_paths
    min_padding   = args.min_range_padding
    if max_paths < 1:
        print("# ERROR: --max_paths must be >= 1")
        sys.exit(-2)

    # Logic for add_ranges
    aligner_tool  = args.add_ranges
    do_add_ranges = (aligner_tool is not None)
    force_ranges  = args.force_ranges
    if do_add_ranges:  
        save_fasta = args.save_fasta
    else:
        save_fasta = False

    single_genome = args.single_genome

    # reference refinement only makes sense with k-mer presorting or --single_genome: otherwise
    # the reference is the first genome scanned by GMAP and its matches already have exact coordinates
    refine_applies = bool(args.kmer_presorting) or single_genome != ''
    ref_refine = refine_applies and not args.no_ref_refine
    if args.no_ref_refine and not refine_applies:
        print("# WARNING: --no_ref_refine has no effect without --kmer-presorting or --single_genome")

    kmer_settings = None
    if args.kmer_presorting:
        if not (os.path.isfile(ropebwt_fmd) or os.path.isfile(ropebwt_len) or os.path.isfile(ropebwt_ssa)):
            print(f"# ERROR: --kmer-presorting needs the ropebwt3 index of the graph in {args.graph_yaml}: "
                  f"please add ropebwt_fmd (prefix.fmd); ropebwt_len (prefix.fmd.len.gz) and "
                  f"ropebwt_ssa (prefix.fmd.ssa) can also be indicated, else they are inferred from the fmd prefix")
            sys.exit(-3)

        if args.kmer_step < 1:
            print(f"# ERROR: --kmer_step must be >= 1")
            sys.exit(-4)

        kmer_settings = {
            'fmd': ropebwt_fmd,
            'len': ropebwt_len,
            'ssa': ropebwt_ssa,   
            'ropebwt3': ropebwt3_exe,
            'hapIDtable': hapIDtable,
            'mode': kmer_mode,
            'kmer_size': KMER_SIZE_DEFAULT,
            'kmer_step': args.kmer_step,
            'max_hits': args.kmer_max_hits,
        }

    ######################################################

    # check system binaries 
    if which(gmap_exe) is not None:
        gmap_version = check_gmap_version(gmap_exe)
    else: 
        print(f"# ERROR: cannot run {gmap_exe}, please correct {args.graph_yaml}")
        sys.exit(-5)

    if which(agc_exe) is None:
        print(f"# ERROR: cannot run {agc_exe}, please correct {args.graph_yaml}")
        sys.exit(-6)

    if which(bedtools_exe) is None:
        print(f"# ERROR: cannot run {bedtools_exe}, please set --bedtools_exe")
        sys.exit(-7)

    if which(minimap_exe) is None:
        print(f"# ERROR: cannot run {minimap_exe}, please set --minimap_exe")
        sys.exit(-8)

    if kmer_settings and which(ropebwt3_exe) is None:
            print(f"# ERROR: cannot run {ropebwt3_exe}, please set --ropebwt3_exe")
            sys.exit(-9)

    print(f"# version: {__version__} {__versiondate__}")
    print(f"# GMAP version: {gmap_version}")
    print(f"# config_file: {args.graph_yaml}")
    print(f"# fasta_file: {fasta_file}")
    print(f"# minimum identity %: {min_identity}")
    print(f"# minimum coverage %: {min_coverage}")
    print(f"# minimum coverage range %: {min_coverage_range}")
    print(f"# resume GMAP: {args.resume_gmap}")
    print(f"# add_ranges: {do_add_ranges} (Tool: {aligner_tool if do_add_ranges else 'None'}, save_fasta: {save_fasta if do_add_ranges else 'False'})")
    print(f"# force_ranges: {force_ranges}")
    print(f"# genomic: {genomic}")
    print(f"# max_paths: {max_paths}")
    print(f"# min_range_padding: {min_padding}")
    if kmer_settings:
        mode_desc = (f"mode mem, min MEM {KMER_SIZE_DEFAULT}" if kmer_mode == 'mem'
                     else f"mode kmer, k={KMER_SIZE_DEFAULT}, step {args.kmer_step}")
        print(f"# kmer_presorting: {kmer_settings['fmd']} ({mode_desc}, "
              f"max hits {args.kmer_max_hits})")
        print(f"# ropebwt3: {kmer_settings['ropebwt3']}")
    else:
        print(f"# kmer_presorting: False")
    if refine_applies:
        print(f"# ref_refine: {ref_refine}")
    print("# citation: Sarria J et al (2026) bioRxiv 2026.08.06.741139; doi: https://doi.org/10.64898/2026.08.06.741139");

    if single_genome != '' and do_add_ranges:
        print(f"# WARNING: --add_ranges may not work properly when --single_genome is used")
        print(f"# because only ranges with exactly same haplotype are considered, not surfing through whole pangenome\n")

    # order of genes to be hierarchically scanned with GMAP
    ranked_pangenome_genomes = sort_genomes_by_range_number(
        hapIDtable, 
        verbose=verbose_out) 

    if single_genome == '':
        unsorted = ' (unsorted for k-mer presorting, each query has its own order)' if kmer_settings else ''
        print(f"# genomes ranked by ranges{unsorted}: {', '.join(ranked_pangenome_genomes)}\n")    
    elif single_genome in ranked_pangenome_genomes: 
        ranked_pangenome_genomes = [ single_genome ]
        print(f"# single genome to be scanned with GMAP: {single_genome}\n") 

    # check GMAP indices are in place
    for genome in ranked_pangenome_genomes:
        gmap_index_file = f"{gmap_db}/{genome}/{genome}.ref153positions"        
        if not os.path.isfile(gmap_index_file):
            print(f"# ERROR: missing GMAP index for {genome}, please index")
            sys.exit(-10)

    graph_pangenome_genomes = genomes_from_graph(hapIDranges)   
    
    # define prefix for temp & output files
    temp_prefix = uuid.uuid4().hex
        
    # with --kmer-presorting each sequence follows its own genome order
    seq_orders = None
    if kmer_settings and len(ranked_pangenome_genomes) > 1:
        seq_orders = kmer_presort_genomes(
            ranked_pangenome_genomes, kmer_settings, fasta_file,
            ncores, reference_name, verbose=verbose_out)

    # match all sequences in one batch
    json_bkfilem = f"_{os.path.basename(args.fasta_file)}-{os.path.basename(args.graph_yaml).replace('.yaml','.m.json')}"
    json_bkfileg = f"_{os.path.basename(args.fasta_file)}-{os.path.basename(args.graph_yaml).replace('.yaml','.g.json')}"

    if args.resume_gmap:
        try:
            jsonm = open(json_bkfilem, 'rb')
        except OSError:
            print(f"# ERROR: cannot find previous{json_bkfilem}, re-run without --resume_gmap")
            sys.exit(-11)

        try:
            jsong = open(json_bkfileg, 'rb')
        except OSError:
            print(f"# ERROR: cannot find previous{json_bkfileg}, re-run without --resume_gmap")
            sys.exit(-12)

        with jsonm:
            gmap_matches = json.load(jsonm)
        with jsong:
            searched_genomes = json.load(jsong)

    else:
        gmap_matches, searched_genomes = run_gmap_genomes(
        ranked_pangenome_genomes,
        gmap_exe, gmap_db,
        fasta_file, 
        min_identity, min_coverage,
        ncores, 
        temp_prefix, temp_path,
        genomic,
        reference_name,
        hapIDranges,
        hvcf_bed,
        bedtools_exe,
        min_coverage_range,
        seq_orders=seq_orders,
        max_paths=max_paths,
        verbose=verbose_out)

        with open(json_bkfilem, "w") as file: 
            json.dump(gmap_matches, file)
        with open(json_bkfileg, "w") as file: 
            json.dump(searched_genomes, file)

    # print header
    print(f'#query\tref_chr\t\tref_start\tref_end\t\tref_strand\tgenome\t'
          'chr\tstart\tend\tstrand\tperc_ident\tperc_cover\tmultmaps\tgraph_ranges')
    
    # Output rows of each sequence, one per GMAP match
    seq_output_lines = {}
    
    # compute graph coordinates for matched sequences
    for seqname in gmap_matches:

        genome_match_counts = {}
        for match in gmap_matches[seqname]:
            gname = match['genome']
            if gname not in genome_match_counts:
                genome_match_counts[gname] = 0
            genome_match_counts[gname] += 1

        in_graph_rows = []
        out_graph_rows = []

        # work out prefix for output FASTA file for this sequence
        f_prefix = ''
        if save_fasta:
            f_prefix = f"{os.path.basename(args.graph_yaml).replace('.yaml','')}-{seqname}-{min_identity}-{min_coverage}"
            f_prefix = re.sub(r'[^a-zA-Z0-9_\-\.]', '_', f_prefix)

        for match in gmap_matches[seqname]:

            # multmaps refers only to the genome shown in column 6
            mult_maps = 'Yes' if genome_match_counts.get(match['genome'], 0) > 1 else 'No'

            matched_coords = get_overlap_ranges(
                match,
                hapIDranges,
                graph_pangenome_genomes,
                hvcf_bed,
                reference_name,
                coverage=min_coverage_range/100,
                mult_mappings=mult_maps,
                aligner_tool=aligner_tool,
                bedtools_path=bedtools_exe,
                grep_path=grep_exe,
                agc_path=agc_exe,
                agc_db_path=agc_db,
                gmap_path=gmap_exe,
                minimap_path=minimap_exe,
                ranked_genomes=ranked_pangenome_genomes,
                min_identity=min_identity,
                fasta_prefix=f_prefix,
                temp_path=temp_path,
                verbose=verbose_out,
                min_padding=min_padding)

            if match['genome'] != reference_name:
                # replace bounds of reference range with exact coords of query in reference
                coords = matched_coords.split("\t")
                if ref_refine and coords[0] != '.':
                    # with --add_ranges the query was already aligned to the reference haplotype
                    refined = None
                    if do_add_ranges:
                        refined = reference_hit_from_ranges(
                            coords[-1], coords[0], int(coords[1]), int(coords[2]), reference_name)
                        if refined and verbose_out:
                            print(f"# INFO(process_sequences_serial): reference coords of {seqname} taken from graph_ranges")
                    if not refined:
                        refined = refine_reference_coords(
                            match.get('sequence', ''),
                            coords[0], int(coords[1]), int(coords[2]),
                            reference_name, agc_exe, agc_db, minimap_exe,
                            min_identity, min_coverage,
                            genomic=genomic, temp_path=temp_path, verbose=verbose_out,
                            min_padding=min_padding)
                    if refined:
                        coords[1], coords[2], coords[3] = str(refined[0]), str(refined[1]), refined[2]
                        matched_coords = "\t".join(coords)

            outTSV = matched_coords.split("\t")
            matched_tail = "\t".join(outTSV[1:])

            if outTSV[0] in chr_syns:
                ref_chr = chr_syns[outTSV[0]]
            else:
                ref_chr = outTSV[0]

            row = f"{seqname}\t{ref_chr}\t{matched_tail}"

            # outTSV[0] is ref_chr; dot means no overlap with graph ranges
            if outTSV[0] == '.':
                if verbose_out:
                    print(f"# INFO(process_sequences_serial): match has no graph coordinates for {seqname} in genome {match['genome']} ({match['chrom']}:{match['start']}-{match['end']} {match['strand']})")
                
                # For matches without graph overlap, output with simple chr@genome:start-end(strand) range
                simple_range = f"{match['chrom']}@{match['genome']}:{match['start']}-{match['end']}({match['strand']})"
                
                # Reconstruct row with simple range
                parts = row.split("\t")
                parts[-1] = simple_range
                row = "\t".join(parts)
                
                out_graph_rows.append(row)
            else:
                in_graph_rows.append(row)

        # all matches are reported, each in its own row: in-graph rows first (best GMAP match
        # first), then matches without graph coordinates
        if in_graph_rows or out_graph_rows:
            seq_output_lines[seqname] = in_graph_rows + out_graph_rows

    # Post-processing: if force_ranges enabled, collect additional ranges with * marker
    force_ranges_results = {}  # {seqname: [range1*, range2*, ...]}
    
    if force_ranges and do_add_ranges and single_genome == '':
        for seqname in gmap_matches:
            if not gmap_matches[seqname]:
                continue
            
            sequence = gmap_matches[seqname][0].get('sequence', '')
            if not sequence:
                continue
            
            force_ranges_results[seqname] = []

            # genomes in graph_ranges column of the output rows of this sequence
            genomes_in_graph_ranges = set()
            for output_line in seq_output_lines.get(seqname, []):
                for range_item in output_line.split("\t")[-1].split(';'):
                    if '@' in range_item:
                        # Extract genome from "chr4H@genome:start-end(strand)"
                        genomes_in_graph_ranges.add(range_item.split('@')[1].split(':')[0])

            # Case A: genomes with a GMAP match for this sequence but absent from its graph_ranges:
            # output the basic match range with * marker (don't re-run gmap)
            genomes_with_match = {match['genome'] for match in gmap_matches[seqname]}
            for genome_to_check in sorted(genomes_with_match - genomes_in_graph_ranges):
                matching_result = next(m for m in gmap_matches[seqname] if m['genome'] == genome_to_check)
                range_with_star = f"{matching_result['chrom']}@{genome_to_check}:{matching_result['start']}-{matching_result['end']}({matching_result['strand']})*"
                force_ranges_results[seqname].append(range_with_star)

                if verbose_out:
                    print(f"# INFO(force_ranges): reusing match from {genome_to_check} for {seqname} (already searched, no graph coords)")

            # Case B: search genomes not yet scanned with GMAP for this sequence
            never_searched = set(graph_pangenome_genomes) - set(searched_genomes[seqname]) - genomes_in_graph_ranges
            
            if never_searched:
                if verbose_out:
                    print(f"# INFO(force_ranges): searching new genomes for {seqname}: {', '.join(sorted(never_searched))}")
                
                # For each never-searched genome, run gmap and add simple chr:start-end(strand)* range
                for missing_genome in sorted(never_searched):
                    try:
                        # Write temp FASTA
                        temp_fasta = os.path.join(temp_path, f"{temp_prefix}_{missing_genome}_{seqname}.fa")
                        with open(temp_fasta, 'w') as out_f:
                            out_f.write(f">{seqname}\n{sequence}\n")
                        
                        # Run gmap
                        gmap_cmd = [gmap_exe, '-d', missing_genome, '-D', gmap_db, '-f', 'gff3_gene', temp_fasta,
                                   '-n', '1', '--min-intronlength', '20', '-t', str(ncores)]
                        if genomic:
                            gmap_cmd.append('--nosplicing')
                        
                        result = subprocess.run(gmap_cmd, capture_output=True, text=True, timeout=300)
                        
                        if result.returncode == 0 and result.stdout:
                            # Parse GFF3 to extract match info
                            temp_gff = os.path.join(temp_path, f"{temp_prefix}_{missing_genome}_{seqname}.gff3")
                            with open(temp_gff, 'w') as gff_f:
                                gff_f.write(result.stdout)
                            
                            matches = valid_matches(temp_gff, missing_genome, {seqname: sequence}, min_identity, min_coverage, verbose=False)
                            
                            if matches and seqname in matches:
                                # Take first match, add range with * marker
                                m = matches[seqname][0]
                                range_with_star = f"{m['chrom']}@{missing_genome}:{m['start']}-{m['end']}({m['strand']})*"
                                force_ranges_results[seqname].append(range_with_star)
                                
                                if verbose_out:
                                    print(f"# INFO(force_ranges): found match in {missing_genome} for {seqname}")
                            
                            os.remove(temp_gff)
                    except subprocess.TimeoutExpired:
                        if verbose_out:
                            print(f"# WARN(force_ranges): gmap timeout for {missing_genome}")
                    except Exception as e:
                        if verbose_out:
                            print(f"# WARN(force_ranges): error for {missing_genome}: {e}")
                    finally:
                        try:
                            os.remove(temp_fasta)
                        except:
                            pass
    
    # Print output rows, force_ranges results appended to graph_ranges column of the 1st row
    for seqname in seq_output_lines:
        for i, output_line in enumerate(seq_output_lines[seqname]):
            if i == 0 and force_ranges_results.get(seqname):
                parts = output_line.split("\t")
                if parts[-1] == '.':
                    parts[-1] = ";".join(force_ranges_results[seqname])
                else:
                    parts[-1] = parts[-1] + ";" + ";".join(force_ranges_results[seqname])
                output_line = "\t".join(parts)
            print(output_line)

    # remove json files if job terminates
    if os.path.isfile(json_bkfilem):
        os.remove(json_bkfilem)
    if os.path.isfile(json_bkfileg):
        os.remove(json_bkfileg)
    

# %%
if __name__ == "__main__":

    start_time = time.time()
    main()
