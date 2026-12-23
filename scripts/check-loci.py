# Validate the STRchive loci JSON file and overwrite it with changes if needed.
# hg38 is assumed to be the default genome build, with hg19 and T2T coordinates being updated as liftovers.

import sys
import argparse
import doctest
import os
import time
import json
import copy
import subprocess
import jsbeautifier
from Bio.Seq import Seq
#import pandas as pd
#import re
from pyliftover import LiftOver
import urllib

# This should be overwritten if schema json file provided
list_fields = [
    "reference_motif_reference_orientation",
    "pathogenic_motif_reference_orientation",
    "pathogenic_motif_gene_orientation",
    "benign_motif_reference_orientation",
    "benign_motif_gene_orientation",
    "unknown_motif_reference_orientation",
    "unknown_motif_gene_orientation",
    "interruption_reference_orientation",
    "interruption_gene_orientation",
    "inheritance",
    "omim",
    "omim_gene",
    "stripy",
    "gnomad",
    "genereviews",
    "mondo",
    "medgen",
    "orphanet",
    "gard",
    "malacard",
    "webstr_hg38",
    "webstr_hg19",
    "tr_atlas",
    "locus_tags",
    "disease_tags",
    "references",
    "additional_literature",
]

citation_fields = ["references", "additional_literature"]

def parse_args():
    parser = argparse.ArgumentParser(description='Validate the STRchive loci JSON file and overwrite it with changes if needed.')
    parser.add_argument('json', default='data/STRchive-loci.json', help='STRchive loci JSON input file path')
    parser.add_argument('--schema', default=None, help='JSON schema file path (optional)')
    parser.add_argument('--curations', default=None, help='criTRia disease curations JSON file path (optional)')
    parser.add_argument('--out', default=None, help='Defaults to same as input JSON file path (overwriting)')
    parser.add_argument('--pause', type=float, default=5, help='Pause time in seconds before overwriting the file. Default: 5')
    parser.add_argument('--lit', default=None, help='json file of literature with at least the fields "id", "additional_literature", "references". This will overwrite these literature fields in the STRchive loci json if they are present')
    parser.add_argument('--liftover', action='store_true', help='Lift over coordinates from hg38 to hg19 and T2T, overwriting the existing coordinates')
    return parser.parse_args()

def unique_list(mylist):
    """
    Args:
        lst (list)
    Returns:
        list: unique values in lst
    >>> unique_list([1, 2, 2, 3, 3, 3])
    [1, 2, 3]
    >>> unique_list([])
    []
    >>> unique_list([1, 2, 3])
    [1, 2, 3]
    >>> unique_list([3, 3, 1, 2, 3])
    [3, 1, 2]
    >>> unique_list(['a', 'lazy', 'quick', 'brown', 'fox', 'jumps', 'over', 'the', 'lazy', 'dog'])
    ['a', 'lazy', 'quick', 'brown', 'fox', 'jumps', 'over', 'the', 'dog']
    """
    unique_list = []
    seen = set()

    for item in mylist:
        if item not in seen:
            unique_list.append(item)
            seen.add(item)

    return unique_list

def circular_permuted(x):
    """
    Args:
        x (iterator)
    Returns:
        list: All circular permutations of x
    >>> circular_permuted('GAG')
    ['GAG', 'AGG', 'GGA']
    >>> circular_permuted('AG')
    ['AG', 'GA']
    >>> circular_permuted('TAGAA')
    ['TAGAA', 'AGAAT', 'GAATA', 'AATAG', 'ATAGA']
    >>> circular_permuted('')
    []
    """
    n = len(x)
    modified_sequences = []
    modified_sequences.extend([x[i:] + x[:i] for i in range(n)])
    return modified_sequences

def normalise_str(in_dna):
    """
    Args:
        in_dna (sequence)
    Returns:
        the normalized output of the string
    Find all possible equivalent STR sequences and return the first alphabetically for each
    >>> normalise_str('ATAG')
    'AGAT'
    >>> normalise_str('NGC')
    'CNG'
    >>> normalise_str('AAG')
    'AAG'
    """
    if in_dna is None or len(in_dna) == 0:
        return ''

    all_possible = []
    for permuted_seq in circular_permuted(in_dna):
        all_possible.append(permuted_seq)

    return min(all_possible)

def get_canonical_motifs(schema):
    """
    Args:
        schema (dict): the loci JSON schema
    Returns:
        list: canonical motifs from schema file
    >>> get_canonical_motifs({"canonical_motifs": ["CAG", "CCG"]})
    ['CAG', 'CCG']
    """
    return schema.get("canonical_motifs", [])

def standardise_motif(motif, canonical_motifs):
    """
    Args:
        motif (str)
    Returns:
        str: motif rewritten to the preferred standard arrangement if possible
    >>> test_motifs = ["CAG", "CCG", "CGG", "CTG", "GCN", "CAA", "TTTCA", "AAATG"]
    >>> standardise_motif('GCC', test_motifs)
    'CCG'
    >>> standardise_motif('CGC', test_motifs)
    'CCG'
    >>> standardise_motif('CAG', test_motifs)
    'CAG'
    >>> standardise_motif('XYZ', test_motifs)
    'XYZ'
    """
    if motif is None or len(motif) == 0:
        return motif
    motif = motif.upper()
    for canonical_motif in canonical_motifs:
        canonical_motif = canonical_motif.upper()

        if len(motif) != len(canonical_motif):
            continue

        if canonical_motif in circular_permuted(motif):
            return canonical_motif

    return motif

def get_other_motif(reference_motif, gene_motif, gene_strand, canonical_motifs):
    """
    If only one of reference_motif or gene_motif is provided, infer the other from the gene strand. If both are provided, check that they are consistent with each other and the gene strand, and if they are inconsistent update the ref motif to match the gene motif.

    Args:
        reference_motif (string)
        gene_motif (string)
        gene_strand: either + or -
    Returns:
        (reference_motif, gene_motif)

    If gene_strand is +, gene orientation copies reference orientation.
    If gene_strand is -, gene orientation is the reverse complement of reference orientation.

    >>> test_motifs = ["CAG", "CCG", "CGG", "CTG", "GCN", "CAA", "TTTCA", "AAATG"]
    >>> get_other_motif('CCG', None, '+', test_motifs)
    ('CCG', 'CCG')
    >>> get_other_motif('CCG', None, '-', test_motifs)
    ('CCG', 'CGG')
    >>> get_other_motif('CAG', None, '-', test_motifs)
    ('CAG', 'CTG')
    >>> get_other_motif('TAG', None, 'plus', test_motifs)
    Traceback (most recent call last):
    ...
    AssertionError: Gene strand plus is not +/-
    """
    # If gene motif is missing, infer it from the reference motif and gene strand
    if gene_motif is None or gene_motif == "" and reference_motif is not None and reference_motif != "":
        if gene_strand == "+":
            return reference_motif, reference_motif
        elif gene_strand == "-":
            seq = Seq(reference_motif)
            return reference_motif, str(seq.reverse_complement())
        else:
            raise AssertionError(f'Gene strand {gene_strand} is not +/-')
    # Check the gene_motif against the canonical motifs
    gene_motif = standardise_motif(gene_motif, canonical_motifs)

    # Infer the reference motif from the gene motif and gene strand
    if gene_motif is not None and gene_motif != "":
        if gene_strand == "+":
            return gene_motif, gene_motif
        elif gene_strand == "-":
            seq = Seq(gene_motif)
            return str(seq.reverse_complement()), gene_motif
        else:
            raise AssertionError(f'Gene strand {gene_strand} is not +/-')

    return reference_motif, gene_motif

def check_motif_orientation(record, canonical_motifs):
    """
    Args:
        record (dict): a dictionary containing a single locus from the STRchive json
    Returns:
        record (dict): the record with motif reference orientations standardized
        and gene orientations recalculated from the standardized reference motifs
    """

    field_pairs = [
        ('pathogenic_motif_reference_orientation', 'pathogenic_motif_gene_orientation'),
        ('benign_motif_reference_orientation', 'benign_motif_gene_orientation'),
        ('unknown_motif_reference_orientation', 'unknown_motif_gene_orientation'),
        ('interruption_reference_orientation', 'interruption_gene_orientation')
    ]

    for ref_field, gene_field in field_pairs:
        # If one in the pair is missing, infer it from the other.
        # If both are present, ensure that they are consistent with each other and the gene strand, and update them if not. Gene motif will overwrite ref motif if they are inconsistent.

        if record[ref_field] is None:
            continue

        old_ref_motifs = record[ref_field]
        old_gene_motifs = record[gene_field]

        assert isinstance(old_ref_motifs, list), f"{ref_field} should be a list in record {record['id']}"
        assert isinstance(old_gene_motifs, list), f"{gene_field} should be a list in record {record['id']}"

        if len(old_ref_motifs) != len(old_gene_motifs):
            # Add Nones to the shorter list so they are the same length
            if len(old_ref_motifs) < len(old_gene_motifs):
                old_ref_motifs = old_ref_motifs + [None] * (len(old_gene_motifs) - len(old_ref_motifs))
            else:
                old_gene_motifs = old_gene_motifs + [None] * (len(old_ref_motifs) - len(old_gene_motifs))

        new_ref_motifs = []
        new_gene_motifs = []
        for old_ref_motif, old_gene_motif in zip(old_ref_motifs, old_gene_motifs):
           new_ref_motif, new_gene_motif = get_other_motif(old_ref_motif, old_gene_motif, record['gene_strand'], canonical_motifs)

           new_ref_motifs.append(new_ref_motif)
           new_gene_motifs.append(new_gene_motif)

        if old_ref_motifs != new_ref_motifs:
            for old_motif, new_motif in zip(old_ref_motifs, new_ref_motifs):
                if old_motif != new_motif:
                    sys.stderr.write(
                        f"Updating {record['id']} {ref_field} from {old_motif} to {new_motif}\n"
                    )
        record[ref_field] = new_ref_motifs

        if old_gene_motifs != new_gene_motifs:
            for old_motif, new_motif in zip(old_gene_motifs, new_gene_motifs):
                if old_motif != new_motif:
                    sys.stderr.write(
                        f"Updating {record['id']} {gene_field} from {old_motif} to {new_motif}\n"
                    )
        record[gene_field] = new_gene_motifs

    # Update the reference motif to canonical
    old_ref = record['reference_motif_reference_orientation']
    new_ref = []
    for motif in old_ref:
        new_motif = standardise_motif(motif, canonical_motifs)
        if motif != new_motif:
            sys.stderr.write(f"Updating {record['id']} reference motif from {motif} to {new_motif}\n")
        new_ref.append(new_motif)
    record['reference_motif_reference_orientation'] = new_ref

    # Replace locus_structure with a string of the motifs in reference orientation
    if record['locus_structure'] is None:
        record['locus_structure'] = []
        for motif in record['pathogenic_motif_reference_orientation']:
            record['locus_structure'].append({
                "motif": motif,
                "count": None,
                "type": "pathogenic_repeat"
            })

    return record

# Locus-level warnings, collected so they can be shown as GitHub annotations on pull requests
LOCUS_WARNINGS = []

def locus_warning(locus_id, message):
    """
    Write a warning about a locus to stderr and record it for GitHub annotations.

    >>> import contextlib, io
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     locus_warning('X', 'has a problem.')
    >>> print(err.getvalue(), end='')
    WARNING: X has a problem.
    >>> LOCUS_WARNINGS[-1]
    ('X', 'has a problem.')
    """
    sys.stderr.write(f"WARNING: {locus_id} {message}\n")
    LOCUS_WARNINGS.append((locus_id, message))

def github_annotations(json_lines, json_path, warnings):
    """
    Format locus warnings as GitHub Actions workflow commands, so they appear as annotations
    on the pull request, next to the locus's "id" line in the json file.
    See https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-commands

    >>> lines = ['[', '{', '  "id": "HD_HTT",', '  "gene": "HTT"', '}', ']']
    >>> for a in github_annotations(lines, 'data/STRchive-loci.json', [('HD_HTT', 'is 50% odd.'), ('MISSING', 'is not in the file.')]):
    ...     print(a)
    ::warning file=data/STRchive-loci.json,line=3,title=check-loci HD_HTT::HD_HTT is 50%25 odd.
    ::warning file=data/STRchive-loci.json,title=check-loci MISSING::MISSING is not in the file.
    """
    def escape(text):
        return text.replace('%', '%25').replace('\r', '%0D').replace('\n', '%0A')
    annotations = []
    for locus_id, message in warnings:
        location = f"file={json_path}"
        for i, line in enumerate(json_lines, start=1):
            if line.strip().rstrip(',') == f'"id": "{locus_id}"':
                location += f",line={i}"
                break
        annotations.append(f"::warning {location},title=check-loci {locus_id}::{escape(f'{locus_id} {message}')}")
    return annotations

def changed_loci(base_records, records):
    """
    IDs of loci that are new or different compared with the base records.

    >>> base = [{'id': 'A', 'start_hg38': 1}, {'id': 'B', 'start_hg38': 2}]
    >>> new = [{'id': 'A', 'start_hg38': 1}, {'id': 'B', 'start_hg38': 3}, {'id': 'C', 'start_hg38': 4}]
    >>> sorted(changed_loci(base, new))
    ['B', 'C']
    """
    base_by_id = {record['id']: record for record in base_records}
    return {record['id'] for record in records if base_by_id.get(record['id']) != record}

def load_base_records(json_path, base_ref):
    """
    Load the loci json from the pull request's base branch (e.g. main) using git.
    Returns None if it can't be loaded (e.g. the base branch hasn't been fetched).
    """
    try:
        result = subprocess.run(['git', 'show', f'origin/{base_ref}:{json_path}'],
                                capture_output=True, text=True, check=True)
        return json.loads(result.stdout)
    except (subprocess.CalledProcessError, FileNotFoundError, json.JSONDecodeError) as err:
        sys.stderr.write(f"WARNING: couldn't load {json_path} from origin/{base_ref} ({err}); annotating all loci.\n")
        return None

def calc_ref_copies(start, stop, reference_motifs):
    """
    Calculate the number of reference motif copies in the hg38 reference genome
    as (stop - start) / length of the first reference motif, rounded to 1 decimal place.
    Coordinates are 0-based, half-open.

    Args:
        start (int): start_hg38 coordinate
        stop (int): stop_hg38 coordinate
        reference_motifs (list): reference motifs in reference orientation (the first is used)
    Returns:
        float or None: the number of reference copies, or None if it cannot be calculated

    >>> calc_ref_copies(100, 130, ['CAG'])
    10.0
    >>> calc_ref_copies(100, 131, ['CAG'])
    10.3
    >>> calc_ref_copies(100, 130, ['CAG', 'CAA'])
    10.0
    >>> calc_ref_copies(100, 130, ['CNG'])
    10.0
    >>> calc_ref_copies(100, 127, ['GGGGCC', 'GGGGCCGG'])
    4.5
    >>> calc_ref_copies(100, 130, []) is None
    True
    >>> calc_ref_copies(100, 130, None) is None
    True
    >>> calc_ref_copies(100, 130, ['']) is None
    True
    >>> calc_ref_copies(None, 130, ['CAG']) is None
    True
    >>> calc_ref_copies(100, None, ['CAG']) is None
    True
    """
    if start is None or stop is None:
        return None
    if not reference_motifs or not reference_motifs[0]:
        return None
    return round((int(stop) - int(start)) / len(reference_motifs[0]), 1)

def check_ref_copies(record):
    """
    Set ref_copies to the value calculated by calc_ref_copies, reporting (to stderr) any change.
    The stored value is kept if it can't be calculated.
    Also flags loci with no reference motif or with reference motifs of differing lengths.

    Args:
        record (dict): a dictionary containing a single locus from the STRchive json
    Returns:
        float or None: the calculated ref_copies value

    >>> check_ref_copies({'id': 'X', 'start_hg38': 0, 'stop_hg38': 30, 'reference_motif_reference_orientation': ['CAG'], 'ref_copies': 10.0})
    10.0
    >>> import contextlib, io
    >>> rec = {'id': 'X', 'start_hg38': 0, 'stop_hg38': 33, 'reference_motif_reference_orientation': ['CAG', 'CAGG'], 'ref_copies': 10.0}
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     check_ref_copies(rec)
    11.0
    >>> rec['ref_copies']
    11.0
    >>> print(err.getvalue(), end='')
    WARNING: X has reference motifs of different lengths ['CAG', 'CAGG']; using the first (CAG) to calculate ref_copies. Please review.
    Updated X ref_copies from 10.0 to 11.0 ((stop_hg38 - start_hg38) / motif length = 33 / 3)
    >>> rec = {'id': 'Y', 'start_hg38': 0, 'stop_hg38': 33, 'reference_motif_reference_orientation': [], 'ref_copies': 5.0}
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     check_ref_copies(rec) is None
    True
    >>> rec['ref_copies']
    5.0
    >>> print(err.getvalue(), end='')
    WARNING: Y has no reference motif; cannot calculate ref_copies. Please review.
    """
    motifs = record.get('reference_motif_reference_orientation')
    motifs = [m for m in motifs if m] if motifs else []
    if not motifs:
        locus_warning(record['id'], "has no reference motif; cannot calculate ref_copies. Please review.")
    elif len(set(len(m) for m in motifs)) > 1:
        locus_warning(record['id'], f"has reference motifs of different lengths {motifs}; using the first ({motifs[0]}) to calculate ref_copies. Please review.")

    start = record.get('start_hg38')
    stop = record.get('stop_hg38')
    calculated = calc_ref_copies(start, stop, motifs)
    stored = record.get('ref_copies')
    if calculated is not None and (stored is None or float(stored) != calculated):
        sys.stderr.write(f"Updated {record['id']} ref_copies from {stored} to {calculated} "
                         f"((stop_hg38 - start_hg38) / motif length = {int(stop) - int(start)} / {len(motifs[0])})\n")
        record['ref_copies'] = calculated
    return calculated

def check_ref_copies_thresholds(record, ref_copies):
    """
    Warn (to stderr) when the reference allele falls outside the benign range, which suggests
    the locus coordinates include sequence beyond the counted repeat.
    Whole copies (floor of ref_copies) are compared, so partial copies at the edges are ignored.
    Only checked when the first reference motif is a rotation of one of the pathogenic motifs,
    because otherwise the thresholds count a different motif.
    For contraction loci (pathogenic_max < benign_min), warns when the reference is at or below pathogenic_max.

    Args:
        record (dict): a dictionary containing a single locus from the STRchive json
        ref_copies (float): the calculated number of reference copies
    Returns:
        bool: True if a warning was written

    >>> import contextlib, io
    >>> rec = {'id': 'X', 'reference_motif_reference_orientation': ['CAG'], 'pathogenic_motif_reference_orientation': ['AGC'], 'benign_max': 30, 'pathogenic_min': 40}
    >>> check_ref_copies_thresholds(rec, 30.7)
    False
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     check_ref_copies_thresholds(rec, 31.0)
    True
    >>> print(err.getvalue(), end='')
    WARNING: X reference allele (31 whole copies) is above benign_max 30. The coordinates may include sequence beyond the counted repeat. Please review.
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     check_ref_copies_thresholds(rec, 45.0)
    True
    >>> print(err.getvalue(), end='')
    WARNING: X reference allele (45 whole copies) is at or above pathogenic_min 40. The coordinates may include sequence beyond the counted repeat. Please review.
    >>> check_ref_copies_thresholds({'id': 'Y', 'reference_motif_reference_orientation': ['TTTTA'], 'pathogenic_motif_reference_orientation': ['TTTCA'], 'benign_max': None, 'pathogenic_min': 9}, 20.4)
    False
    >>> check_ref_copies_thresholds(rec, None)
    False

    Contraction locus (e.g. CHNG3_MIR7-2: 4 copies benign, 3 pathogenic)

    >>> contraction = {'id': 'Z', 'reference_motif_reference_orientation': ['TTTG'], 'pathogenic_motif_reference_orientation': ['GTTT'], 'benign_min': 4, 'benign_max': 4, 'pathogenic_min': 3, 'pathogenic_max': 3}
    >>> check_ref_copies_thresholds(contraction, 4.8)
    False
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     check_ref_copies_thresholds(contraction, 3.0)
    True
    >>> print(err.getvalue(), end='')
    WARNING: Z reference allele (3 whole copies) is at or below pathogenic_max 3 (contraction locus). The coordinates may not cover the whole repeat. Please review.
    """
    if ref_copies is None:
        return False
    ref_motifs = record.get('reference_motif_reference_orientation') or []
    path_motifs = record.get('pathogenic_motif_reference_orientation') or []
    if not ref_motifs or not ref_motifs[0]:
        return False
    if not any(ref_motifs[0] in circular_permuted(m) for m in path_motifs if m):
        return False

    whole_copies = int(ref_copies)
    benign_min = record.get('benign_min')
    benign_max = record.get('benign_max')
    pathogenic_min = record.get('pathogenic_min')
    pathogenic_max = record.get('pathogenic_max')
    if pathogenic_max is not None and benign_min is not None and pathogenic_max < benign_min:
        # contraction locus: disease is caused by fewer copies
        if whole_copies <= pathogenic_max:
            locus_warning(record['id'], f"reference allele ({whole_copies} whole copies) is at or below "
                                        f"pathogenic_max {pathogenic_max} (contraction locus). The coordinates may not cover the whole repeat. Please review.")
            return True
        return False
    if pathogenic_min is not None and whole_copies >= pathogenic_min:
        problem = f"is at or above pathogenic_min {pathogenic_min}"
    elif benign_max is not None and whole_copies > benign_max:
        problem = f"is above benign_max {benign_max}"
    else:
        return False
    locus_warning(record['id'], f"reference allele ({whole_copies} whole copies) {problem}. "
                                f"The coordinates may include sequence beyond the counted repeat. Please review.")
    return True

def fix_type(record, schema):
    """
    Args:
        record (dict): a dictionary containing a single locus from the STRchive json
        schema (dict): the JSON schema dictionary
    Returns:
        record (dict): the record with any fields that should be integers or floats converted to the correct type
    """
    for field, field_info in schema['properties'].items():
        if 'type' not in field_info:
            continue
        if field not in record:
            continue
        if record[field] is None:
            continue
        if 'integer' in field_info['type']:
            try:
                old = record[field]
                record[field] = int(record[field])
                if old != record[field]:
                    sys.stderr.write(f'ERROR: Updating {record['id']} {field} from {old} to {record[field]} (type: int) would result in a value change\n')
                    sys.exit(1)
            except ValueError:
                sys.stderr.write(f'WARNING: {record['id']} {field} value {record[field]} cannot be converted to integer. Skipping.\n')
        elif 'number' in field_info['type'] or 'float' in field_info['type']:
            try:
                old = record[field]
                record[field] = float(record[field])
                if old != record[field]:
                    sys.stderr.write(f'ERROR: Updating {record['id']} {field} from {old} to {record[field]} (type: float) would result in a value change\n')
                    sys.exit(1)
            except ValueError:
                sys.stderr.write(f'WARNING: {record['id']} {field} value {record[field]} cannot be converted to float. Skipping.\n')
    return record

def check_list_fields(record, list_fields = list_fields):
    """
    Args:
        record (dict): a dictionary containing a single locus from the STRchive json
        list_fields (list): a list of names of fields that should be lists
    Returns:
        record (dict): the record with any fields that should be lists converted to lists
    """
    for field in list_fields:
        try:
            old = record[field]
        except KeyError:
            record[field] = []
            continue
        if record[field] == "" or record[field] is None or record[field] == []:
            record[field] = [] #XXX need to decide if Null or empty list is preferred
        elif isinstance(record[field], str):
            if ";" in record[field]:
                record[field] = [x.strip() for x in record[field].split(';')]
            elif "," in record[field]:
                record[field] = [x.strip() for x in record[field].split(',')]
            else:
                record[field] = [record[field].strip()]
        
        if field in citation_fields:
            # Remove leading @
            record[field] = [x.strip('@') for x in record[field]]
            # Ensure citation lists are unique
            record[field] = unique_list(record[field])
            # Remove empty strings
            record[field] = [x for x in record[field] if x.split(':')[-1] != '']

        if old != record[field]:
            sys.stderr.write(f'Updating {record['id']} {field} from {old} to {record[field]}\n')
    return record

def lift_over(loci_data, ref_dir):
    #chainfile_t2t_url = "https://hgdownload.gi.ucsc.edu/hubs/GCA/009/914/755/GCA_009914755.4/liftOver/hg38-chm13v2.over.chain.gz"
    #chainfile_t2t_url = "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/grch38-chm13v2.chain"
    chainfile_t2t_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHs1.over.chain.gz"
    #chainfile_t2t_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToGCA_009914755.4.over.chain.gz"
    chainfile_t2t = f"{ref_dir}/{os.path.basename(chainfile_t2t_url)}"
    # If directory doesn't exist, create it
    if not os.path.isdir(ref_dir):
        os.makedirs(ref_dir)
    # Check if chain file already exists and download it if not
    if not os.path.exists(chainfile_t2t):
        sys.stderr.write(f"Downloading chain file for T2T from {chainfile_t2t_url}\n")
        urllib.request.urlretrieve(chainfile_t2t_url, chainfile_t2t)

    lo_t2t = LiftOver(chainfile_t2t)

    # Load chain file for hg38 to hg19 conversion
    lo_hg38_to_hg19 = LiftOver('hg38', 'hg19')

    # Process each entry in the JSON
    for entry in loci_data:
        chrom = entry["chrom"]

        # Convert start and stop positions from hg38 to T2T
        converted_start_t2t = lo_t2t.convert_coordinate(chrom, entry["start_hg38"])
        converted_stop_t2t = lo_t2t.convert_coordinate(chrom, entry["stop_hg38"])

        # Convert start and stop positions from hg38 to hg19
        converted_start_hg19 = lo_hg38_to_hg19.convert_coordinate(chrom, entry["start_hg38"])
        converted_stop_hg19 = lo_hg38_to_hg19.convert_coordinate(chrom, entry["stop_hg38"])

        # Store results in the JSON
        if converted_start_t2t and converted_stop_t2t:
            if converted_start_t2t[0][0] != chrom or converted_stop_t2t[0][0] != chrom:
                sys.stderr.write(f"WARNING: Liftover is to a different chromosome for {entry['id']} {chrom} {converted_start_t2t[0][0]} {converted_stop_t2t[0][0]}\n")
            if converted_start_t2t[0][1] <= converted_stop_t2t[0][1]:
                entry["start_t2t"] = converted_start_t2t[0][1]
                entry["stop_t2t"] = converted_stop_t2t[0][1]
            else:
                sys.stderr.write(f"WARNING: Liftover is reverse complement for {entry['id']} {chrom}:{entry['start_hg38']}-{entry['stop_hg38']}\n")
                sys.stderr.write(f"T2T position {chrom}:{converted_start_t2t[0][1]}-{converted_stop_t2t[0][1]}\n")
                entry["start_t2t"] = converted_stop_t2t[0][1]
                entry["stop_t2t"] = converted_start_t2t[0][1]
        else:
            # Do any of the coordinates exist?
            min_pos = None
            max_pos = None
            for pos in range(entry["start_hg38"], entry["stop_hg38"]):
                converted_pos_t2t = lo_t2t.convert_coordinate(chrom, pos)
                if converted_pos_t2t:
                    if min_pos is None:
                        min_pos = converted_pos_t2t[0][1]
                        max_pos = converted_pos_t2t[0][1]
                    else:
                        min_pos = min(min_pos, converted_pos_t2t[0][1])
                        max_pos = max(max_pos, converted_pos_t2t[0][1])
            if min_pos and max_pos:
                sys.stderr.write(f"WARNING: Partial T2T coordinates found for {entry['id']} {chrom}:{min_pos}-{max_pos}\n")
                entry["start_t2t"] = min_pos
                entry["stop_t2t"] = max_pos
            else:
                sys.stderr.write(f"WARNING: No T2T coordinate found for {entry['id']} {chrom}:{pos}\n")

        if converted_start_hg19 and converted_stop_hg19:
            assert converted_start_hg19[0][0] == chrom
            assert converted_stop_hg19[0][0] == chrom
            if converted_start_hg19[0][1] <= converted_stop_hg19[0][1]:
                entry["start_hg19"] = converted_start_hg19[0][1]
                entry["stop_hg19"] = converted_stop_hg19[0][1]
            else:
                sys.stderr.write(f"WARNING: Liftover is reverse complement for {entry['id']} {chrom}:{entry['start_hg38']}-{entry['stop_hg38']}\n")
                sys.stderr.write(f"hg19 position {chrom}:{converted_start_hg19[0][1]}-{converted_stop_hg19[0][1]}\n")
                entry["start_hg19"] = converted_stop_hg19[0][1]
                entry["stop_hg19"] = converted_start_hg19[0][1]
        else:
            sys.stderr.write(f"WARNING: No hg19 coordinates found for {entry['id']} {chrom}:{entry['start_hg38']}-{entry['stop_hg38']}\n")

    return loci_data

def range_span(rows):
    """
    Args:
        rows (list): range rows from a locus's `ranges`
    Returns:
        list: [smallest min, largest max] across the rows (None at either end if any row is unbounded there), or [None, None] if no rows
    >>> range_span([{'range': [5, 30]}, {'range': [31, 40]}])
    [5, 40]
    >>> range_span([{'range': [600, None]}, {'range': [400, 2750]}])
    [400, None]
    >>> range_span([{'range': [None, 32]}, {'range': [12, 200]}])
    [None, 200]
    >>> range_span([])
    [None, None]
    """
    if not rows:
        return [None, None]
    mins = [r['range'][0] for r in rows]
    maxes = [r['range'][1] for r in rows]
    return [None if None in mins else min(mins), None if None in maxes else max(maxes)]

def derive_flat_ranges(record):
    """
    Fill the deprecated flat range fields (benign_*, intermediate_*, pathogenic_*) from `ranges`.
    Records without `ranges` are left unchanged.

    Rules:
    - Only rows that count the first pathogenic motif.
    - benign: span of Benign rows.
    - intermediate: span of Intermediate and Premutation rows.
    - pathogenic: span of Mendelian Pathogenic rows (any penetrance) for the main disease
      (first in disease_id), or all Mendelian Pathogenic rows if none name it. A locus with no
      Mendelian Pathogenic row uses its Risk or Modifier rows instead.

    Args:
        record (dict): a dictionary containing a single locus from the STRchive json
    Returns:
        record (dict): the record with the six flat range fields set

    >>> row = lambda cls, rng, motif=['CGG'], pheno=None, fw='Mendelian': {'framework': fw, 'allele_class': cls, 'penetrance': None, 'motif': motif, 'phenotype': pheno, 'range': rng}
    >>> flat = lambda r: [r[k] for k in ('benign_min', 'benign_max', 'intermediate_min', 'intermediate_max', 'pathogenic_min', 'pathogenic_max')]

    FMR1: premutation phenotypes are left out; Intermediate and Premutation are combined.
    >>> fmr1 = {'disease_id': 'FXS, FXTAS, POF1', 'pathogenic_motif_reference_orientation': ['CGG'], 'ranges': [
    ...     row('Benign', [5, 44]), row('Risk', [36, 54], pheno=['FXPOI'], fw='Risk'), row('Intermediate', [45, 54]),
    ...     row('Premutation', [55, 200]), row('Pathogenic', [55, 200], pheno=['FXPOI']),
    ...     row('Pathogenic', [55, 200], pheno=['FXTAS']), row('Pathogenic', [201, 2000], pheno=['FXS'])]}
    >>> flat(derive_flat_ranges(fmr1))
    [5, 44, 45, 200, 201, 2000]

    ATXN2: reduced penetrance is included.
    >>> atxn2 = {'disease_id': 'SCA2', 'pathogenic_motif_reference_orientation': ['CTG'], 'ranges': [
    ...     row('Benign', [14, 28], motif=['CTG']), row('Pathogenic', [33, 34], motif=['CTG'], pheno=['SCA2']),
    ...     row('Pathogenic', [35, 500], motif=['CTG'], pheno=['SCA2'])]}
    >>> flat(derive_flat_ranges(atxn2))
    [14, 28, None, None, 33, 500]

    RFC1: only rows counting the first pathogenic motif (AAGGG).
    >>> rfc1 = {'disease_id': 'CANVAS', 'pathogenic_motif_reference_orientation': ['AAGGG', 'ACAGG', 'AAAGG', 'CAGGG'], 'ranges': [
    ...     row('Benign', [11, 200], motif=['AAAAG']), row('Benign', [12, 200], motif=['AAGGG', 'ACAGG', 'CAGGG']),
    ...     row('Benign', [40, 1000], motif=['AAAGG']), row('Pathogenic', [400, 2750], motif=['AAGGG', 'ACAGG', 'CAGGG'], pheno=['CANVAS']),
    ...     row('Pathogenic', [600, None], motif=['AAAGG'], pheno=['CANVAS'])]}
    >>> flat(derive_flat_ranges(rfc1))
    [12, 200, None, None, 400, 2750]

    Risk-only locus: the pathogenic fields come from the Risk row.
    >>> flat(derive_flat_ranges({'disease_id': 'aFTLD-U', 'pathogenic_motif_reference_orientation': ['CAG'], 'ranges': [row('Risk', [190, 600], motif=['CAG'], pheno=['aFTLD-U'], fw='Risk')]}))
    [None, None, None, None, 190, 600]

    No ranges: unchanged.
    >>> derive_flat_ranges({'ranges': None, 'pathogenic_min': 5})['pathogenic_min']
    5
    """
    ranges = record.get('ranges')
    if ranges is None:
        return record
    motifs = record.get('pathogenic_motif_reference_orientation') or []
    main_motif = motifs[0] if motifs else None
    rows = [r for r in ranges if main_motif is None or main_motif in r['motif']]

    benign = range_span([r for r in rows if r['allele_class'] == 'Benign'])
    intermediate = range_span([r for r in rows if r['allele_class'] in ('Intermediate', 'Premutation')])

    pathogenic_rows = [r for r in rows if r['allele_class'] == 'Pathogenic' and r['framework'] == 'Mendelian']
    if pathogenic_rows:
        main_disease = (record.get('disease_id') or '').split(',')[0].strip()
        named = [r for r in pathogenic_rows if main_disease in (r.get('phenotype') or [])]
        pathogenic_rows = named or pathogenic_rows
    else:
        pathogenic_rows = [r for r in rows if r['allele_class'] in ('Risk', 'Modifier')]
    pathogenic = range_span(pathogenic_rows)

    record['benign_min'], record['benign_max'] = benign
    record['intermediate_min'], record['intermediate_max'] = intermediate
    record['pathogenic_min'], record['pathogenic_max'] = pathogenic
    return record

def parse_curations(curations_json):
    with open(curations_json, 'r') as curations_file:
        curations_data = json.load(curations_file)
        # Extract "Locus_ID" and "classification" for each record. If multiple records have the same "Locus_ID", keep all in a list.
        curation_dict = {}
        for x in curations_data:
            if x['Locus_ID'] not in curation_dict:
                curation_dict[x['Locus_ID']] = []
            curation_dict[x['Locus_ID']].append(x['classification'])
        return curation_dict

def main(json_fname, json_schema = None, curations_json = None, out_json = None, pause = 5, lit = None, liftover = False, ref_dir = "ref-data/"):
    LOCUS_WARNINGS.clear() # doctests run in the same process before main
    if out_json == json_fname:
        sys.stderr.write(f'WARNING: overwriting {json_fname} in {pause} seconds\n')
        sys.stderr.write('Press Ctrl+C to cancel\n')
        time.sleep(pause)
    else:
        sys.stderr.write(f'Writing {out_json}\n')

    if curations_json:
        curation_dict = parse_curations(curations_json)
        sys.stderr.write(f'Parsed {len(curation_dict)} curations from {curations_json}\n')
        #sys.stderr.write(f'All curations: {curation_dict}\n')

    # Check if file exists
    if not os.path.exists(json_fname):
        sys.stderr.write(f'Error: {json_fname} does not exist\n')
        sys.exit(1)
    # Read JSON file
    with open(json_fname, 'r') as json_file:
        data = json.load(json_file)
        submitted_data = copy.deepcopy(data) # as submitted, before any changes made here

        if lit:
            with open(lit, 'r') as lit_file:
                lit_data = json.load(lit_file)
                lit_dict = {x['id']: x for x in lit_data}
                for record in data:
                    if record['id'] in lit_dict:
                        record['references'] = lit_dict[record['id']]['references']
                        record['additional_literature'] = lit_dict[record['id']]['additional_literature']

        schema = None
        if json_schema is not None:
            with open(json_schema, 'r') as schema_file:
                schema = json.load(schema_file)

        canonical_motifs = []
        if schema is not None:
            canonical_motifs = get_canonical_motifs(schema)

        # Fixes to individual records
        for record in data:

            # If any field is missing, add it with value None
            if schema is not None:
                for field in schema['properties']:
                    if field not in record:
                        record[field] = None

            # Check if the field contains a string that should be a list
            record = check_list_fields(record)
            record = check_motif_orientation(record, canonical_motifs)
            # Calculate ref_copies from the coordinates, replacing the stored value
            ref_copies = check_ref_copies(record)
            # Report reference alleles outside the benign range, which suggests the coordinates need review
            check_ref_copies_thresholds(record, ref_copies)

            # Fill the deprecated flat range fields from ranges
            record = derive_flat_ranges(record)

            # Update disease association tags based on curations
            if curations_json:
                if record['id'] in curation_dict:
                    record['evidence'] = curation_dict[record['id']]
                    
        # Lift over coordinates
        if liftover:
            data = lift_over(data, ref_dir)

        # Sort records by gene name then id
        data = sorted(data, key = lambda x: (x['gene'], x['id']))

        # Make sure json is sorted within each record based on the schema order  
        if schema is not None:
            schema_order = list(schema['properties'].keys())
            def sort_record(record):
                return {key: record.get(key, None) for key in schema_order}
            data = [sort_record(record) for record in data]

            # Fix types based on schema
            for record in data:
                record = fix_type(record, schema)
        
        # Write JSON file
        with open(out_json, 'w') as out_json_file:
            options = jsbeautifier.default_options()
            options.indent_size = 2
            options.brace_style="expand"
            out_json_file.write(jsbeautifier.beautify(json.dumps(data, ensure_ascii=False), options))
            out_json_file.write('\n')

        # On GitHub Actions, show locus warnings as annotations on the pull request.
        # Only for the schema check, as the Snakefile also runs this script to add citations.
        # On pull requests, only loci the PR changes are annotated, so known warnings
        # don't appear on every unrelated PR. They are still written to stderr.
        if os.environ.get('GITHUB_ACTIONS') == 'true' and json_schema is not None:
            warnings = LOCUS_WARNINGS
            base_ref = os.environ.get('GITHUB_BASE_REF')
            if base_ref:
                base_records = load_base_records(json_fname, base_ref)
                if base_records is not None:
                    changed = changed_loci(base_records, submitted_data)
                    warnings = [w for w in LOCUS_WARNINGS if w[0] in changed]
            with open(out_json) as f:
                json_lines = f.read().splitlines()
            for annotation in github_annotations(json_lines, out_json, warnings):
                print(annotation)

if __name__ == '__main__':
    doctest.testmod()
    args = parse_args()
    if args.out is None:
        args.out = args.json
    main(args.json, args.schema, args.curations, args.out, args.pause, args.lit, args.liftover)