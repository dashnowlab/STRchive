import json
import sys
import re
import decimal
import jsbeautifier
from copy import deepcopy

def chrom_to_int(chrom):
    """
    Convert to int, such that order should be chr 1-22, X, Y, M
    :param chrom: chromosome name
    :return: chromosome number
    """
    chrom = chrom.strip('chr')
    if chrom == 'X':
        return 100
    elif chrom == 'Y':
        return 101
    elif chrom == 'M':
        return 102
    else:
        return int(chrom)

def remove_exponent(d):
    """
    >>> remove_exponent(5.00)
    Decimal('5')

    >>> remove_exponent(5.500)
    Decimal('5.5')

    >>> remove_exponent(10000.0)
    Decimal('10000')
    """
    d = decimal.Decimal(d)
    return d.quantize(decimal.Decimal(1)) if d == d.to_integral() else d.normalize()

def clean_loci(data, genome, required_fields=None):
    """Exclude incomplete entries. Warn about multiple nearby entries in same gene.
    :param data: list of dictionaries with STR data
    :param genome: genome build (hg19, hg38 or t2t)
    :param required_fields: catalog-specific fields that must be populated
    """
    if required_fields is None:
        required_fields = ['pathogenic_motif_reference_orientation', 'gene', 'id']

    keep_rows = []
    for row in data:
        complete = True
        for field in ['chrom', 'start_' + genome, 'stop_' + genome] + required_fields:
            if field not in row:
                raise ValueError(f'Missing field {field} in input file.')
            if row[field] is None or row[field] == '':
                sys.stderr.write(f'Missing value for field {field} in input file. Skipping {row["id"]}\n')
                complete = False
        if complete:
            keep_rows.append(row)

    # report multiple entries in same gene when the selected format uses genes
    if 'gene' in required_fields:
        genes = [row['gene'] for row in keep_rows]
        duplicates = ', '.join(set([x for x in genes if genes.count(x) > 1]))
        sys.stderr.write(f'Warning: multiple loci found in the same gene, keeping all: {duplicates}\n')

    return keep_rows

def add_flank_coordinates(row, genome = 'hg38'):
    """
    Get the start and stop coordinates of the flanking motif(s) in the locus structure. Only one of the motifs can be missing a count, the rest must have a count.

    example input

    "locus_structure": [
        {
        "motif": "CAG",
        "count": null,
        "type": "pathogenic_repeat"
        },
        {
        "motif": "CAACAG",
        "count": 1,
        "type": "interruption"
        },
        {
        "motif": "CCG",
        "count": 12,
        "type": "flank_repeat"
        }
    ]

    example output
        "locus_structure": [
        {
        "motif": "CAG",
        "count": null,
        "type": "pathogenic_repeat",
        "position": "chr1:100-200",
        "location": "internal",
        "length": 100
        },
        {
        "motif": "CAACAG",
        "count": 1,
        "type": "interruption",
        "position": "chr1:200-206",
        "location": "internal",
        "length": 6
        },
        {
        "motif": "CCG",
        "count": 12,
        "type": "flank_repeat",
        "position": "chr1:206-242",
        "location": "right",
        "length": 36
        }
    ]

    :param row: dictionary with STR data for a single locus
    :param genome: genome build (hg19, hg38 or T2T)
    :return: updated locus_structure with positions for each motif


    >>> add_flank_coordinates({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'locus_structure': []}, genome='hg38')
    []

    >>> add_flank_coordinates({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 1, 'type': 'flank_sequence'}, {'motif': 'CCG', 'count': 12, 'type': 'flank_repeat'}]}, genome='hg38')
    [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat', 'length': 100, 'location': 'internal', 'start_hg38': 100, 'stop_hg38': 200}, {'motif': 'CAACAG', 'count': 1, 'type': 'flank_sequence', 'length': 6, 'location': 'right', 'start_hg38': 200, 'stop_hg38': 206}, {'motif': 'CCG', 'count': 12, 'type': 'flank_repeat', 'length': 36, 'location': 'right', 'start_hg38': 206, 'stop_hg38': 242}]

    Interruptions are within the locus and descriptive only, so they don't change the coordinates

    >>> add_flank_coordinates({'id': 'X', 'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'locus_structure': [{'motif': 'CGG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'AGG', 'count': 1, 'type': 'interruption'}]}, genome='hg38')
    [{'motif': 'CGG', 'count': None, 'type': 'pathogenic_repeat', 'length': 100, 'location': 'internal', 'start_hg38': 100, 'stop_hg38': 200}]

    Internal repeats are dropped, so the pathogenic repeat spans the whole locus (e.g. SCA37_DAB1)

    >>> add_flank_coordinates({'id': 'SCA37_DAB1', 'chrom': 'chr1', 'start_hg38': 57367043, 'stop_hg38': 57367121, 'locus_structure': [{'motif': 'AAAAT', 'count': 7, 'type': 'internal_repeat'}, {'motif': 'GAAAT', 'count': None, 'type': 'pathogenic_repeat'}]}, genome='hg38')
    [{'motif': 'GAAAT', 'count': None, 'type': 'pathogenic_repeat', 'length': 78, 'location': 'internal', 'start_hg38': 57367043, 'stop_hg38': 57367121}]
    
    """

    if len(row['locus_structure']) == 0:
        # No locus structure, return empty list
        return []

    # Internal repeats and interruptions are dropped, so the pathogenic repeat spans the full STRchive coordinates.
    # They describe sequence within the locus (e.g. AAAAT in SCA37_DAB1), and the pathogenic motif is often
    # an insertion within that repeat, so its position can't be inferred from them.
    new_locus_structure = [deepcopy(x) for x in row['locus_structure'] if x['type'] not in ('internal_repeat', 'interruption')]

    # Locus structure includes:
    # - pathogenic_repeat: unknown size, inside the STRchive coordinates - the ref size can be inferred from the coordinates of everything else
    # - internal_repeat: defined count, inside the STRchive coordinates. Not used for coordinates (see above)
    # - interruption: defined count, inside the STRchive coordinates. Not used for coordinates (see above)
    # - flank_repeat: defined count, OUTSIDE the STRchive coordinates - can be left or right flanks (determined from the order)
    # - flank_sequence: non-repetitive sequence, OUTSIDE the STRchive coordinates, placed by order like flank_repeat
    #   (e.g. HD_HTT: (CAG)n then CAACAG then (CCG)n, where only the CAG tract is within the coordinates)
    # The logic:
    # - Calculate the total length of the STR region by adding the left and right flank lengths if applicable
    # - For each motif in the locus structure:
    #   - If it's a pathogenic_repeat, we can't determine its length yet
    #   - If it's a flank_repeat or flank_sequence, we use its count to determine its length,
    #     and its order (before or after the pathogenic repeat) to determine if it's on the left or right flank

    internal_length = row['stop_' + genome] - row['start_' + genome]
    pathogenic_repeat_found = False
    for struct_dict in new_locus_structure:
        if struct_dict['type'] == 'pathogenic_repeat' and struct_dict['count'] is None: # Do I need to assume it is none?
            pathogenic_repeat_found = True
            struct_dict['length'] = struct_dict['count']
            struct_dict['location'] = 'internal'
        elif struct_dict['type'] in ('flank_repeat', 'flank_sequence'):
            struct_dict['length'] = len(struct_dict['motif']) * struct_dict['count']
            if pathogenic_repeat_found:
                # Add to right flank
                struct_dict['location'] = 'right'
            else:
                # Add to left flank
                struct_dict['location'] = 'left'
        else:
            # Error case: if a motif is not a main repeat and has no count, it should not be in the locus structure
            raise ValueError(f"Motif {struct_dict['motif']} type is not defined. Please check the input data.")

    # Check if more than one unknown length is present
    known_lengths = [struct_dict['length'] for struct_dict in new_locus_structure if struct_dict['location'] == 'internal']
    left_flank = sum([struct_dict['length'] for struct_dict in new_locus_structure if struct_dict['location'] == 'left'])
    right_flank = sum([struct_dict['length'] for struct_dict in new_locus_structure if struct_dict['location'] == 'right'])
    if known_lengths.count(None) > 1:
        raise ValueError(f"Multiple unknown lengths found in locus structure for {row['id']}. Please check the input data.")
    unknown_length = internal_length - sum([x for x in known_lengths if x is not None])
    if unknown_length < 0:
        raise ValueError(f"Total length of locus structure for {row['id']} is {-unknown_length} less than the sum of known lengths. Please check the input data.")

    # Iterate over the new locus structure again and add coordinates
    this_start = row['start_' + genome] - left_flank
    for struct_dict in new_locus_structure:
        if struct_dict['length'] is None:
            struct_dict['length'] = unknown_length
        this_stop = this_start + struct_dict['length']
        struct_dict['start_' + genome] = this_start
        struct_dict['stop_' + genome] = this_stop
        this_start = this_stop
    
    # Check that the end coordinate of the last item matches the right flank
    if this_start != row['stop_' + genome] + right_flank:
        raise ValueError(f"End coordinate of last item in locus structure for {row['id']} does not match right flank. Probably a logic error.")

    return new_locus_structure

def trgt_catalog(row, genome = 'hg38', struc_type = 'default'):
    r"""
    :param row: dictionary with STR data for a single locus
    :param genome: genome build (hg19, hg38 or T2T)
    :param struc_type: options: 'motif', 'default' or 'none'. If 'motif', use pathogenic_motif_reference_orientation as locus structure. If 'default', use <TR>. If 'none', do not include locus structure.
    :return: TRGT format catalog string

    >>> trgt_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'period': 3, 'pathogenic_motif_reference_orientation': ['CAG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [], 'reference_motif_reference_orientation': ['CAG'], 'benign_motif_reference_orientation': [], 'unknown_motif_reference_orientation': []})
    'chr1\t100\t200\tID=myid;MOTIFS=CAG;STRUC=<TR>'

    >>> trgt_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'period': 3, 'pathogenic_motif_reference_orientation': ['CAG', 'CCG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [], 'reference_motif_reference_orientation': ['CAG'], 'benign_motif_reference_orientation': [], 'unknown_motif_reference_orientation': []})
    'chr1\t100\t200\tID=myid;MOTIFS=CAG,CCG;STRUC=<TR>'

    >>> trgt_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'period': 3, 'pathogenic_motif_reference_orientation': ['CAG', 'CCG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 1, 'type': 'flank_sequence'}, {'motif': 'CCG', 'count': 12, 'type': 'internal_repeat'}], 'reference_motif_reference_orientation': ['CAG'], 'benign_motif_reference_orientation': [], 'unknown_motif_reference_orientation': []})
    'chr1\t100\t206\tID=myid;MOTIFS=CAG,CCG;STRUC=<TR>'
    
    >>> trgt_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'period': 3, 'pathogenic_motif_reference_orientation': ['CAG', 'CCG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 1, 'type': 'flank_sequence'}, {'motif': 'CCG', 'count': 12, 'type': 'flank_repeat'}], 'reference_motif_reference_orientation': ['CAG'], 'benign_motif_reference_orientation': [], 'unknown_motif_reference_orientation': []})
    'chr1\t100\t242\tID=myid;MOTIFS=CAG,CCG;STRUC=<TR>'

    >>> trgt_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'period': 3, 'pathogenic_motif_reference_orientation': ['CAGG'], 'gene': 'CNBP', 'id': 'DM2_CNBP', 'locus_structure': [{'motif': 'CAGG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAGA', 'count': 10, 'type': 'flank_repeat'}, {'motif': 'CA', 'count': 5, 'type': 'flank_repeat'}], 'reference_motif_reference_orientation': [], 'benign_motif_reference_orientation': [], 'unknown_motif_reference_orientation': []}, struc_type='motif')
    'chr1\t100\t250\tID=DM2_CNBP;MOTIFS=CAGG,CAGA,CA;STRUC=(CAGG)n(CAGA)10(CA)5'

    >>> trgt_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'period': 3, 'pathogenic_motif_reference_orientation': ['CAG', 'CCG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [], 'reference_motif_reference_orientation': ['CAG'], 'benign_motif_reference_orientation': [], 'unknown_motif_reference_orientation': []})
    'chr1\t100\t200\tID=myid;MOTIFS=CAG,CCG;STRUC=<TR>'
    """

    locus_structure = add_flank_coordinates(row, genome)

    start = row['start_' + genome]
    stop = row['stop_' + genome]
    struc = ''
    motifs = []

    if len(locus_structure) > 0:
        for struct_dict in locus_structure:
            # Extend start and end coordinates if needed
            start = min(start, struct_dict['start_' + genome])
            stop = max(stop, struct_dict['stop_' + genome])

            if struct_dict['type'] == 'flank_sequence':
                # non-repetitive flanking sequence is a literal in the structure, not a motif
                struc += struct_dict['motif'] * struct_dict['count']
                continue
            motifs.append(struct_dict['motif'])
            if struct_dict['count'] is None:
                struc += f"({struct_dict['motif']})n"
            else:
                struc += f"({struct_dict['motif']}){struct_dict['count']}"

    else: # should just do this always?
        for motif in row['pathogenic_motif_reference_orientation']:
            motif = motif.strip() # remove leading and trailing whitespace
            struc += f'({motif})n'
            motifs.append(motif)
    if row['gene'] == 'RFC1':
        struc = '<RFC1>' # special case for RFC1 coded as HMM by TRGT. May be removed in future versions of TRGT.
    # unique motifs mainitaining order

    if struc_type == 'motif':
        full_struc = f";STRUC={struc}"
    elif struc_type == 'default':
        # Add all motifs with known function
        for motif_field in ['pathogenic_motif_reference_orientation', 'reference_motif_reference_orientation', 'benign_motif_reference_orientation']:
            motifs.extend(row[motif_field])
        motifs = list(dict.fromkeys(motifs)) # remove duplicates
        full_struc = ';STRUC=<TR>'
    elif struc_type == 'none':
        full_struc = ''
    else:
        raise ValueError(f'Unknown structure type: {struc_type}. Expected motif, default or none.')

    motifs = list(dict.fromkeys(motifs))
    definition = f"{row['chrom']}\t{start}\t{stop}\tID={row['id']};MOTIFS={','.join(motifs)}{full_struc}"

    return definition

def atarva_catalog(row, genome = 'hg38'):
    r"""
    :param row: dictionary with STR data for a single locus
    :param genome: genome build (hg19, hg38 or T2T)
    :return: atarva format catalog string which is a modified BED format with fields: chrom start stop motif motif_len [id]

    Note, compound loci will be split into multiple entries, one for each motif. Overlapping loci are okay.
    For loci with multiple pathogenic motifs, only the first motif will be used. Atarva does motif decomposition, so alternate motifs should be detected by the caller.

    >>> atarva_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38')
    'chr1\t100\t200\tCAG\t3\tmyid'

    >>> atarva_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['AAGGG', 'ACAGG'], 'locus_structure': [], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38')
    'chr1\t100\t200\tAAGGG\t5\tmyid'

    >>> atarva_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 2, 'type': 'flank_repeat'}, {'motif': 'CCG', 'count': 3, 'type': 'flank_repeat'}], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38')
    'chr1\t100\t200\tCAG\t3\tmyid\nchr1\t200\t212\tCAACAG\t6\tmyid_flank\nchr1\t212\t221\tCCG\t3\tmyid_flank'

    >>> atarva_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 6, 'type': 'flank_repeat'}, {'motif': 'CCG', 'count': 3, 'type': 'flank_repeat'}], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38')
    'chr1\t100\t200\tCAG\t3\tmyid\nchr1\t200\t236\tCAACAG\t6\tmyid_flank\nchr1\t236\t245\tCCG\t3\tmyid_flank'
    """

    bed_string = ''
    for record in repeat_bed_records(row, genome):
        bed_string += '\t'.join(str(value) for value in record) + '\n'

    return bed_string.rstrip('\n')

def repeat_bed_records(row, genome='hg38'):
    """Return Atarva BED records as structured fields for one locus."""
    locus_structure = add_flank_coordinates(row, genome)
    records = []

    if len(locus_structure) > 0:
        for struct_dict in locus_structure:
            motif = struct_dict['motif']
            motif_len = len(motif)
            start = struct_dict['start_' + genome]
            stop = struct_dict['stop_' + genome]
            if struct_dict['type'] == 'pathogenic_repeat':
                records.append([row['chrom'], start, stop, motif, motif_len, row['id']])
            elif struct_dict['type'] == 'flank_sequence':
                # non-repetitive flanking sequence is not genotyped
                continue
            else:
                records.append([row['chrom'], start, stop, motif, motif_len, f"{row['id']}_flank"])
    else:
        motif = row['pathogenic_motif_reference_orientation'][0]
        motif_len = len(motif)
        records.append([
            row['chrom'],
            int(row['start_' + genome]),
            int(row['stop_' + genome]),
            motif,
            motif_len,
            row['id'],
        ])

    return records

def longtr_catalog(row, genome = 'hg38'):
    r"""
    :param row: dictionary with STR data for a single locus
    :param genome: genome build (hg19, hg38 or T2T)
    :return: LongTR format catalog string

    Note, LongTR uses 1-based coordinates (i.e. is non-standard BED format)
    """
    start = int(row['start_' + genome]) + 1
    stop = int(row['stop_' + genome])
    motifs = row['pathogenic_motif_reference_orientation'] + row['benign_motif_reference_orientation'] + row['reference_motif_reference_orientation']
    # remove duplicates
    motifs = list(dict.fromkeys([x.strip() for x in motifs]))
    motifs_string = ','.join(motifs)

    definition = f"{row['chrom']}\t{start}\t{stop}\t{motifs_string}\t{row['id']}"

    return definition

def strkit_catalog(row, genome='hg38'):
    """Return a STRkit locus record with a stable locus ID.

    STRkit uses 0-based, half-open coordinates and requires the motif
    description to be the final tab-separated field.

    >>> strkit_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'id': 'myid', 'pathogenic_motif_reference_orientation': ['CAG']}).split(chr(9))
    ['chr1', '100', '200', 'ID=myid;MOTIF=CAG']
    """
    return '\t'.join([
        row['chrom'],
        str(int(row['start_' + genome])),
        str(int(row['stop_' + genome])),
        f"ID={row['id']};MOTIF={row['pathogenic_motif_reference_orientation'][0]}",
    ])

def expansionhunter_catalog(row, genome):
    """Return an ExpansionHunter locus-specification record.

    ReferenceRegion coordinates are 0-based and half-open. For compound loci,
    ReferenceRegion and VariantType are arrays aligned to repeat components in
    LocusStructure, as defined by ExpansionHunter.

    >>> expansionhunter_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [], 'id': 'myid'}, 'hg38')
    {'LocusId': 'myid', 'LocusStructure': '(CAG)*', 'ReferenceRegion': 'chr1:100-200', 'VariantType': 'Repeat'}

    >>> expansionhunter_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 1, 'type': 'flank_sequence'}, {'motif': 'CCG', 'count': 3, 'type': 'flank_repeat'}], 'id': 'myid'}, 'hg38')
    {'LocusId': 'myid', 'LocusStructure': '(CAG)*CAACAG(CCG)*', 'ReferenceRegion': ['chr1:100-200', 'chr1:206-215'], 'VariantType': ['Repeat', 'Repeat']}
    """
    locus_structure = add_flank_coordinates(row, genome)
    locus_dict = {'LocusId': row['id']}

    if len(locus_structure) == 0:
        locus_dict['LocusStructure'] = f"({row['pathogenic_motif_reference_orientation'][0]})*"
        locus_dict['ReferenceRegion'] = f"{row['chrom']}:{row['start_' + genome]}-{row['stop_' + genome]}"
        locus_dict['VariantType'] = 'Repeat'
        return locus_dict

    structure_parts = []
    reference_regions = []
    variant_types = []
    for struct_dict in locus_structure:
        motif = struct_dict['motif']
        if struct_dict['type'] == 'flank_sequence':
            structure_parts.append(motif * struct_dict['count'])
            continue

        structure_parts.append(f'({motif})*')
        reference_regions.append(f"{row['chrom']}:{struct_dict['start_' + genome]}-{struct_dict['stop_' + genome]}")
        variant_types.append('Repeat')

    locus_dict['LocusStructure'] = ''.join(structure_parts)
    locus_dict['ReferenceRegion'] = reference_regions[0] if len(reference_regions) == 1 else reference_regions
    locus_dict['VariantType'] = variant_types[0] if len(variant_types) == 1 else variant_types
    return locus_dict

def stranger_catalog(row, genome = 'hg38'):
    r"""
    :param row: dictionary with STR data for a single locus
    :param genome: genome build (hg19, hg38 or T2T)
    :return: STRanger format catalog dictionary for a single locus

    Note, the stranger catalog is similar to the ExpansionHunter catalog and in some cases they are used for both purposes.
    However, the STRanger catalog is for annotation, and in this case is designed to be used with long-read genotype data.
    It is critical that the start coordinates of the stranger catalog match the start coordinates of the catalog used for genotyping.
    For this reason, no flanking coordinates are added to the locus structure.

    Example from STRanger:
    {
        "LocusId": "ABCD3",
        "HGNCId": 67,                     # Currently not implemented
        "InheritanceMode": "AD",
        "DisplayRU": "CCG",
        "LocusStructure": "(CCG)*",
        "ReferenceRegion": "1:94418422-94418444",
        "VariantType": "Repeat",
        "Disease": "OPDM",
        "NormalMax": 50,
        "PathologicMin": 118
    },
    {
        "LocusId": "FXN",
        "HGNCId": 3951,
        "InheritanceMode": "AR",
        "DisplayRU": "GAA",
        "SourceDisplay": "GeneReviews Internet 2019-11-07",
        "Source": "GeneReviews",
        "SourceId": "NBK535148",
        "LocusStructure": "(A)*(GAA)*",
        "ReferenceRegion": "chr9:69037286-69037304",
        "VariantId": "FXN",
        "VariantType": "Repeat",
        "Disease": "FRDA",
        "NormalMax": 35,
        "PathologicMin": 51,
        "PathologicRegion": "chr9:69037286-69037304"
    },

    # >>> stranger_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [], 'benign_max': 5, 'pathogenic_min': 10, 'inheritance': 'AD', 'disease_id': 'disease_id', 'disease': 'Disease Name', 'year': 2023}, genome='hg38')
    # {'LocusId': 'myid', 'ReferenceRegion': 'chr1:100-200', 'LocusStructure': '(CAG)*', 'VariantType': 'Repeat', 'HGNCId': None, 'InheritanceMode': 'AD', 'DisplayRU': 'CAG', 'Disease': 'disease_id', 'NormalMax': 5, 'PathologicMin': 10, 'Gene': 'mygene'}

    # >>> stranger_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'gene': 'mygene', 'id': 'myid', 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CAACAG', 'count': 1, 'type': 'flank_sequence'}, {'motif': 'CCG', 'count': 3, 'type': 'flank_repeat'}], 'benign_max': 5, 'pathogenic_min': 10, 'inheritance': 'AD', 'disease_id': 'disease_id', 'disease': 'Disease Name', 'year': 2023}, genome='hg38')
    # {'LocusId': 'myid', 'ReferenceRegion': ['chr1:100-200', 'chr1:206-215'], 'LocusStructure': '(CAG)*CAACAG(CCG)*', 'VariantType': ['Repeat', 'Repeat'], 'VariantId': ['myid', 'myid_CCG'], 'PathologicRegion': 'chr1:100-200', 'HGNCId': None, 'InheritanceMode': 'AD', 'DisplayRU': 'CAG', 'Disease': 'disease_id', 'NormalMax': 5, 'PathologicMin': 10, 'Gene': 'mygene'}
    """

    locus_structure = add_flank_coordinates(row, genome)

    locus_dict = {}

    # Required/standard fields from ExpansionHunter:
    locus_dict['LocusId'] = row['id']
    locus_dict['ReferenceRegion'] = []
    if len(locus_structure) > 0:
        locus_dict['LocusStructure'] = ''
        locus_dict['VariantType'] = []
        locus_dict['VariantId'] = [] # used to store the ID of the variant, e.g. myid_CCG for the CCG motif in the locus structure
        for struct_dict in locus_structure:
            
            if struct_dict['type'] == 'flank_sequence':
                locus_dict['LocusStructure'] += f"{struct_dict['motif']*struct_dict['count']}" # flanking sequence is included in the structure but not in the variant list
            else:
                locus_dict['ReferenceRegion'].append(f"{row['chrom']}:{struct_dict['start_' + genome]}-{struct_dict['stop_' + genome]}") # 0-based coordinates
                locus_dict['LocusStructure'] += f"({struct_dict['motif']})*"
                locus_dict['VariantType'].append('Repeat')
                if struct_dict['type'] == 'pathogenic_repeat':
                    locus_dict['VariantId'].append(row['id'])
                    locus_dict['PathologicRegion'] = f"{row['chrom']}:{struct_dict['start_' + genome]}-{struct_dict['stop_' + genome]}"
                else:
                    locus_dict['VariantId'].append(f"{row['id']}_{struct_dict['motif']}")
    else:
        locus_dict['ReferenceRegion'] = f"{row['chrom']}:{row['start_' + genome]}-{row['stop_' + genome]}" # 0-based coordinates
        locus_dict['LocusStructure'] = f"({row['pathogenic_motif_reference_orientation'][0]})*" # Just use the first pathogenic motif for the structure
        locus_dict['VariantType'] = 'Repeat'

    # Fields used by STRanger:
    locus_dict['HGNCId'] = None # Currently not implemented, would require mapping of gene names to HGNC IDs
    locus_dict['InheritanceMode'] = row['inheritance']
    locus_dict['DisplayRU'] = row['pathogenic_motif_reference_orientation'][0] # use first pathogenic motif for display
    locus_dict['Disease'] = row['disease_id'] # disease ID
    

    # Do some special handling for missing values and unusual cases:
    # If both pathogenic min and benign max are missing, skip the locus
    if row['pathogenic_min'] is None and row['benign_max'] is None:
        return None

    # If normal max is missing, set it to pathogenic min - 1
    if row['benign_max'] is None:
        locus_dict['NormalMax'] = row['pathogenic_min'] - 1
    else:
        locus_dict['NormalMax'] = row['benign_max']

    # If pathogenic min is <= benign max or missing, set pathologic min to benign max + 1
    if row['pathogenic_min'] is None or row['pathogenic_min'] <= locus_dict['NormalMax']:
        locus_dict['PathologicMin'] = locus_dict['NormalMax'] + 1
    else:
        locus_dict['PathologicMin'] = row['pathogenic_min']

    # Optional extra fields:
    locus_dict['Gene'] = row['gene']

    return locus_dict

def straglr_catalog(row, genome = 'hg38', format = 'default'):
    r"""
    :param row: dictionary with STR data for a single locus
    :param genome: genome build (hg19, hg38 or T2T)
    :param format: options: 'default' or 'wf-human-variation'. If 'default', use chrom, start, stop, motif. If 'wf-human-variation', use chrom, start, stop, motif, gene, id.
    :return: straglr format catalog string which is a modified BED format with fields: chrom start stop motif [gene id]

    Example format:
    https://github.com/epi2me-labs/wf-human-variation/blob/master/data/wf_str_repeats.bed

    chr1	149390802	149390841	GGC	NOTCH2NLC	NOTCH2NLC
    chr2	190880872	190880920	GCA	GLS	GLS
    chr3	63912684	63912714	GCA	ATXN7	ATXN7

    >>> straglr_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CCG', 'count': 10, 'type': 'flank_repeat'}, {'motif': 'CAA', 'count': 10, 'type': 'flank_repeat'}], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38')
    'chr1\t100\t200\tCAG\nchr1\t200\t230\tCCG\nchr1\t230\t260\tCAA'

    >>> straglr_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CCG', 'count': 10, 'type': 'flank_repeat'}, {'motif': 'CAA', 'count': 10, 'type': 'flank_repeat'}], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38')
    'chr1\t100\t200\tCAG\nchr1\t200\t230\tCCG\nchr1\t230\t260\tCAA'

    >>> straglr_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'pathogenic_motif_reference_orientation': ['CAG'], 'locus_structure': [{'motif': 'CAG', 'count': None, 'type': 'pathogenic_repeat'}, {'motif': 'CCG', 'count': 10, 'type': 'flank_repeat'}, {'motif': 'CAA', 'count': 10, 'type': 'flank_repeat'}], 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': 10, 'inheritance': 'AD', 'disease': 'Disease Name'}, 'hg38', format='wf-human-variation')
    'chr1\t100\t200\tCAG\tmyid\tmyid\nchr1\t200\t230\tCCG\tmyid\tmyid_CCG\nchr1\t230\t260\tCAA\tmyid\tmyid_CAA'
    """

    # Do some special handling for missing values and unusual cases:
    # If both pathogenic min and benign max are missing, skip the locus
    if row['pathogenic_min'] is None and row['benign_max'] is None:
        return None
    
    bed_list = []
    # Use the same approach as atarva_catalog, but only return the first 4 columns (chrom, start, stop)
    atarva_list = repeat_bed_records(row, genome)
    if format == 'default':
        for bed_row in atarva_list:
            bed_list.append('\t'.join(str(value) for value in bed_row[0:4]))
    elif format == 'wf-human-variation':
        for bed_row in atarva_list:
            motif = bed_row[3]
            record_id = bed_row[5].replace('_flank', f'_{motif}')
            bed_list.append('\t'.join(str(value) for value in bed_row[0:4] + [row['id'], record_id]))
    else:
        raise ValueError(f'Unknown format: {format}. Expected default or wf-human-variation.')

    bed_string = '\n'.join(bed_list)

    return bed_string

def extended_bed(row, fields = [], genome = 'hg38'):
    r"""
    :param row: dictionary with STR data for a single locus
    :param fields: list of fields to include in the extended BED format beyond chrom, start, stop
    :param genome: genome build (hg19, hg38 or T2T)
    :return: BED format catalog string

    >>> extended_bed({'chrom': 'chr1', 'start_hg38': '100', 'stop_hg38': '200', 'pathogenic_motif_reference_orientation': 'CAG', 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': '10', 'inheritance': 'AD', 'disease': 'Disease Name'}, ['id', 'gene', 'pathogenic_motif_reference_orientation', 'pathogenic_min', 'inheritance', 'disease'])
    'chr1\t100\t200\tmyid\tmygene\tCAG\t10\tAD\tDisease Name'

    >>> extended_bed({'chrom': 'chr1', 'start_hg38': '100', 'stop_hg38': '200', 'pathogenic_motif_reference_orientation': 'CAG', 'gene': 'mygene', 'id': 'myid', 'pathogenic_min': '10', 'inheritance': 'AD', 'disease': 'Disease Name'})
    'chr1\t100\t200'
    """
    start = int(row['start_' + genome])
    stop = int(row['stop_' + genome])

    bed_string = f"{row['chrom']}\t{start}\t{stop}"
    if len(fields) > 0:
        for field in fields:
            value = row[field]
            if isinstance(value, list):
                value = ','.join(value)
            if isinstance(value, float):
                value = remove_exponent(value)
            # ensure field does not contain tabs
            if isinstance(value, str) and '\t' in value:
                raise ValueError(f'Tab character found in field {field} value: {value}')
            bed_string += f"\t{value}" 
    return bed_string

EVIDENCE_COLORS = {
    'Definitive': '0,128,0',
    'Strong': '64,160,0',
    'Moderate': '0,0,200',
    'Limited': '230,145,0',
    'Provisional': '128,128,128',
    'Disputed': '200,0,0',
    'Refuted': '128,0,0',
}

def ucsc_catalog(row, genome='hg38'):
    """Return a UCSC BED16 record for one STRchive locus.

    The first nine fields are BED9. The remaining seven match strchive.as.

    >>> ucsc_catalog({'chrom': 'chr1', 'start_hg38': 100, 'stop_hg38': 200, 'id': 'myid', 'gene_strand': '+', 'gene': 'MYGENE', 'reference_motif_reference_orientation': ['CAG'], 'pathogenic_motif_reference_orientation': ['CAG'], 'pathogenic_min': 10, 'inheritance': ['AD'], 'disease': 'Disease Name', 'evidence': ['Definitive']}).split(chr(9))
    ['chr1', '100', '200', 'myid', '0', '+', '100', '200', '0,128,0', 'MYGENE', 'CAG', 'CAG', '10', 'AD', 'Disease Name', 'Definitive']
    """
    start = int(row['start_' + genome])
    stop = int(row['stop_' + genome])
    pathogenic_min = '.' if row['pathogenic_min'] is None else row['pathogenic_min']
    fields = [
        row['chrom'],
        start,
        stop,
        row['id'],
        0,
        row['gene_strand'],
        start,
        stop,
        EVIDENCE_COLORS[row['evidence'][0]],
        row['gene'],
        ','.join(row['reference_motif_reference_orientation']),
        ','.join(row['pathogenic_motif_reference_orientation']),
        pathogenic_min,
        ','.join(row['inheritance']),
        row['disease'],
        ','.join(row['evidence']),
    ]
    return '\t'.join(str(value) for value in fields)

default_fields = ','.join(['id', 'gene', 'reference_motif_reference_orientation', 'pathogenic_motif_reference_orientation', 'pathogenic_min', 'inheritance', 'disease'])

def format_json_catalog(loci):
    """Format JSON like the historical jsbeautifier configuration."""
    options = jsbeautifier.default_options()
    options.indent_size = 2
    options.brace_style = 'expand'
    return jsbeautifier.beautify(json.dumps(loci, ensure_ascii=False), options)

def write_catalog(output, data, genome, catalog, fields):
    """Write catalog records using the output settings declared in a registry entry."""
    entries = []
    serializer_kwargs = catalog.get('serializer_kwargs', {})
    for row in data:
        if catalog.get('uses_fields'):
            entry = catalog['serializer'](row, fields, genome)
        else:
            entry = catalog['serializer'](row, genome, **serializer_kwargs)
        if entry is not None:
            entries.append(entry)

    if catalog['output_type'] == 'json':
        output = output if output.endswith('.json') else output + '.json'
        with open(output, 'w') as out_file:
            out_file.write(format_json_catalog(entries))
            out_file.write('\n')
        return

    header = catalog.get('header')
    with open(output, 'w') as out_file:
        if header is not None:
            out_file.write(header(fields) + '\n')
        for entry in entries:
            out_file.write(entry + '\n')

CATALOG_FORMATS = {
    'trgt': {
        'serializer': trgt_catalog,
        'output_type': 'text',
        'required_fields': ['pathogenic_motif_reference_orientation', 'reference_motif_reference_orientation', 'benign_motif_reference_orientation', 'gene', 'id', 'locus_structure'],
    },
    'atarva': {
        'serializer': atarva_catalog,
        'output_type': 'text',
        'header': lambda fields: '#' + '\t'.join(['chrom', 'start', 'stop', 'motif', 'motif_len', 'id']),
        'required_fields': ['pathogenic_motif_reference_orientation', 'id', 'locus_structure'],
    },
    'longtr': {
        'serializer': longtr_catalog,
        'output_type': 'text',
        'required_fields': ['pathogenic_motif_reference_orientation', 'benign_motif_reference_orientation', 'reference_motif_reference_orientation', 'id'],
    },
    'strkit': {
        'serializer': strkit_catalog,
        'output_type': 'text',
        'required_fields': ['pathogenic_motif_reference_orientation', 'id'],
    },
    'expansionhunter': {
        'serializer': expansionhunter_catalog,
        'output_type': 'json',
        'required_fields': ['pathogenic_motif_reference_orientation', 'id', 'locus_structure'],
    },
    'stranger': {
        'serializer': stranger_catalog,
        'output_type': 'json',
        'required_fields': ['pathogenic_motif_reference_orientation', 'id', 'locus_structure', 'inheritance', 'disease_id', 'gene'],
    },
    'straglr': {
        'serializer': straglr_catalog,
        'serializer_kwargs': {'format': 'wf-human-variation'},
        'output_type': 'text',
        'required_fields': ['pathogenic_motif_reference_orientation', 'id', 'locus_structure'],
    },
    'bed': {
        'serializer': extended_bed,
        'output_type': 'text',
        'header': lambda fields: '#' + '\t'.join(['chrom', 'start', 'stop'] + fields),
        'required_fields': [],
        'uses_fields': True,
    },
    'ucsc': {
        'serializer': ucsc_catalog,
        'output_type': 'text',
        'required_fields': ['id', 'gene_strand', 'gene', 'reference_motif_reference_orientation', 'pathogenic_motif_reference_orientation', 'inheritance', 'disease', 'evidence'],
    },
}

def main(input: str, output: str, *, format: str = 'TRGT', genome: str = 'hg38', cols: str = default_fields):
    """
    :param input: STRchive database file name in JSON format
    :param output: Output file name in bed format
    :param genome: Genome build: hg19, hg38, T2T (also accepted: chm13, chm13-T2T, T2T-CHM13)
    :param format: Variant caller catalog file format or BED format (TRGT, atarva, LongTR, STRkit, ExpansionHunter, straglr, stranger, UCSC, or BED)
    :param cols: Comma separated list of columns to include in the extended BED format beyond chrom,start,stop (no spaces in list). Can be any valid STRchive json field.
    """

    genome = genome.lower()
    if genome not in ['hg19', 'hg38', 't2t', 'chm13', 'chm13-t2t', 't2t-chm13']:
        raise ValueError(f'Unknown genome build: {genome}\nExpected hg19, hg38, T2T, chm13, chm13-T2T or T2T-chm13.')
    if genome in ['chm13', 'chm13-t2t', 't2t-chm13']:
        genome = 't2t'

    if input.lower().endswith('.json'):
        with open(input, 'r') as json_file:
            data = json.load(json_file)    
    else:
        raise ValueError(f'Unknown input file extension: {input} \nExpected .json')

    catalog_name = format.lower()
    catalog = CATALOG_FORMATS.get(catalog_name)
    if catalog is None:
        available_formats = ', '.join(CATALOG_FORMATS)
        raise ValueError(f'Unknown output file format: {format}. Expected one of: {available_formats}.')

    fields = cols
    if fields != default_fields and catalog_name != 'bed':
        raise ValueError('Fields option is only available for BED format output.')

    fields_list = fields.split(',')
    data = clean_loci(data, genome, catalog['required_fields'])

    # sort by chromosome and start position
    data = sorted(data, key = lambda x: (chrom_to_int(x['chrom']), int(x['start_' + genome])))
    write_catalog(output, data, genome, catalog, fields_list)

if __name__ == "__main__":
    import doctest
    doctest.testmod()
    import defopt
    defopt.run(main)
