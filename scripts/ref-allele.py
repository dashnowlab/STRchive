import pysam
import re
import sys
import os
import shutil
import time
import urllib.error
import urllib.request
import json

def split_repeat_sequence(motifs, sequence):
    """
    Splits repeat sequence based on the defined motifs

    :param motifs: the list of motifs defined for the locus
    :param sequence: sequence of the locus
    :return: the formatted sequence string split based on the motifs
    """
    
    # initialisers
    position = 0    # search checkpoint index within the sequence
    split_seq = ""

    # regular expressions to search for the motifs
    pattern_str = f'({"|".join([x.replace("N", "[ACGT]") for x in motifs])})'
    pattern = re.compile(pattern_str)
    seq_len = len(sequence)

    while position < seq_len:   # search till the end of the sequence

        mpos = pattern.search(sequence[position:])
        if mpos is None: # if no more motifs are found break
            break
        else:
            
            if sequence[position : mpos.start() + position] != "":
                 # sequence before the identified motif is non-empty add it as a split
                split_seq += f"{sequence[position:mpos.start()+position]} "
            
            # adding the identified motif pattern to the formatted string
            split_seq += f"{sequence[position + mpos.start(): position + mpos.start() + (mpos.end() - mpos.start())]} "
            
            # update the search check point
            position += mpos.start() + mpos.end() - mpos.start()

    # add the remaining stretch of the sequence
    if position < seq_len:
        split_seq += f"{sequence[position:]}"
    
    return split_seq

def _split_motifs(field):
    """
    Splits a comma-separated motif field into a list of upper case motifs

    >>> _split_motifs('cag, CCG,,None')
    ['CAG', 'CCG']
    """
    return [x.strip().upper() for x in field.split(',') if x.strip() and x.strip() != 'None']

def _unique(items):
    """
    Removes duplicates while preserving order

    >>> _unique(['CAG', 'CCG', 'CAG'])
    ['CAG', 'CCG']
    """
    return list(dict.fromkeys(items))

def _parse_info(field):
    """
    Parses a semicolon-separated key=value annotation field

    >>> _parse_info('ID=HD_HTT;MOTIFS=CAG,CCG;STRUC=<TR>')
    {'ID': 'HD_HTT', 'MOTIFS': 'CAG,CCG', 'STRUC': '<TR>'}
    """
    return dict(x.split('=', 1) for x in field.split(';') if '=' in x)

def _parse_region(region):
    """
    Parses a region string of the form chrom:start-end

    >>> _parse_region('chr4:3074876-3074927')
    ('chr4', 3074876, 3074927)
    """
    chrom, coords = region.rsplit(':', 1)
    start, end = coords.split('-')
    return chrom, int(start), int(end)

# Supported catalog formats and the names accepted for them (case-insensitive)
FORMAT_ALIASES = {
    'strchive': 'general', 'general': 'general',
    'trgt': 'trgt', 'pacbio': 'trgt',
    'atarva': 'atarva',
    'straglr': 'straglr',
    'longtr': 'longtr',
    'strkit': 'strkit',
    'ucsc': 'ucsc',
    'expansionhunter': 'expansionhunter', 'eh': 'expansionhunter',
    'stranger': 'stranger',
}

def get_format(name, path=None):
    """
    Determines the catalog format from its name, falling back on the file name
    (STRchive-disease-loci.<genome>.<format>.<ext>)

    >>> get_format('TRGT')
    'trgt'
    >>> get_format('STRchive')
    'general'
    >>> get_format('mine', 'data/catalogs/STRchive-disease-loci.hg38.longTR.bed')
    'longtr'
    """
    if name.lower() in FORMAT_ALIASES:
        return FORMAT_ALIASES[name.lower()]
    if path is not None:
        for part in reversed(os.path.basename(path).split('.')):
            if part.lower() in FORMAT_ALIASES:
                return FORMAT_ALIASES[part.lower()]
    raise ValueError(f"Unknown catalog format: {name}. Supported formats are: {', '.join(sorted(FORMAT_ALIASES))}.")

def read_catalog(path, format):
    """
    Reads a catalog file and yields the locus records it contains. Coordinates are
    returned as 0-based, half-open intervals. A locus may have more than one record
    (e.g. separately genotyped adjacent repeats).

    :param path: the catalog file
    :param format: the format of the catalog (see FORMAT_ALIASES)
    :return: dicts with keys chrom, start, end, motifs, id (locus ID) and label
             (record-level ID when it differs from the locus ID)
    """
    format = get_format(format, path)

    if format in ('expansionhunter', 'stranger'):
        with open(path) as fh:
            catalog = json.load(fh)
        for entry in catalog:
            # Motifs appear in the LocusStructure in the same order as the regions
            motifs = [x.upper() for x in re.findall(r'\(([^)]+)\)[*+]', entry['LocusStructure'])]
            regions = entry['ReferenceRegion']
            if isinstance(regions, str):
                regions = [regions]
                motifs = [','.join(_unique(motifs))]
            variant_ids = entry.get('VariantId') or [None] * len(regions)
            for i, region in enumerate(regions):
                chrom, start, end = _parse_region(region)
                label = variant_ids[i] if i < len(variant_ids) and variant_ids[i] != entry['LocusId'] else None
                yield {
                    'chrom': chrom, 'start': start, 'end': end,
                    'motifs': _split_motifs(motifs[i]) if i < len(motifs) else [],
                    'id': entry['LocusId'],
                    'label': label,
                }
        return

    header = None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('track') or line.startswith('browser'):
                continue
            if line.startswith('#'):
                header = line.lstrip('#').strip().split('\t')
                continue
            fields = line.rstrip('\n').split('\t')
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            label = None

            if format == 'general':
                if header is None:
                    raise ValueError(f"{path} has no header line, which is required for the general format")
                locusid = fields[header.index('id')]
                motifs = _unique(_split_motifs(fields[header.index('reference_motif_reference_orientation')]) +
                                 _split_motifs(fields[header.index('pathogenic_motif_reference_orientation')]))
            elif format == 'trgt':
                info = _parse_info(fields[3])
                locusid = info['ID']
                motifs = _split_motifs(info['MOTIFS'])
            elif format == 'strkit':
                info = _parse_info(fields[3])
                locusid = info['ID']
                motifs = _split_motifs(info['MOTIF'])
            elif format == 'atarva':
                # chrom, start, end, motif, motif_len, id. Adjacent repeats have the suffix _flank
                motifs = _split_motifs(fields[3])
                locusid = fields[5]
                if locusid.endswith('_flank'):
                    label = locusid
                    locusid = locusid[:-len('_flank')]
            elif format == 'straglr':
                # chrom, start, end, motif, locus id, variant id
                motifs = _split_motifs(fields[3])
                locusid = fields[4]
                if len(fields) > 5 and fields[5] != locusid:
                    label = fields[5]
            elif format == 'longtr':
                # LongTR uses 1-based, closed intervals
                start -= 1
                motifs = _split_motifs(fields[3])
                locusid = fields[4]
            elif format == 'ucsc':
                # BED9 + gene, reference motif, pathogenic motif, ...
                locusid = fields[3]
                motifs = _unique(_split_motifs(fields[10]) + _split_motifs(fields[11]))

            yield {
                'chrom': chrom, 'start': start, 'end': end,
                'motifs': motifs, 'id': locusid, 'label': label,
            }

def get_ref(fasta, ref_directory='.'):
    """
    Check if the reference genome can be used remotely or if file exists locally, if not download it
    Returns the reference genome object
    """
    # If directory doesn't exist, create it
    if not os.path.isdir(ref_directory):
        os.makedirs(ref_directory)
    # Try to use the ref genome remotely
    try:
        ref = pysam.Fastafile(fasta)
        return ref
    except:
        sys.stderr.write(f"Warning: Couldn't use open the fasta file remotely: {fasta}. Checking for a local copy\n")
        # Download file if it doesn't exist
    
    # Check if the reference genome file exists locally
    ref_file = os.path.basename(fasta)
    ref_path = ref_directory + ref_file
    if os.path.isfile(ref_path) or os.path.isfile(ref_path.replace('.gz', '')):
        try:
            ref = pysam.Fastafile(ref_path)
            return ref
        except:
            try:
                ref = pysam.Fastafile(ref_path.replace('.gz', ''))
                return ref
            except:
                pass
    # Download the reference genome file
    sys.stderr.write(f"Warning: couldn't find a local copy of reference genome file: {ref_path}. Downloading.\n")
    max_attempts = 3
    for attempt in range(1, max_attempts + 1):
        if os.path.isfile(ref_path):
            os.remove(ref_path)
        try:
            with urllib.request.urlopen(fasta, timeout=120) as response, open(ref_path, "wb") as output:
                shutil.copyfileobj(response, output)
            break
        except (urllib.error.URLError, TimeoutError, OSError) as err:
            if os.path.isfile(ref_path):
                os.remove(ref_path)
            if attempt == max_attempts:
                raise
            sys.stderr.write(f"Warning: download attempt {attempt} failed ({err}). Retrying.\n")
            time.sleep(5)
    try:
        ref = pysam.Fastafile(ref_path)
        return ref
    except:
        if ref_path.endswith('.gz'):
            # try to unzip the file
            os.system(f"gzip -d {ref_path}")
            ref = pysam.Fastafile(ref_path.replace('.gz', ''))
            return ref
    # If the file is not found, raise an error
    raise FileNotFoundError(f"Reference genome file not found and couldn't be downloaded: {fasta}")

def load_catalogs(catalogs, names):
    """
    Loads all catalogs, grouping records by locus ID

    :return: a list of locus IDs in order of first appearance, and a list of
             {locus ID: [records]} dicts (one per catalog)
    """
    order = {}
    loaded = []
    for path, name in zip(catalogs, names):
        loci = {}
        for record in read_catalog(path, get_format(name, path)):
            loci.setdefault(record['id'], []).append(record)
            order.setdefault(record['id'], None)
        loaded.append(loci)
    return list(order), loaded

def align_records(records, ref, flank=10, split_motifs=False):
    """
    Extracts the reference sequence for a set of records describing the same locus,
    padding each with spaces so the flanks and repeat sequences line up.

    The left flank column spans from (smallest start - flank) to the largest start,
    the repeat column from the smallest start to the largest end, and the right flank
    column from the smallest end to (largest end + flank). Bases outside a record's
    flank or repeat are replaced by spaces in that column.

    When split_motifs is True, the repeat sequence is split into motifs separated by spaces.

    :return: a list of (left flank, repeat sequence, right flank) tuples
    """
    chrom = records[0]['chrom']
    min_start = min(r['start'] for r in records)
    max_start = max(r['start'] for r in records)
    min_end = min(r['end'] for r in records)
    max_end = max(r['end'] for r in records)
    window_start = max(0, min_start - flank)
    window_end = max_end + flank
    seq = ref.fetch(chrom, window_start, window_end).upper()

    def column(col_start, col_end, keep):
        return ''.join(seq[pos - window_start] if keep(pos) else ' ' for pos in range(col_start, col_end))

    aligned = []
    for r in records:
        lflank = column(window_start, max_start, lambda pos: pos < r['start'])
        repeat = column(min_start, max_end, lambda pos: r['start'] <= pos < r['end'])
        rflank = column(min_end, window_end, lambda pos: pos >= r['end'])
        aligned.append((lflank, split_repeat_sequence(r['motifs'], repeat) if split_motifs and r['motifs'] else repeat, rflank))
    return aligned

def compare_catalogs(catalogs, names, ref, flank=10, split_motifs=False):
    """
    Compares the reference alleles defined for each locus across all catalogs

    :param catalogs: list of catalog files
    :param names: list of names (and formats) for each catalog
    :param ref: reference genome (pysam.FastaFile)
    :param flank: flanking sequence length to extract
    :param split_motifs: split each repeat sequence into motifs separated by spaces
    """
    locus_ids, loaded = load_catalogs(catalogs, names)

    for locusid in locus_ids:
        rows = []
        for name, loci in zip(names, loaded):
            for record in loci.get(locusid, []):
                label = f"{name} ({record['label']})" if record['label'] else name
                rows.append((label, record))

        chroms = {r['chrom'] for _, r in rows}
        if len(chroms) > 1:
            sys.stderr.write(f"Warning: {locusid} is on different chromosomes across catalogs ({', '.join(sorted(chroms))}). Skipping.\n")
            continue

        missing = [name for name, loci in zip(names, loaded) if locusid not in loci]

        yield f"{locusid}\n"
        for label, r in rows:
            yield f"{r['chrom']}\t{r['start']}\t{r['end']}\t{','.join(r['motifs'])}\t{label}\n"
        if missing:
            yield f"Not in: {', '.join(missing)}\n"
        for lflank, seq, rflank in align_records([r for _, r in rows], ref, flank, split_motifs):
            yield f"{lflank}\t{seq}\t{rflank}\n"
        yield "\n"

def main(catalogs: list[str], fasta: str, out: str, names: list[str] = None, storage: str = '.', flank: int = 10, split_motifs: bool = False):
    """
    Extracts the flanking sequences and the repeat sequence for tandem repeat loci from the reference genome
    and compares them across catalogs

    :param catalogs: List of catalog files (BED or JSON) containing the tandem repeat loci
    :param fasta: Reference genome fasta file (required)
    :param out: Output file name for the extracted sequences
    :param names: Names for each catalog, used as labels and to determine the format
                  (default: format inferred from each file name, e.g. STRchive-disease-loci.hg38.TRGT.bed)
    :param storage: Reference genome storage directory (default: current directory)
    :param flank: Flanking sequence length to extract (default: 10)
    :param split_motifs: Split each repeat sequence into its motifs, separated by spaces
    """
    if names is None:
        # e.g. STRchive-disease-loci.hg38.TRGT.bed -> TRGT
        names = []
        for catalog in catalogs:
            fmt = get_format(os.path.basename(catalog), catalog)
            parts = os.path.basename(catalog).split('.')
            name = next(x for x in reversed(parts) if FORMAT_ALIASES.get(x.lower()) == fmt)
            names.append('STRchive' if fmt == 'general' else name)
    if len(names) != len(catalogs):
        raise ValueError(f"Number of names ({len(names)}) does not match number of catalogs ({len(catalogs)})")

    ref = get_ref(fasta, storage)
    sys.stderr.write(f"Successfully accessed reference genome: {os.path.basename(fasta)}\n")

    with open(out, 'w') as outfh:
        for line in compare_catalogs(catalogs, names, ref, flank, split_motifs):
            outfh.write(line)

    ref.close()

if __name__ == "__main__":
    import doctest
    doctest.testmod()
    import defopt
    defopt.run(main, cli_options='all')
