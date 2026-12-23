import pysam
import re
import sys
import os
import time
import urllib.error
import urllib.parse
import urllib.request
import json
import gzip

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

def _open(path):
    """Opens a text file, decompressing it if it is gzipped"""
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)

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
        with _open(path) as fh:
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
    with _open(path) as fh:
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

# UCSC Genome Browser assembly names for the genome names used in STRchive file names
UCSC_GENOMES = {
    'hg19': 'hg19',
    'hg38': 'hg38',
    't2t-chm13': 'hs1', 'chm13': 'hs1', 'hs1': 'hs1',
}

class UCSCReference:
    """
    Fetches reference sequence from the UCSC Genome Browser REST API
    (https://genome.ucsc.edu/goldenPath/help/api.html), so no genome download is needed.
    Coordinates are 0-based, half-open, matching pysam.FastaFile.fetch.
    """
    API = 'https://api.genome.ucsc.edu/getData/sequence'

    def __init__(self, genome, delay=0.5, max_attempts=3):
        if genome.lower() not in UCSC_GENOMES:
            raise ValueError(f"Unknown genome: {genome}. Supported genomes are: {', '.join(UCSC_GENOMES)}.")
        self.genome = UCSC_GENOMES[genome.lower()]
        self.delay = delay  # pause between requests to be polite to the UCSC servers
        self.max_attempts = max_attempts

    def fetch(self, chrom, start, end):
        query = urllib.parse.urlencode({'genome': self.genome, 'chrom': chrom, 'start': start, 'end': end})
        request = urllib.request.Request(f"{self.API}?{query}", headers={'User-Agent': 'STRchive-ref-allele'})
        for attempt in range(1, self.max_attempts + 1):
            time.sleep(self.delay)
            try:
                with urllib.request.urlopen(request, timeout=60) as response:
                    result = json.load(response)
                break
            except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as err:
                if attempt == self.max_attempts:
                    raise RuntimeError(f"Failed to fetch {self.genome} {chrom}:{start}-{end} from UCSC: {err}") from err
                sys.stderr.write(f"Warning: UCSC request attempt {attempt} failed ({err}). Retrying.\n")
                time.sleep(5 * attempt)
        if 'dna' not in result:
            raise RuntimeError(f"UCSC returned no sequence for {self.genome} {chrom}:{start}-{end}: {result.get('error', result)}")
        if len(result['dna']) != end - start:
            raise RuntimeError(f"UCSC returned {len(result['dna'])} bases for {self.genome} {chrom}:{start}-{end}, expected {end - start}")
        return result['dna']

    def close(self):
        pass

def _overlap(a, b):
    """
    Number of overlapping bases between two records (0 if on different chromosomes)

    >>> _overlap({'chrom': 'chr1', 'start': 10, 'end': 20}, {'chrom': 'chr1', 'start': 15, 'end': 30})
    5
    >>> _overlap({'chrom': 'chr1', 'start': 10, 'end': 20}, {'chrom': 'chr2', 'start': 15, 'end': 30})
    0
    """
    if a['chrom'] != b['chrom']:
        return 0
    return max(0, min(a['end'], b['end']) - max(a['start'], b['start']))

def load_catalogs(catalogs, names):
    """
    Loads all catalogs, grouping records by locus ID. The first catalog defines the loci.
    Records in other catalogs whose ID is not in the first catalog (e.g. catalogs that use
    coordinate-based IDs) are assigned to the first catalog's locus they overlap most.
    Their original ID is kept as the record label.

    :return: a list of locus IDs in order of first appearance, and a list of
             {locus ID: [records]} dicts (one per catalog)
    """
    order = {}
    loaded = []
    reference = None
    for path, name in zip(catalogs, names):
        loci = {}
        unmatched = 0
        for record in read_catalog(path, get_format(name, path)):
            if reference is not None and record['id'] not in reference:
                best = max(((_overlap(record, r), locusid) for locusid, records in reference.items() for r in records),
                           default=(0, None))
                if best[0] > 0:
                    record['label'] = record['label'] or record['id']
                    record['id'] = best[1]
                else:
                    unmatched += 1
            loci.setdefault(record['id'], []).append(record)
            order.setdefault(record['id'], None)
        if unmatched:
            sys.stderr.write(f"Warning: {unmatched} record(s) in {name} don't match or overlap any locus in {names[0]}. They are reported under their own IDs.\n")
        if reference is None:
            reference = loci
        loaded.append(loci)
    return list(order), loaded

def align_records(records, ref, flank=10, split_motifs=False):
    """
    Extracts the reference sequence for a set of records describing the same locus.

    Every record gets the same window, from (smallest start - flank) to (largest end + flank),
    so each base is at the same position in every row. Each record's repeat is in upper case.
    Within the region covered by any record, bases outside this record's repeat are shown as
    dots, so differences in boundaries stand out. The flanks outside that region are in lower case
    and separated from it by a space.

    When split_motifs is True, the repeat sequence is split into motifs separated by spaces.
    This adds spaces, so rows no longer line up base for base.

    >>> class Ref:
    ...     def fetch(self, chrom, start, end): return 'ACGTACGTACGTACGTACGT'[start:end]
    >>> align_records([{'chrom': 'chr1', 'start': 4, 'end': 10, 'motifs': []},
    ...                {'chrom': 'chr1', 'start': 6, 'end': 14, 'motifs': []}], Ref(), flank=2)
    ['gt ACGTAC.... gt', 'gt ..GTACGTAC gt']

    :return: a list of sequence strings, one per record
    """
    chrom = records[0]['chrom']
    region_start = min(r['start'] for r in records)
    region_end = max(r['end'] for r in records)
    window_start = max(0, region_start - flank)
    window_end = region_end + flank
    seq = ref.fetch(chrom, window_start, window_end).upper()

    # flanks shared by all records, outside the region covered by any of them
    lflank = seq[:region_start - window_start].lower()
    rflank = seq[region_end - window_start:].lower()

    aligned = []
    for r in records:
        before = '.' * (r['start'] - region_start)
        after = '.' * (region_end - r['end'])
        repeat = seq[r['start'] - window_start:r['end'] - window_start]
        if split_motifs and r['motifs']:
            repeat = f" {split_repeat_sequence(r['motifs'], repeat).strip()} "
        aligned.append(f"{lflank} {before}{repeat}{after} {rflank}")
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
        # pad labels to the same width so the columns stay aligned
        width = max(len(label) for label, _ in rows)
        for label, r in rows:
            yield f"{label:<{width}}\t{r['chrom']}\t{r['start']}\t{r['end']}\t{','.join(r['motifs'])}\n"
        if missing:
            yield f"Not in: {', '.join(missing)}\n"
        aligned = align_records([r for _, r in rows], ref, flank, split_motifs)
        for (label, _), seq in zip(rows, aligned):
            yield f"{label:<{width}}\t{seq}\n"
        yield "\n"

def main(catalogs: list[str], out: str, genome: str = None, fasta: str = None, names: list[str] = None, flank: int = 10, split_motifs: bool = False):
    """
    Extracts the flanking sequences and the repeat sequence for tandem repeat loci from the reference genome
    and compares them across catalogs

    :param catalogs: List of catalog files (BED or JSON) containing the tandem repeat loci
    :param out: Output file name for the extracted sequences
    :param genome: Reference genome to fetch sequence for from the UCSC API: hg19, hg38 or T2T-chm13
                   (default: inferred from the catalog file names, e.g. STRchive-disease-loci.hg38.TRGT.bed)
    :param fasta: Local, indexed reference genome fasta file to use instead of the UCSC API
    :param names: Names for each catalog, used as labels and to determine the format
                  (default: format inferred from each file name, e.g. STRchive-disease-loci.hg38.TRGT.bed)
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

    if fasta is not None:
        ref = pysam.FastaFile(fasta)
    else:
        if genome is None:
            # e.g. STRchive-disease-loci.hg38.TRGT.bed -> hg38
            genomes = {x for c in catalogs for x in os.path.basename(c).split('.') if x.lower() in UCSC_GENOMES}
            if len(genomes) != 1:
                raise ValueError(f"Could not infer a single genome from the catalog file names (found: {', '.join(sorted(genomes)) or 'none'}). Use --genome.")
            genome = genomes.pop()
        ref = UCSCReference(genome)
        sys.stderr.write(f"Fetching reference sequence for {genome} from the UCSC API\n")

    with open(out, 'w') as outfh:
        for line in compare_catalogs(catalogs, names, ref, flank, split_motifs):
            outfh.write(line)

    ref.close()

if __name__ == "__main__":
    import doctest
    doctest.testmod()
    import defopt
    defopt.run(main, cli_options='all')
