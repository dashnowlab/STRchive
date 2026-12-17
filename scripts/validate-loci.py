import jsonschema
import json
import re
import sys
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description="Validate STRchive loci JSON")
    parser.add_argument("loci", help="STRchive loci JSON file to validate")
    parser.add_argument("schema", help="schema JSON file to validate against")
    args = parser.parse_args()
    return args

def ranges_overlap(a, b):
    """True if two [min, max] ranges share any repeat count. A null min or max is unbounded.

    >>> ranges_overlap([5, 30], [31, 40]), ranges_overlap([5, 30], [30, 40]), ranges_overlap([5, 30], [10, None])
    (False, True, True)
    >>> ranges_overlap([None, 32], [73, 164]), ranges_overlap([None, 32], [30, None])
    (False, True)
    """
    a_min = float("-inf") if a[0] is None else a[0]
    b_min = float("-inf") if b[0] is None else b[0]
    a_max = float("inf") if a[1] is None else a[1]
    b_max = float("inf") if b[1] is None else b[1]
    return max(a_min, b_min) <= min(a_max, b_max)

def check_range_overlaps(locus):
    """Check that Benign and Pathogenic rows counting the same motif don't overlap.

    Benign rows have no phenotype, so they are taken to be benign with respect
    to every disease at the locus. Other overlaps (e.g. Benign with Risk, or two
    Pathogenic rows for different phenotypes) are allowed.

    Returns a list of error messages (empty if none).

    >>> row = lambda c, m, r: {"allele_class": c, "motif": m, "range": r}
    >>> check_range_overlaps({"ranges": [row("Benign", ["CAG"], [5, 35]), row("Pathogenic", ["CAG"], [36, None])]})
    []
    >>> check_range_overlaps({"ranges": [row("Benign", ["AAAGG"], [40, 1000]), row("Pathogenic", ["AAAGG", "AAGGG"], [600, None])]})
    ["Benign [40, 1000] and Pathogenic [600, None] overlap for motif(s) ['AAAGG']"]
    >>> check_range_overlaps({"ranges": [row("Benign", ["AAAAG"], [11, 200]), row("Pathogenic", ["AAGGG"], [100, None])]})
    []
    """
    errors = []
    rows = locus.get("ranges") or []
    for benign in (r for r in rows if r.get("allele_class") == "Benign"):
        for pathogenic in (r for r in rows if r.get("allele_class") == "Pathogenic"):
            shared = sorted(set(benign["motif"]) & set(pathogenic["motif"]))
            if shared and ranges_overlap(benign["range"], pathogenic["range"]):
                errors.append(f"Benign {benign['range']} and Pathogenic {pathogenic['range']} overlap for motif(s) {shared}")
    return errors

# Neighbouring classes that should not overlap or touch, but where existing data
# does. Reported as warnings until those loci are fixed, then to become errors.
# Pathogenic rows are only compared if they share a phenotype: different
# diseases may overlap (e.g. FMR1 FXPOI and FXTAS). Premutation may overlap
# Pathogenic (e.g. FMR1 premutation alleles cause FXTAS), and other Premutation
# pairs are not checked yet.
WARN_OVERLAP_PAIRS = [("Benign", "Intermediate"), ("Intermediate", "Pathogenic"), ("Pathogenic", "Pathogenic")]

def check_range_overlap_warnings(locus):
    """Find overlapping Benign/Intermediate, Intermediate/Pathogenic or Pathogenic/Pathogenic rows.

    Only rows in the same framework that count a shared motif are compared.
    Pathogenic rows are only compared with each other if they share a phenotype.
    Touching ranges (e.g. [15, 50] and [50, 70]) count as overlapping.

    Returns a list of warning messages (empty if none).

    >>> row = lambda c, r: {"framework": "Mendelian", "allele_class": c, "motif": ["CTG"], "range": r}
    >>> check_range_overlap_warnings({"ranges": [row("Benign", [15, 50]), row("Intermediate", [50, 70]), row("Pathogenic", [71, None])]})
    ["(to be fixed) Benign [15, 50] and Intermediate [50, 70] overlap for motif(s) ['CTG']"]
    >>> check_range_overlap_warnings({"ranges": [row("Benign", [15, 49]), row("Intermediate", [50, 70])]})
    []
    >>> prow = lambda p, r: dict(row("Pathogenic", r), phenotype=p)
    >>> check_range_overlap_warnings({"ranges": [prow(["FXPOI"], [55, 200]), prow(["FXTAS"], [55, 200]), prow(["FXS"], [201, None])]})
    []
    >>> check_range_overlap_warnings({"ranges": [prow(["SCA10"], [280, 850]), prow(["SCA10"], [800, None])]})
    ["(check) Pathogenic ['SCA10'] [280, 850] and Pathogenic ['SCA10'] [800, None] overlap for motif(s) ['CTG']"]
    """
    warnings = []
    rows = locus.get("ranges") or []
    for class_a, class_b in WARN_OVERLAP_PAIRS:
        for i, a in enumerate(rows):
            if a.get("allele_class") != class_a:
                continue
            for j, b in enumerate(rows):
                # Compare each pair once, and never a row with itself.
                if b.get("allele_class") != class_b or (class_a == class_b and j <= i):
                    continue
                shared = sorted(set(a["motif"]) & set(b["motif"]))
                if class_a == class_b and not set(a.get("phenotype") or []) & set(b.get("phenotype") or []):
                    continue
                if a.get("framework") == b.get("framework") and shared and ranges_overlap(a["range"], b["range"]):
                    describe = lambda r: f"{r['allele_class']} {r['phenotype']} {r['range']}" if r.get("phenotype") else f"{r['allele_class']} {r['range']}"
                    # Same-phenotype Pathogenic overlaps may be deliberate (e.g. differing penetrance or inheritance), so only ask for a check.
                    label = "check" if class_a == class_b else "to be fixed"
                    warnings.append(f"({label}) {describe(a)} and {describe(b)} overlap for motif(s) {shared}")
    return warnings

# In-text citation, e.g. [@pmid:123] or [@pmid:123; @doi:10.1/x]. Same pattern as the site.
CITATION = re.compile(r"\[@\w+:.+?\]")

def check_range_citations(locus):
    """Find range rows whose details have text but no in-text citation.

    Empty details are not reported for now, because the auto-converted rows all
    have empty details. Once curation is complete, report every uncited row.

    Returns a list of warning messages (empty if none).

    >>> row = lambda d: {"allele_class": "Pathogenic", "range": [40, None], "details": d}
    >>> check_range_citations({"ranges": [row(""), row("Biallelic [@pmid:37450567]."), row("See [@pmid:1; @doi:10.1/x].")]})
    []
    >>> check_range_citations({"ranges": [row("Biallelic expansions.")]})
    ['Pathogenic [40, None] details have no citation']
    """
    return [f"{r['allele_class']} {r['range']} details have no citation"
            for r in locus.get("ranges") or []
            if (r.get("details") or "").strip() and not CITATION.search(r["details"])]

def main():
    args = parse_args()

    # Load the schema
    with open(args.schema) as f:
        schema = json.load(f)

    # Load the data
    with open(args.loci) as f:
        instance = json.load(f)

    # Validate
    any_errors = False
    for locus in instance:
        for field in locus:        
            try:
                jsonschema.validate(locus[field], schema['properties'][field])
            except jsonschema.exceptions.ValidationError as e:
                any_errors = True
                sys.stderr.write(f"JSON data is invalid: {e}\n")
                sys.stderr.write(f"Locus: {locus['id']}, Field: {field}, Value: {locus[field]}\n")
        for message in check_range_overlaps(locus):
            any_errors = True
            sys.stderr.write(f"Locus: {locus['id']}, ranges overlap: {message}\n")
        for message in check_range_overlap_warnings(locus):
            sys.stderr.write(f"WARNING: Locus: {locus['id']}, ranges overlap {message}\n")
        for message in check_range_citations(locus):
            sys.stderr.write(f"WARNING: Locus: {locus['id']}, {message}\n")

    if any_errors:
        sys.stderr.write("Schema validation failed.\n")
        sys.exit(1)
    else:
        sys.stdout.write("Schema validation succeeded.\n")

if __name__ == "__main__":
    main()