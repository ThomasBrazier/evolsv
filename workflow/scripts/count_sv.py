"""Count the SVs of one individual by type, for each caller callset and the final VCF.

Only records on the autosomes are counted, so that every row covers the same contigs as
the final VCF (rule final_vcf). Every record counts, whatever its genotype.

Duplications reach the genotyped VCFs as SVTYPE=INS with OLDTYPE=DUP: they are counted
in INS and also in DUP. So total = DEL + INS + INV + other, and DUP is part of INS.

Runs under pysam_v2.yaml (pysam 0.10): keep it compatible with Python 3.6.
"""

import argparse
import csv

import pysam

TYPE_COLUMNS = ["total", "DEL", "DUP", "INS", "INV", "other"]
FIELDS = ["sample", "genome", "callset", "aligner", "caller"] + TYPE_COLUMNS


def read_autosomes(path):
    """Contig names, first column of {genome}.autosomes."""
    with open(path) as handle:
        return {line.split("\t")[0].strip() for line in handle if line.strip()}


def info_string(record, key):
    value = record.info.get(key)
    if isinstance(value, tuple):
        value = value[0] if value else None
    return str(value or "")


def count_types(vcf, autosomes):
    counts = dict.fromkeys(TYPE_COLUMNS, 0)
    for record in pysam.VariantFile(vcf):
        if record.chrom not in autosomes:
            continue
        svtype = info_string(record, "SVTYPE")
        # SVIM writes subtypes, e.g. DUP:TANDEM.
        is_dup = svtype.startswith("DUP") or info_string(record, "OLDTYPE").startswith(
            "DUP"
        )
        if svtype.startswith("DUP"):
            svtype = "INS"
        counts["total"] += 1
        counts[svtype if svtype in ("DEL", "INS", "INV") else "other"] += 1
        counts["DUP"] += is_dup
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--autosomes", required=True)
    parser.add_argument(
        "--callset",
        nargs=3,
        action="append",
        default=[],
        metavar=("ALIGNER", "CALLER", "VCF"),
    )
    parser.add_argument("--final", required=True, help="final VCF")
    parser.add_argument("--output", required=True, help="CSV table")
    args = parser.parse_args()

    autosomes = read_autosomes(args.autosomes)
    rows = [
        (f"{aligner}_{caller}", aligner, caller, vcf)
        for aligner, caller, vcf in args.callset
    ]
    rows.append(("final", "", "", args.final))

    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for callset, aligner, caller, vcf in rows:
            row = {
                "sample": args.sample,
                "genome": args.genome,
                "callset": callset,
                "aligner": aligner,
                "caller": caller,
            }
            row.update(count_types(vcf, autosomes))
            writer.writerow(row)


if __name__ == "__main__":
    main()
