"""Generate the simulated end-to-end test dataset under .test/e2e/dataset/.

Everything is drawn from one seeded random.Random (default seed 42, written to
MANIFEST.tsv), using the Python standard library only, so the dataset can be rebuilt
bit-for-bit without any simulator installed. The outputs are committed; rerun this only
to change the dataset, and expect the end-to-end numbers to change with it.

What is built
-------------
1. A random reference (ref.fna) of four contigs, with GenBank-style names, described
   by NCBI-format sequence_report.jsonl and assembly_data_report.jsonl:
       OZ000001.1  chrName 1   autosome
       OZ000002.1  chrName 2   autosome
       OZ000003.1  chrName X   sex chromosome (kept out of the final VCF by rule final_vcf)
       OZ000004.1  chrName MT  excluded by scaffolds_to_exclude
   The accession GCA_999999999.1 is a placeholder for a synthetic genome.
2. Structural variants (DEL, INS, INV, DUP) planted into two haplotypes, homozygous
   or heterozygous, and listed in truth.vcf. SVs are planted on X and MT too, so
   the end-to-end test can check that none of them reach the final VCF.
3. HiFi-like reads sampled from both haplotypes, split into two runs (run1, run2),
   so that rule merge_fastq really concatenates.

Coordinates
-----------
Internally, positions are 0-based half-open (Python slices). truth.vcf is a VCF, so
POS is 1-based: POS is the 1-based position of the reference base just before the
event (the VCF padding-base convention), i.e. 0-based start `s` -> POS = s. For
DEL/INV/DUP, END = POS + SVLEN (the last affected reference base, 1-based). For INS,
END = POS. Symbolic ALT alleles (<DEL>, <INS>, <INV>, <DUP>) are used throughout.

Read model (an approximation of PacBio HiFi, not a model of CCS errors)
-------------------------------------------------------------------------
- Lengths: log-normal around READ_LEN_MEDIAN, clipped to [READ_LEN_MIN, contig length].
- Start: uniform on a contig chosen with probability proportional to its length,
  haplotype chosen 50/50, strand chosen 50/50 (reverse complement).
- Errors: each base independently, with total rate ERROR_RATE, split equally between
  substitution, 1 bp insertion and 1 bp deletion. Uniform, not homopolymer-biased.
- Quality: Q40 on error-free bases, Q8 on erroneous ones. This is crude: real HiFi
  qualities are not this informative. It only has to pass chopper (mean Q >= 10).
pbsim3 was tried first and rejected: its single-pass modes give either Q0 for every
base (errhmm) or about 97% accuracy (qshmm), and true HiFi needs multi-pass + pbccs.

Usage (from the repo root):
    python3 .test/e2e/generate_data.py [--seed 42] [--outdir .test/e2e/dataset]
"""

import argparse
import gzip
import hashlib
import json
import math
import platform
import random
from pathlib import Path

GENOME = "GCA_999999999.1"

# (accession, chrName, length in bp). Lengths are deliberately small: the whole run must
# fit a CI runner. 150 kb is still well above the 10-30 kb reads.
CONTIGS = [
    ("OZ000001.1", "1", 150_000),
    ("OZ000002.1", "2", 100_000),
    ("OZ000003.1", "X", 60_000),
    ("OZ000004.1", "MT", 16_000),
]

# Number of SVs per contig. MT is small, so it gets few.
SVS_PER_CONTIG = {"1": 16, "2": 11, "X": 6, "MT": 2}
SV_TYPES = ("DEL", "INS", "INV", "DUP")
SV_MIN, SV_MAX = 100, 5_000  # SVLEN range, drawn log-uniform
SV_MIN_GAP = 3_000  # minimum distance between two SVs (bp)
EDGE_MARGIN = 5_000  # no SV closer than this to a contig end (bp); 1_500 on MT
MT_EDGE_MARGIN = 1_500
HOM_FRACTION = 0.4  # fraction of SVs that are homozygous (1|1); the rest are 0|1 or 1|0

DEPTH_PER_RUN = 15  # x, so 30x over the two runs: headroom over min_coverage=10
READ_LEN_MEDIAN = 10_000
READ_LEN_SIGMA = 0.35  # log-normal sigma
READ_LEN_MIN = 2_000
ERROR_RATE = 0.0015  # ~99.85% accuracy
Q_GOOD, Q_ERROR = 40, 8

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def random_seq(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def draw_svs(rng, chrom_name, accession, length):
    """Draw non-overlapping SVs on one contig, sorted by start."""
    margin = MT_EDGE_MARGIN if chrom_name == "MT" else EDGE_MARGIN
    svs = []
    attempts = 0
    while len(svs) < SVS_PER_CONTIG[chrom_name]:
        attempts += 1
        if attempts > 100_000:
            raise RuntimeError(f"could not place the SVs on {accession}")
        svtype = rng.choice(SV_TYPES)
        svlen = round(math.exp(rng.uniform(math.log(SV_MIN), math.log(SV_MAX))))
        if chrom_name == "MT":
            svlen = min(svlen, 1_000)
        span = 0 if svtype == "INS" else svlen
        start = rng.randrange(margin, length - margin - span)
        end = start + span
        if any(
            start < o["end"] + SV_MIN_GAP and o["start"] < end + SV_MIN_GAP for o in svs
        ):
            continue
        r = rng.random()
        if r < HOM_FRACTION:
            gt = (1, 1)
        elif r < HOM_FRACTION + (1 - HOM_FRACTION) / 2:
            gt = (0, 1)
        else:
            gt = (1, 0)
        svs.append(
            {
                "chrom": accession,
                "start": start,  # 0-based first affected base (INS: inserted before it)
                "end": end,  # 0-based exclusive
                "svtype": svtype,
                "svlen": svlen,
                "gt": gt,
                "ins_seq": random_seq(rng, svlen) if svtype == "INS" else "",
            }
        )
    return sorted(svs, key=lambda sv: sv["start"])


def apply_svs(ref, svs, hap):
    """Build one haplotype by applying the SVs carried on that haplotype.

    Applied from the rightmost SV leftwards, so the reference coordinates of the SVs
    still to apply are never shifted by an earlier edit.
    """
    seq = ref
    for sv in sorted(svs, key=lambda sv: sv["start"], reverse=True):
        if not sv["gt"][hap]:
            continue
        s, e = sv["start"], sv["end"]
        if sv["svtype"] == "DEL":
            seq = seq[:s] + seq[e:]
        elif sv["svtype"] == "INS":
            seq = seq[:s] + sv["ins_seq"] + seq[s:]
        elif sv["svtype"] == "INV":
            seq = seq[:s] + revcomp(seq[s:e]) + seq[e:]
        elif sv["svtype"] == "DUP":  # tandem: the copy follows the original
            seq = seq[:e] + seq[s:e] + seq[e:]
    return seq


def add_errors(rng, seq):
    """Return (read sequence, quality string) with uniform sub/ins/del errors."""
    out, qual = [], []
    q_good, q_err = chr(Q_GOOD + 33), chr(Q_ERROR + 33)
    i = 0
    # Gaps between errors are geometric with mean 1/ERROR_RATE: cheaper than one draw
    # per base, and the same distribution.
    log_q = math.log(1 - ERROR_RATE)
    while i < len(seq):
        gap = int(math.log(1 - rng.random()) / log_q)
        chunk = seq[i : i + gap]
        out.append(chunk)
        qual.append(q_good * len(chunk))
        i += gap
        if i >= len(seq):
            break
        kind = rng.randrange(3)
        if kind == 0:  # substitution
            out.append(rng.choice([b for b in "ACGT" if b != seq[i]]))
            qual.append(q_err)
            i += 1
        elif kind == 1:  # insertion before seq[i]
            out.append(rng.choice("ACGT"))
            qual.append(q_err)
        else:  # deletion of seq[i]
            i += 1
    return "".join(out), "".join(qual)


def sample_reads(rng, haplotypes, run, depth):
    """Yield FASTQ records for one run, until `depth` x of the haploid reference."""
    ref_total = sum(length for _, _, length in CONTIGS)
    target = depth * ref_total
    weights = [length for _, _, length in CONTIGS]
    produced, n = 0, 0
    while produced < target:
        acc = rng.choices([a for a, _, _ in CONTIGS], weights=weights)[0]
        hap = rng.randrange(2)
        template = haplotypes[hap][acc]
        length = int(rng.lognormvariate(math.log(READ_LEN_MEDIAN), READ_LEN_SIGMA))
        length = max(READ_LEN_MIN, min(length, len(template)))
        start = rng.randrange(0, len(template) - length + 1)
        frag = template[start : start + length]
        if rng.random() < 0.5:
            frag = revcomp(frag)
        seq, qual = add_errors(rng, frag)
        n += 1
        produced += len(frag)
        # PacBio-style CCS read name. The origin is NOT encoded: callers must not see it.
        yield f"@sim{run}/{n}/ccs\n{seq}\n+\n{qual}\n"


def write_fasta(path, records):
    with open(path, "w") as f:
        for name, seq in records:
            f.write(f">{name}\n")
            f.writelines(seq[i : i + 80] + "\n" for i in range(0, len(seq), 80))


def write_truth_vcf(path, svs, reference, seed):
    lines = [
        "##fileformat=VCFv4.2",
        f"##source=.test/e2e/generate_data.py seed={seed}",
        "##comment=Simulated truth set. POS is 1-based (VCF): the base before the event.",
        f"##reference={GENOME}",
    ]
    lines += [f"##contig=<ID={a},length={n}>" for a, _, n in CONTIGS]
    lines += [
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=INS,Description="Insertion">',
        '##ALT=<ID=INV,Description="Inversion">',
        '##ALT=<ID=DUP,Description="Tandem duplication">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of SV">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length; negative for DEL">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="1-based end; POS for INS">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSIM01",
    ]
    for i, sv in enumerate(svs, 1):
        pos = sv["start"]  # 0-based start s == 1-based position of the preceding base
        svlen = -sv["svlen"] if sv["svtype"] == "DEL" else sv["svlen"]
        end = pos if sv["svtype"] == "INS" else pos + sv["svlen"]
        ref_base = reference[sv["chrom"]][pos - 1]  # 1-based POS -> 0-based index POS-1
        info = f"SVTYPE={sv['svtype']};SVLEN={svlen};END={end}"
        gt = f"{sv['gt'][0]}|{sv['gt'][1]}"
        lines.append(
            f"{sv['chrom']}\t{pos}\ttruth{i}\t{ref_base}\t<{sv['svtype']}>\t.\tPASS\t{info}\tGT\t{gt}"
        )
    Path(path).write_text("\n".join(lines) + "\n")


def md5_of(path, decompress=False):
    opener = gzip.open if decompress else open
    h = hashlib.md5()
    with opener(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--outdir", default=".test/e2e/dataset")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)

    reference = {acc: random_seq(rng, n) for acc, _, n in CONTIGS}
    svs = []
    for acc, chrom_name, n in CONTIGS:
        svs += draw_svs(rng, chrom_name, acc, n)
    haplotypes = [
        {
            acc: apply_svs(reference[acc], [s for s in svs if s["chrom"] == acc], h)
            for acc in reference
        }
        for h in (0, 1)
    ]

    write_fasta(outdir / "ref.fna", [(acc, reference[acc]) for acc, _, _ in CONTIGS])

    with open(outdir / "sequence_report.jsonl", "w") as f:
        for acc, chrom_name, n in CONTIGS:
            row = {
                "assemblyAccession": GENOME,
                "chrName": chrom_name,
                "role": "assembled-molecule",
                "length": n,
                "genbankAccession": acc,
                "assignedMoleculeLocationType": "Mitochondrion"
                if chrom_name == "MT"
                else "Chromosome",
            }
            f.write(json.dumps(row) + "\n")
    with open(outdir / "assembly_data_report.jsonl", "w") as f:
        f.write(
            json.dumps(
                {
                    "accession": GENOME,
                    "organism": {"organismName": "EvolSV synthetic test genome"},
                    "assemblyInfo": {"assemblyName": "evolsv_e2e_synthetic"},
                }
            )
            + "\n"
        )

    write_truth_vcf(outdir / "truth.vcf", svs, reference, args.seed)

    for run in (1, 2):
        path = outdir / f"run{run}.fastq.gz"
        # mtime=0 keeps the gzip header, hence the file's md5, independent of when it ran.
        with gzip.GzipFile(path, "wb", mtime=0) as raw:
            for record in sample_reads(rng, haplotypes, run, DEPTH_PER_RUN):
                raw.write(record.encode())

    rows = [
        ("key", "value"),
        ("seed", str(args.seed)),
        ("python", platform.python_version()),
        ("genome", GENOME),
        ("n_svs", str(len(svs))),
        ("depth_per_run", str(DEPTH_PER_RUN)),
        ("error_rate", str(ERROR_RATE)),
    ]
    for name in (
        "ref.fna",
        "sequence_report.jsonl",
        "assembly_data_report.jsonl",
        "truth.vcf",
    ):
        rows.append((f"md5:{name}", md5_of(outdir / name)))
    for run in (1, 2):
        name = f"run{run}.fastq.gz"
        # The uncompressed md5 is the reproducibility check: compressed bytes can differ
        # between zlib versions even with the same input.
        rows.append(
            (f"md5_uncompressed:{name}", md5_of(outdir / name, decompress=True))
        )
        rows.append((f"bytes:{name}", str((outdir / name).stat().st_size)))
    (outdir / "MANIFEST.tsv").write_text("\n".join("\t".join(r) for r in rows) + "\n")
    print(f"Wrote {len(svs)} SVs and two runs to {outdir}")


if __name__ == "__main__":
    main()
