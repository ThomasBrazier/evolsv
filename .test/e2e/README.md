# End-to-end test dataset

A small simulated dataset on which the whole workflow runs for real, with a known truth set. It is used by `run_e2e.sh` (procedure in the main README, section *Testing your installation*) and by the `EndToEnd` CI job.

| File | Content |
|---|---|
| `dataset/ref.fna` | Random reference genome, 4 contigs, 326 kb in total |
| `dataset/sequence_report.jsonl`, `dataset/assembly_data_report.jsonl` | NCBI-format metadata for `ref.fna` (accession `GCA_999999999.1`, a placeholder) |
| `dataset/truth.vcf` | The 35 planted SVs, with genotypes. VCF, so `POS` is 1-based |
| `dataset/run1.fastq.gz`, `dataset/run2.fastq.gz` | HiFi-like reads, about 15x each, for one individual (`SIM01`) |
| `dataset/MANIFEST.tsv` | Seed, Python version and checksums of everything above |
| `samples.tsv` | Sample sheet: the two runs as local `fastq` files |
| `config.yaml` | Overrides of `config/config.yaml` for this dataset (local reference and metadata, small `n_samplot`) |
| `generate_data.py` | The generator |
| `run_e2e.sh` | Installs the envs, runs the workflow, runs `.test/test_e2e.py`. Uses the pipeline's own `workflow/envs/snakemake.yaml` env |

## The contigs

| Contig | `chrName` | Length | SVs planted | Role in the test |
|---|---|---|---|---|
| `OZ000001.1` | `1` | 150 kb | 16 | autosome: recall is measured here |
| `OZ000002.1` | `2` | 100 kb | 11 | autosome: recall is measured here |
| `OZ000003.1` | `X` | 60 kb | 6 | sex chromosome: must not reach the final VCF |
| `OZ000004.1` | `MT` | 16 kb | 2 | in `scaffolds_to_exclude`: must not reach the final VCF |

## How it was built

Everything comes from `generate_data.py`, using one seeded `random.Random` (seed 42) and the Python standard library only, so no simulator is needed. The docstring has the details:

* **SVs:** DEL, INS, INV and tandem DUP, 100 bp to 5 kb, drawn log-uniform, at least 3 kb apart. About 40% are homozygous and the rest heterozygous, and they are applied to two haplotypes.
* **Reads:** sampled from both haplotypes, on either strand. Lengths are log-normal around 10 kb. Errors are uniform at 0.15%, split equally between substitutions and 1 bp insertions and deletions. Qualities are Q40 on correct bases and Q8 on errors.

pbsim3 was tried first and rejected. Its single-pass modes give either Q0 on every base (`errhmm`, which `chopper` would discard entirely) or about 97% accuracy (`qshmm`), and true HiFi simulation needs multi-pass output plus `pbccs`.

Limitations to keep in mind when reading a result:
* The genome is random sequence, so it has no repeats and uniform mappability. Genmap and the callability BED are exercised, but not meaningfully tested.
* The read model is not the PacBio HiFi error profile: it has no homopolymer bias, and its qualities are far more informative than real ones.
* The 0.5 DEL+INS recall bar in `.test/test_e2e.py` was fixed before the first run. It is a smoke test, not a benchmark. Don't lower it to make a failing run pass: find out why recall dropped.

## What the test has caught

The first real run of this dataset failed in five rules, none of which a dry run can detect:

| Rule | Problem | Fix |
|---|---|---|
| `debreak` | DeBreak sizes its pool as `threads // 2`, so 1 thread crashed it | `-t` is at least 2 |
| `samtools_stats` | gnuplot could not load `libGL.so.1` on a headless machine | `libgl` added to `envs/samtools.yaml` |
| `samplot_plot` | parallel jobs shared, and deleted, one `samplot_vcf_cmds.tmp` | one `--command_file` per job |
| `basic_filter` | `MIN(AD)` over REF and ALT removed every homozygous SV | filter on the ALT count, `FMT/AD[0:1]` |
| `sniffles` | Sniffles 2 silently skips contigs under 1 Mb | `--all-contigs` |

The last two change results on real data as well: the pipeline now keeps homozygous SVs, and Sniffles now calls SVs on small chromosomes.

## Regenerating the dataset

From the repo root:

```
python3 .test/e2e/generate_data.py            # --seed 42 --outdir .test/e2e/dataset by default
```

The same seed gives the same files. Compare `MANIFEST.tsv` before and after: it holds the md5 of each uncompressed file, because the compressed bytes of the FASTQ can differ between zlib versions. The sequence of draws from `random.Random` is stable across Python 3 versions, and the Python version used is recorded in the manifest anyway.

Changing a constant or the seed changes the dataset, and with it every number the end-to-end test prints. Commit the new dataset and the generator change together, and say so in the commit message.
