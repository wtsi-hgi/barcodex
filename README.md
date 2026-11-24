# barcodex  (version 0.1)

barcodex links barcodes to the sequences they tag (targets: enhancers, promoters, splicing
variants, ...) in very large paired-end data sets (>10^9 read pairs). It clusters both barcodes
and targets, quality-aware, to remove sequencing and PCR errors. No step keeps all barcodes or
reads in Python memory.

Final map rules: one barcode -> exactly ONE target; one target -> MANY barcodes.

## Install and dependencies

Python >= 3.11 (tested with 3.11.2; DuckDB 2 needs 3.11), and these packages:

| package | version (tested) | used for |
|---------|------------------|----------|
| `duckdb` | >= 2.0 (2.0.0) | all out-of-core work: compaction (S1), barcode clustering (S2), sharding (S3), reading the shards (S4), target assignment and the output files (S5) |
| `edlib`  | >= 1.3 (1.3.9.post1) | flank method: flanks that are not an exact match are found by an infix alignment (substitutions and indels) |
| `pytest` | optional | the tests use only `unittest`; pytest can run them too |

Everything else is the Python standard library (argparse, multiprocessing, gzip, json, ...).
pigz (optional system tool, tested with 2.6) speeds up reading `.fastq.gz`. Without it, or with
`--no_pigz`, Python's gzip is used.

The details are in `pyproject.toml`. On the farm, the HGI module has everything:

```bash
module load HGI/softpack/users/fs18/nf_starr_seq
```

`pip install .` in this directory installs the package and a `barcodex` command.

## Running it

```bash
python run_barcodex.py --barcode_read R2.fastq.gz --target_read R1.fastq.gz --out PREFIX \
    --method none none --threads 40 --mem_gb 80

python -m barcodex ...                        # the same, from this directory
python -m barcodex --version
python -m barcodex --selftest                 # synthetic data, all steps, pass / fail
python -m unittest discover -s tests          # unit tests, one file per step
```

All options are long options (`--barcode_read`, `--threads`, ...); there are no short forms.

Every run (and every `--resolve_only`) appends its command to `cmd.log` in the output directory.
Each entry has the date, version, host, working directory, and the command with one option per
line, so it can be copied and run again.

## Choosing how barcode and target are extracted: `--method BARCODE TARGET`

`--method` is required. It takes two values: first the barcode method, then the target method.
They are independent: for example, `--method pos flank` takes the barcode by position and the
target between flanks, and `--method flank none` uses the whole target read.

| method  | the sequence is | options (`*` = `barcode` or `target`) |
|---------|-----------------|---------------------------------------|
| `none`  | the whole read | none |
| `pos`   | a fixed window | `--*_start` (0-based), `--*_len` (0 = to the end of the read) |
| `flank` | between two flanking sequences | `--*_up`, `--*_down`, and `--flank_mismatch` (default 2, shared by barcode and target) |

* **pos**: a barcode read that is too short is rejected (`barcode_too_short`). A short target is
  kept as it is.
* **flank**: the flanks are found on the sequence only, without base qualities. The upstream
  flank is searched first. The barcode / target starts where the upstream flank match ends and
  ends where the downstream flank match starts (searched after the upstream flank). Each flank
  is found in two steps (`find_flank`):
  1. an exact match (`bytes.find`, C speed; most reads);
  2. otherwise the best edlib infix alignment with at most `--flank_mismatch` edits
     (substitutions and indels, `match_edlib`). The match boundaries are the alignment
     boundaries, so an indel inside a flank does not shift the barcode / target. When several
     alignments have the same number of edits, one of the flank length (substitutions) is
     preferred, then the leftmost.

  This replaced the Hamming window search (`match_hamming_numpy`) and the fixed-length
  Levenshtein window search (`match_levenshtein`) of `nf_starr_seq/scripts/sequence_utils.py`,
  and the option `--flank_distance` that chose between them. An indel near the inner end of a
  flank (next to the barcode / target) shifts only the last flank bases, so the Hamming window is
  accepted with 1-2 mismatches and the sequence comes out shifted by one base; the old Levenshtein
  window search shifted the sequence even for exact flanks (with `--flank_mismatch 2` the window
  one base before an exact flank already matches). Simulated reads with the hek16 barcode flanks
  (21 / 20 bp, 38 bp barcode, `--flank_mismatch 2`), 5,000 reads per row, % correct / wrong
  barcode / lost:

  | upstream flank | old Hamming | barcodex |
  |---|---|---|
  | exact | 100 / 0 / 0 | 100 / 0 / 0 |
  | 1 substitution | 100 / 0 / 0 | 100 / 0 / 0 |
  | 2 substitutions | 100 / 0 / 0 | 99.9 / 0.1 / 0 |
  | 1 indel | 14.4 / 6.4 / 79.2 | 98.1 / 1.9 / 0 |
  | 1 indel 2-3 bases from the barcode | 0 / 62.8 / 37.2 | 80.8 / 19.2 / 0 |

  The remaining "wrong" cases are ties: another explanation with the same number of edits
  (e.g. an insertion next to the barcode = a substitution + a 1-base shift); no method can tell
  them apart. Speed (95% exact, 4% 1 substitution, 1% 1 indel): 1.5 µs per read, the Hamming
  window search 83 µs.
* An option of another method is an error, for example `--method none none --barcode_len 16`.

Filters, for any method:

* `--*_min_len N` rejects shorter sequences, for example `--target_min_len 170`. Not set (the
  default) = no minimum.
* `--target_max_len N` rejects longer targets (`target_too_long`). Not set (the default) = no
  maximum: targets of any length are kept, for example 500-1000 bp inserts in PacBio reads.
* `--*_allowed_lens 19,20,21` (or `19-21`) keeps only these lengths.
* `--barcode_temp NNNNATNN...` applies to barcodes only. The barcode must have the template length,
  and its fixed (non-N) bases may differ in at most `--barcode_temp_mismatch` positions
  (default 1). This is the same rule as `check_barcode` in the splicing pipeline. A barcode that
  passes with mismatching fixed bases is then corrected: those bases are set to the template base
  (template `NNNNATNNNNATNNNNATNN`, barcode `CCCCCTGGGGATCCCCATGG` -> `CCCCATGGGGATCCCCATGG`), so
  it is counted with the error-free barcode already in S1. Most barcodes match the template
  exactly and are passed through after one regex match; only the others are rebuilt (0.4 µs per
  barcode, 7x faster than a per-base loop over the whole barcode, same result).

With the flank method, use one of these filters for barcodes. Very short barcodes stop S2 with
"barcodes too short".

Reads of either strand (`--do_rc`):

* Without `--do_rc` the barcode and the target are searched on the forward strand only.
* With `--do_rc`, a read pair that fails on the forward strand (any extraction or filter reject)
  is tried again with BOTH reads reverse-complemented (sequences and qualities). A pair that
  passes on the forward strand is never reverse-complemented. The barcode and the target always
  come from the same strand: a forward barcode is never combined with a reverse-complemented
  target, or the other way round.
* If both orientations fail, the pair is counted under the reject reason of the orientation that
  got further in the check order.
* The stats file reports the pairs found on the reverse complement as
  `reads_reverse_complemented` (kept pairs, not a reject row).
* Use it for reads that come from either strand, for example PacBio HiFi reads, where the barcode
  and the target are in the same read (`--barcode_read` and `--target_read` are the same file).

Clustering uses the base qualities of the extracted sequences. To turn this off, set
`--barcode_max_lowq 0` or `--target_max_lowq 0`.

### Examples

Promoter library (STARR-seq), with the same settings as `run_asso_promoter.sh`:

```bash
python run_barcodex.py --barcode_read Adept_SS_L1_R2.fastq.gz --target_read Adept_SS_L1_R1.fastq.gz \
    --out GP_input --method flank none \
    --barcode_up GTCCTCTTCCCATCT --barcode_down TGGTGGAAGCTACTGTACACCA --barcode_allowed_lens 19,20,21 \
    --threads 40 --mem_gb 80
```

Splicing library combi_6 (merged reads, so both roles read the same file), with the same
settings as `associate_variant_barcode.py` in `run_bc.sh` (see `combi_6_test/run_combi_6.sh`):

```bash
python run_barcodex.py --barcode_read combi_6.extendedFrags.fastq.gz \
    --target_read combi_6.extendedFrags.fastq.gz --out combi_6 \
    --method flank flank --flank_mismatch 2 \
    --target_up tccaatgttccaacctacag --target_down tctttgttctttcagTGAAG --target_min_len 170 \
    --barcode_up GCAGAAAGCACAGAAAGGAA --barcode_down CTACTGATTCGATGCAAGCTT \
    --barcode_temp NNNNATNNNNATNNNNATNNNNATNNNNATNNNNATNN --barcode_temp_mismatch 1 \
    --min_pair_reads 3 --threads 40 --mem_gb 70
```

| `associate_variant_barcode.py` | barcodex |
|---|---|
| `--read1` (variant) / `--read2` (barcode) | `--target_read` / `--barcode_read` |
| flanks for both | `--method flank flank` |
| `--variant_up` / `--variant_down` | `--target_up` / `--target_down` |
| `--variant_check --variant_len 170` | `--target_min_len 170` |
| `--barcode_check --barcode_temp T` | `--barcode_temp T` |
| `--barcode_mismatch 1` | `--barcode_temp_mismatch 1` |
| `--max_mismatches 2` | `--flank_mismatch 2` |
| `--min_barcov 3` | `--min_pair_reads 3` (applied after the clustering) |

## Steps

| step | module | what it does |
|------|--------|--------------|
| S1 ingest   | `fastq.py`, `extract.py`, `ingest.py`, `compaction.py` | One reader process per FASTQ role passes chunks to the parse workers. The workers extract the barcode and the target, count rejects, and aggregate (barcode, target) -> count + low-quality masks in a bounded dict. The dict is written to gz parts, which a background DuckDB compactor merges into Parquet. |
| S2 barcodes | `barcodes.py` | DuckDB barcode census. Barcodes with enough reads ("heavy" barcodes) can be parents. Each barcode is matched to a parent with a pigeonhole seed join and a quality-aware Hamming or Levenshtein distance. Chains of parents are followed to the root by pointer jumping. |
| S3 shards   | `shards.py` | Replaces each barcode by its cluster centre and writes Hive-partitioned shards by hash(centre). |
| S4 targets  | `distance.py`, `targets.py` | Clusters the targets of each barcode, quality-aware, with one process per shard. |
| S5 resolve  | `resolve.py`, `stats.py` | Chooses one target per barcode and writes the result files and the stats. Its tables hold no sequences: barcodes and targets are keyed by `md5_number()`, and the sequences are read again from `target_pairs.tsv` only while the result files are written. `--resolve_only` re-runs only S5. |

Other modules:

* `cli.py`: options, validation, `cmd.log`, `main`
* `steps.py`: order of the steps and `--resume`
* `common.py`: logging, SQL quoting, resources
* `constants.py`
* `selftest.py`

A mismatch is **hard** when both bases are confident (Phred >= `--*_min_qual`, ACGT); it counts
towards `--*_dist`. It is **low** when one of the two bases has low quality or is N; it counts
towards `--*_max_lowq`. A base is low quality only if it was low quality in every read that
carried that sequence.

## Output (tab-separated, one header line)

`<prefix>.barcode_target.details.tsv` has one row per final (barcode, target) pair. Every final
barcode has exactly one target, so each row describes one barcode, one target and that pair:

| column | meaning |
|--------|---------|
| `barcode`, `target` | barcode (centre of its cluster) and its target (centre of its cluster under this barcode) |
| `barcode_reads` | reads of the barcode cluster: the sum of the reads of all raw barcodes clustered into this barcode |
| `n_diff_barcodes` | number of different raw barcodes clustered into this barcode |
| `first_barcode_cov`, `first_barcode_ratio` | reads of the most abundant raw barcode, and `first_barcode_cov / barcode_reads` |
| `second_barcode_cov`, `second_barcode_ratio` | the same for the second most abundant raw barcode (0 if none) |
| `target_reads` | reads of this target under this barcode: the sum of the reads of all raw target sequences clustered into it |
| `n_diff_targets` | number of different raw target sequences clustered into this target under this barcode |
| `first_target_cov`, `first_target_ratio` | reads of the most abundant target sequence, and `first_target_cov / target_reads` |
| `second_target_cov`, `second_target_ratio` | the same for the second most abundant target sequence (0 if none) |

Example: barcode 1 is a cluster of 4 raw barcodes barA, barB, barC, barD with readA >= readB >=
readC >= readD reads. Then `barcode_reads` = readA + readB + readC + readD, `first_barcode_ratio` =
readA / `barcode_reads` and `second_barcode_ratio` = readB / `barcode_reads`. A second ratio far
below the first means barA is the real barcode and the others are sequencing errors or noise.
The target columns work the same way for the target sequences clustered into the target under
this barcode.

The rows are sorted by `barcode_reads` (most first). `target_reads` can be smaller than
`barcode_reads`: reads of the barcode that support other (minor) targets are not counted
(`reads_minor_targets` in the stats).

Example (combi_6; the 180 bp targets are shortened here with `...`):

```
barcode	target	barcode_reads	n_diff_barcodes	first_barcode_cov	first_barcode_ratio	second_barcode_cov	second_barcode_ratio	target_reads	n_diff_targets	first_target_cov	first_target_ratio	second_target_cov	second_target_ratio
ATACATTGTTATTGTGATTAACATTAGGATAGATATTT	GATACACTATGG...GGCACGGGTGAGG	7515	36	7436	0.9895	19	0.0025	7392	720	6283	0.85	55	0.0074
ATAGATTGTTATTTATATGAAAATTGCGATCGGCATAA	GAATGTCACGGT...GCTCACGGATTTTACT	4319	24	4285	0.9921	6	0.0014	4206	442	3511	0.8348	33	0.0078
CTTGATTCACATTTTTATGTGAATCTGCATATGGATAT	GAGTAGTCTTCG...GCCGAGGCATAGGGCGTGGG	3793	10	3781	0.9968	2	0.0005	3779	257	3310	0.8759	34	0.009
```

`<prefix>.stats.tsv` has the columns `step`, `stat`, `count`, `percent` and `description`. The
rows are ordered by step. Stat names start with `reads_` (read-pair counts), `num_` (numbers of
sequences / barcodes / targets) or `mean_` / `median_`. Example (a few rows of each step):

```
step	stat	count	percent	description
1_input	reads_raw_input	93586470	100.00	read pairs in the FASTQ files
2_extraction	reads_target_upstream_not_found	7871550	8.41	read pairs rejected: upstream flank (--target_up) not found
2_extraction	reads_barcode_incorrect_template	3820737	4.08	read pairs rejected: barcode does not match --barcode_temp NNNNATNNNNATNNNNATNNNNATNNNNATNNNNATNN
2_extraction	num_raw_barcodes	3810485	NA	distinct barcode sequences extracted (before barcode clustering)
3_barcode_clustering	num_barcodes_after_clustering	2581082	NA	barcodes (barcode clusters) after clustering
5_target_assignment	num_barcodes_ambiguous	36442	NA	multi-target barcodes NOT resolved: their top target has >= 3 reads (--min_pair_reads) but < 0.8 of the barcode's reads (--min_purity), no dominant target; dropped
6_final_map	reads_final_effective	69897106	74.69	reads supporting the final (barcode, target) pairs
6_final_map	median_barcode_coverage	23	NA	median reads per final barcode (after clustering)
```

All rows:

| step | stats |
|------|-------|
| `1_input` | `reads_raw_input` |
| `2_extraction` | one `reads_<target\|barcode>_<reason>` row per reject reason (target rows first), then `num_raw_barcodes`, `num_raw_targets`, `num_raw_barcode_target_pairs` |
| `3_barcode_clustering` | `reads_dropped_barcode_clustering`, `reads_in_barcode_clustering`, `num_barcodes_after_clustering` |
| `4_target_clustering` | `reads_dropped_target_clustering`, `reads_in_target_clustering`, `num_target_after_clustering` |
| `5_target_assignment` | `reads_` / `num_barcodes_multi_targets`, `reads_` / `num_barcodes_resolved`, `reads_` / `num_barcodes_ambiguous`, `reads_` / `num_barcodes_low_coverage` |
| `6_final_map` | `num_final_barcodes`, `num_final_targets`, `num_final_barcode_target_pairs`, `reads_final_effective`, `mean_` / `median_barcode_coverage`, `mean_` / `median_target_coverage`, `mean_barcodes_per_target` |

* `percent` is filled for `reads_*` rows (`count / reads_raw_input x 100`) and is `NA` otherwise.
* Barcode status in `5_target_assignment`:
  * resolved: multi-target barcode whose top target has >= `--min_pair_reads` reads and a
    purity >= `--min_purity`; kept with that target.
  * ambiguous: multi-target barcode whose top target has enough reads but a purity <
    `--min_purity` (no dominant target); dropped.
  * purity = top target reads / purity reads. Purity reads = the barcode's reads minus the reads
    of its other targets with < `--min_purity_reads` reads (after target clustering; the top
    target always counts). `--min_purity_reads 1` (default): all of the barcode's reads.
    `--min_purity_reads 2`: 1-read targets, mostly noise, do not lower the purity.
  * low coverage: any barcode (single- or multi-target) whose top target has <
    `--min_pair_reads` reads; dropped.
  * `num_final_barcodes` = single-target barcodes that pass `--min_pair_reads` + resolved barcodes.
* The read counts add up:
  * `reads_raw_input` = the reject rows of `2_extraction` + `reads_dropped_barcode_clustering`
    \+ `reads_in_barcode_clustering`
  * `reads_in_barcode_clustering` = `reads_dropped_target_clustering` + `reads_in_target_clustering`
  * `reads_in_target_clustering` = `reads_barcodes_low_coverage` + `reads_barcodes_ambiguous`
    \+ `reads_final_effective` + the reads of resolved barcodes that support a minor target
* Reject rows appear only for the reasons that the chosen settings can produce:
  `*_upstream_not_found`, `*_downstream_not_found`, `*_missing` (empty sequence),
  `barcode_read_too_short` (pos method), `target_too_long` (`--target_max_len`),
  `*_incorrect_length` (`--*_min_len`), `*_length_not_allowed` (`--*_allowed_lens`) and
  `*_incorrect_template` (`--barcode_temp`).
* Each rejected pair is counted once, under the first reason that applies. The checks run in the
  same order as in the `associate_*.py` scripts: target extraction, barcode extraction, target
  filters, barcode filters.

Also in the output directory:

* `cmd.log`: the commands of all runs.
* `<prefix>.meta/`: the intermediate files for `--resolve_only`. You can delete it, or use
  `--clean_meta`.
* Optional: `<prefix>.barcode_map.tsv` (`--barcode_map`) and `<prefix>_barcode.fastq` /
  `<prefix>_target.fastq` (`--fastq`). The barcode map has one row per raw barcode kept by the
  barcode clustering (dropped barcodes are not listed), with the columns `barcode`, `reads` and
  `centre_barcode` (the cluster centre it was merged into).

## Tests

| test file | what it covers |
|-----------|----------------|
| `test_extract.py` | none / pos / flank extraction (Hamming, edlib and exact-then-edlib flanks), length and template filters, template correction |
| `test_cli.py` | options, `--method`, validation, `cmd.log`, `--version` |
| `test_s1_ingest.py` | FASTQ reader, read parsing and reject order, part files, compaction, step S1 |
| `test_s2_s3_barcodes_shards.py` | barcode clustering (S2) and sharding (S3) |
| `test_s4_targets.py` | edit distance, target clustering within a barcode, step S4 |
| `test_s5_resolve.py` | one target per barcode, output columns, stats file by step, `--min_purity_reads` |
| `test_all_steps.py` | all steps on synthetic data (`pos none` and `flank pos` scenarios) |

## Code conventions

* Every function has a docstring with a description, Parameters and Returns.
* Steps inside a function are marked `# stepN : text`, and their parts
  `#      |----   substep text`.
* Options are long snake_case options with the same name as the variable:
  `--max_reads` -> `args.max_reads`.
