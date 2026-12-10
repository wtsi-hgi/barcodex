"""
S5 resolve: one target per barcode, then the result files (DuckDB).

Inputs  (intermediate files in <out>.meta/, written by S1 / S2 / S4):
  target_pairs.tsv           (barcode cluster, target cluster) rows
  barcode_clusters.parquet   per barcode-cluster statistics
  raw_stats.json             raw barcode / target counts, reads kept by the barcode clustering
  ingest_stats.json          read pairs parsed / rejected by the extraction
Outputs:
  <out>.barcode_target.details.tsv   one row per final (barcode, target) pair
  <out>.stats.tsv                    summary numbers (see stats.py)
--resolve_only re-runs this stage from <out>.meta/.

Memory: the tables hold no sequences.  Barcodes and targets are keyed by md5_number() (128 bit,
UHUGEINT); the sequences are read again from target_pairs.tsv only while the result files are
written.
"""

import json
import os
import shutil

from .common import log, log_sub, meta_path, sql_str
from .purity import pattern_noise_file
from .stats import collect_stats, write_stats

PAIR_COLUMNS = ("{'barcode':'VARCHAR', 'barcode_reads':'BIGINT', 'target_rank':'INTEGER', "
                "'target_reads':'BIGINT', 'target_unique':'INTEGER', 'target_seq':'VARCHAR', "
                "'first_cov':'BIGINT', 'second_cov':'BIGINT'}")


def pairs_csv(src):
    """
    SQL table expression that reads target_pairs.tsv (S4 output; no quoting, so no sniffing).
    Parameters:
            -- src: str: path of target_pairs.tsv
    Returns:
            -- str: read_csv(...) expression
    """
    return (
        f"read_csv({sql_str(src)}, "
        "delim='\t', "
        "header=true, "
        "quote='', "
        "escape='', "
        f"columns={PAIR_COLUMNS})"
    )


# ---- steps -----------------------------------------------------------------

def build_noise_table(con, args):
    """
    Without --min_purity_reads: the noise reads of every multi-target barcode (purity.py: 2-means
    cut on log1p counts + beta-binomial test).  Each DISTINCT count pattern is solved once in
    Python; the patterns with noise go through a temporary TSV back into DuckDB.
    Creates table bc_noise (bk, noise_reads), one row per barcode whose noise is removed.
    Parameters:
            -- con: duckdb connection with table pairs
            -- args: argparse.Namespace: out, noise_alpha, noise_nb_size
    Returns:
            -- None: nothing; creates the table
    """
    # step1 : count pattern 'c1,c2,...' (high -> low) of every barcode with more than one target
    log_sub(f"finding noise targets (2-means on log1p counts, beta-binomial test: "
            f"--noise_alpha {args.noise_alpha:g}, --noise_nb_size {args.noise_nb_size:g})")
    con.execute("""
        CREATE OR REPLACE TABLE bc_pattern AS
        SELECT bk, string_agg(target_reads::VARCHAR, ',' ORDER BY target_reads DESC) AS pattern
        FROM pairs
        GROUP BY bk
        HAVING COUNT(*) > 1
    """)

    # step2 : solve the distinct patterns in Python (streamed in batches) -> TSV
    path = args.out + ".purity_noise.tmp.tsv"
    result = con.execute("SELECT DISTINCT pattern FROM bc_pattern")

    def patterns():
        """Yield the distinct patterns, fetched in batches."""
        while True:
            rows = result.fetchmany(100000)
            if not rows:
                return
            for (pattern,) in rows:
                yield pattern

    n_patterns, n_noisy = pattern_noise_file(patterns(), path, args.noise_alpha, args.noise_nb_size)

    # step3 : pattern -> noise reads, joined back to the barcodes
    if n_noisy:
        con.execute(f"""
            CREATE OR REPLACE TABLE bc_noise AS
            SELECT b.bk AS bk, n.noise_reads AS noise_reads
            FROM bc_pattern b
            JOIN read_csv({sql_str(path)}, delim='\t', header=false, quote='', escape='',
                          columns={{'pattern': 'VARCHAR', 'noise_reads': 'BIGINT'}}) n
              USING (pattern)
        """)
    else:
        con.execute("CREATE OR REPLACE TABLE bc_noise (bk UHUGEINT, noise_reads BIGINT)")
    con.execute("DROP TABLE bc_pattern")
    os.remove(path)
    n_barcodes = con.execute("SELECT COUNT(*) FROM bc_noise").fetchone()[0]
    log_sub(f"{n_patterns} distinct count patterns, {n_noisy} with a real noise cut; "
            f"noise removed from {n_barcodes} barcodes")


def assign_targets(con, args, barcode_meta):
    """
    Choose ONE target per barcode (the one with the most reads) and give every barcode a status:
      low_coverage: top pair has < min_pair_reads reads
      ambiguous   : top target holds < min_purity of the barcode's purity reads
      resolved    : barcode had several targets, top one passed both filters
      unique      : barcode had a single target
    Purity = top target reads / purity reads, where purity reads = the barcode's reads minus the
    reads of its noise targets (after target clustering; the top target is never noise):
      --min_purity_reads X : noise = the other targets with < X reads (hard cut-off).  X = 1
                             subtracts nothing (purity = top target reads / barcode reads).
      not set (default)    : noise = the targets below the barcode's 2-means cut, when the cut
                             passes the beta-binomial test (build_noise_table); otherwise nothing.
    Creates tables target_ids, barcode_assign (with noise_reads) and final (status unique /
    resolved).
    Parameters:
            -- con: duckdb connection with tables pairs, tseq (and bc_noise without
               --min_purity_reads)
            -- args: argparse.Namespace: min_pair_reads, min_purity, min_purity_reads
            -- barcode_meta: str: <out>.meta/barcode_clusters.parquet
    Returns:
            -- None: nothing; creates the tables
    """
    # step1 : target ids 1, 2, ... (most reads first; ties: smaller md5 key)
    #   target_id breaks ties between equally covered targets of a barcode.  Such a barcode has a
    #   purity <= 0.5, so with --min_purity > 0.5 the tie never changes the result files.
    con.execute("""
        CREATE OR REPLACE TABLE target_ids AS
        SELECT target AS tk, ROW_NUMBER() OVER (ORDER BY reads DESC, target) AS target_id
        FROM tseq
    """)
    con.execute("DROP TABLE tseq")

    # step2 : reads per (barcode, target id) -- a view, read once by step3
    #   pair_reads = reads of the pair after target clustering, n_variants = number of different
    #   target sequences clustered into the pair, first_/second_cov = the two largest variant
    #   coverages.  One S4 row per (barcode cluster, target cluster): no aggregation needed.
    con.execute("""
        CREATE OR REPLACE VIEW bt AS
        SELECT p.bk, p.barcode_reads, i.target_id, i.tk,
               p.target_reads AS pair_reads, p.target_unique AS n_variants,
               p.first_cov, p.second_cov
        FROM pairs p JOIN target_ids i ON p.tk = i.tk
    """)

    # step3 : ONE target per barcode, its noise reads and its status
    #   GROUP BY + arg_min (most reads, then smallest target_id) instead of a window over all pairs
    #      |----   substep noise reads: hard cut-off (--min_purity_reads) or the bc_noise table
    mpr = args.min_purity_reads
    if mpr is None:
        low_col = "0 AS low_reads"
        noise_sql = "COALESCE(n.noise_reads, 0)"
        noise_join = "LEFT JOIN bc_noise n USING (bk)"
    else:
        # reads of the targets below --min_purity_reads (the top one is added back)
        low_col = (f"COALESCE(SUM(pair_reads) FILTER (WHERE pair_reads < {int(mpr)}), 0) "
                   "AS low_reads")
        noise_sql = f"low_reads - CASE WHEN pair_reads < {int(mpr)} THEN pair_reads ELSE 0 END"
        noise_join = ""
    log_sub("choosing one target per barcode")
    con.execute("""
        CREATE OR REPLACE TABLE barcode_assign AS
        WITH r AS (
            SELECT bk,
                   arg_min({{'target_id': target_id, 'tk': tk, 'n_variants': n_variants,
                             'first_cov': first_cov, 'second_cov': second_cov}},
                           (-pair_reads, target_id))   AS top,
                   MAX(pair_reads)                      AS pair_reads,
                   MAX(barcode_reads)                   AS barcode_reads,
                   COUNT(*)                             AS n_targets,
                   {low_col}
            FROM bt GROUP BY bk),
        s AS (
            SELECT r.*, {noise_sql} AS noise_reads
            FROM r {noise_join})
        SELECT bk, top.target_id AS target_id, top.tk AS tk,
               pair_reads, barcode_reads, top.n_variants AS n_variants,
               top.first_cov AS first_cov, top.second_cov AS second_cov,
               n_targets, noise_reads,
               CASE WHEN pair_reads < {mp} THEN 'low_coverage'
                    WHEN pair_reads * 1.0 / (barcode_reads - noise_reads) < {pur!r}
                         THEN 'ambiguous'
                    WHEN n_targets > 1 THEN 'resolved'
                    ELSE 'unique' END AS status
        FROM s
    """.format(mp=int(args.min_pair_reads), pur=float(args.min_purity),
               low_col=low_col, noise_sql=noise_sql, noise_join=noise_join))
    con.execute("DROP VIEW bt")
    con.execute("DROP TABLE target_ids")
    if mpr is None:
        con.execute("DROP TABLE bc_noise")
    #      |----   substep report the number of barcodes per status
    status_counts = con.execute(
        "SELECT status, COUNT(*) "
        "FROM barcode_assign "
        "GROUP BY status "
        "ORDER BY 2 DESC"
    ).fetchall()
    for status, n in status_counts:
        log_sub(f"barcodes {status:<13} {n}")

    # step4 : final pairs = barcodes whose status is unique / resolved, with their S2 statistics
    #   barcode_clusters.parquet holds every barcode cluster: the inner join keeps all final rows
    con.execute(f"""
        CREATE OR REPLACE TABLE final AS
        SELECT a.bk, a.tk, a.target_id, a.pair_reads, a.barcode_reads, a.n_variants,
               a.first_cov, a.second_cov,
               m."count" AS bc_count, m.n_cluster AS bc_n_cluster,
               m.first_cov AS bc_first_cov, m.second_cov AS bc_second_cov
        FROM barcode_assign a
        JOIN (SELECT md5_number(barcode) AS bk, "count", n_cluster, first_cov, second_cov
              FROM read_parquet({sql_str(barcode_meta)})) m USING (bk)
        WHERE a.status IN ('unique', 'resolved')
    """)


def final_rows_sql(src):
    """
    SQL that adds the barcode and target sequences to the final pairs (one pass over
    target_pairs.tsv; the sequences are never stored in a table).
    Parameters:
            -- src: str: path of target_pairs.tsv
    Returns:
            -- str: SQL query returning barcode, target and the columns of table final
    """
    return (
        "SELECT c.barcode, c.target_seq AS target, f.* "
        f"FROM {pairs_csv(src)} c "
        "JOIN final f ON f.bk = md5_number(c.barcode) AND f.tk = md5_number(c.target_seq)"
    )


def write_details_file(con, args, src):
    """
    Write <out>.barcode_target.details.tsv: one row per final (barcode, target) pair.
    Every final barcode has exactly one target, so the barcode-cluster statistics belong to the
    pair as well.
    Parameters:
            -- con: duckdb connection with table final
            -- args: argparse.Namespace: out
            -- src: str: path of target_pairs.tsv
    Returns:
            -- None: nothing; writes the file
    """
    # step1 : columns of the pair
    #   barcode side (S2): the barcode cluster of the pair
    #     barcode_reads               = reads of all raw barcodes clustered into this barcode
    #     n_diff_barcodes             = raw barcodes clustered into this barcode
    #     first_/second_barcode_cov   = reads of the most / second most abundant raw barcode
    #     first_/second_barcode_ratio = cov / barcode_reads
    #   target side (S4): the target cluster under this barcode
    #     target_reads                = reads of all raw target sequences clustered into this target
    #                                   under this barcode
    #     n_diff_targets              = raw target sequences clustered into this target under this barcode
    #     first_/second_target_cov    = reads of the most / second most abundant target sequence
    #     first_/second_target_ratio  = cov / target_reads
    out = args.out + ".barcode_target.details.tsv"
    log_sub(f"writing {out}")
    con.execute(f"""
        COPY (SELECT barcode, target,
                     bc_count AS barcode_reads,
                     bc_n_cluster AS n_diff_barcodes,
                     bc_first_cov AS first_barcode_cov,
                     round(bc_first_cov * 1.0 / bc_count, 4) AS first_barcode_ratio,
                     bc_second_cov AS second_barcode_cov,
                     round(bc_second_cov * 1.0 / bc_count, 4) AS second_barcode_ratio,
                     pair_reads AS target_reads,
                     n_variants AS n_diff_targets,
                     first_cov AS first_target_cov,
                     round(first_cov * 1.0 / pair_reads, 4) AS first_target_ratio,
                     second_cov AS second_target_cov,
                     round(second_cov * 1.0 / pair_reads, 4) AS second_target_ratio
              FROM ({final_rows_sql(src)})
              ORDER BY bc_count DESC, pair_reads DESC, barcode)
        TO {sql_str(out)} (DELIMITER '\t', HEADER)""")


# ---- stage driver ----------------------------------------------------------

def resolve_pairs(args, threads):
    """
    S5: decide ONE target per barcode and write the two result files.
    A barcode is final when its best target has >= --min_pair_reads reads and >= --min_purity of
    the barcode's reads (status 'unique' or 'resolved').
    Parameters:
            -- args: argparse.Namespace: out, db, mem_gb, min_pair_reads, min_purity,
               min_purity_reads, noise_alpha, noise_nb_size, clean_meta
            -- threads: int: DuckDB threads
    Returns:
            -- None: nothing; results are files
    """
    # step1 : check duckdb and the intermediate files, then open DuckDB
    try:
        import duckdb
    except ImportError:
        raise SystemExit("ERROR: S5 needs duckdb (pip install duckdb). "
                         "The intermediate files are written; rerun later with --resolve_only")
    #      |----   substep locate the intermediate files written by S1 / S2 / S4
    src = meta_path(args, "target_pairs.tsv")
    barcode_meta = meta_path(args, "barcode_clusters.parquet")
    raw_stats_file = meta_path(args, "raw_stats.json")
    for f in (src, barcode_meta, raw_stats_file):
        if not os.path.exists(f):
            raise SystemExit(f"ERROR: {f} not found (run all steps first)")
    with open(raw_stats_file) as fh:
        raw_stats = json.load(fh)
    #      |----   substep ingest_stats.json is missing for work directories of older versions
    ingest_stats_file = meta_path(args, "ingest_stats.json")
    ingest_stats = None
    if os.path.exists(ingest_stats_file):
        with open(ingest_stats_file) as fh:
            ingest_stats = json.load(fh)

    log("S5: resolving barcode -> target with DuckDB ...")
    #      |----   substep DuckDB with the --mem_gb / --threads limits and a spill directory
    con = duckdb.connect(args.db or ":memory:")
    spill = args.out + ".duckdb.tmp"
    memory_mb = int(args.mem_gb * 1000)
    con.execute(f"SET threads={threads}")
    con.execute(f"SET memory_limit={sql_str(f'{memory_mb}MB')}")
    con.execute(f"SET temp_directory={sql_str(spill)}")
    con.execute("SET preserve_insertion_order=false")      # lets DuckDB stream/spill freely

    # step2 : load the (barcode, target cluster) pairs, sequences replaced by their md5 keys
    log_sub("loading (barcode, target cluster) pairs")
    con.execute(f"""
        CREATE OR REPLACE TABLE pairs AS
        SELECT md5_number(barcode) AS bk, md5_number(target_seq) AS tk,
               barcode_reads, target_reads, target_unique, first_cov, second_cov
        FROM {pairs_csv(src)}
    """)

    # step3 : distinct targets with their reads (for the target ids)
    con.execute("""
        CREATE OR REPLACE TABLE tseq AS
        SELECT tk AS target, SUM(target_reads) AS reads
        FROM pairs GROUP BY tk
    """)

    # step4 : noise targets (without --min_purity_reads), one target per barcode (tables
    #         barcode_assign, final) and the statistics
    if args.min_purity_reads is None:
        build_noise_table(con, args)
    assign_targets(con, args, barcode_meta)
    stats = collect_stats(con, raw_stats, ingest_stats, args)
    con.execute("DROP TABLE pairs")

    # step5 : result files
    write_details_file(con, args, src)
    log_sub(f"writing {args.out}.stats.tsv")
    write_stats(args.out + ".stats.tsv", stats)

    # step6 : release DuckDB, delete the spill directory and (--clean_meta) the meta directory
    con.close()
    if not args.db:
        shutil.rmtree(spill, ignore_errors=True)
    if args.clean_meta:
        shutil.rmtree(meta_path(args), ignore_errors=True)
