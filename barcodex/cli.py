"""
Command line: 
options, validation, the command log and the entry point main().
"""

import argparse
import os
import shlex
import socket
import sys
from datetime import datetime

from . import __version__
from .common import default_mem_gb, default_threads, log
from .extract import METHODS, spec_from_args, validate_spec

# file that collects the command of every run
CMD_LOG = "cmd.log"

# ---- options ---------------------------------------------------------------

def add_extraction_options(group, role):
    """
    Add options for extracting sequences
    Parameters:
        -- group: argparse argument group
        -- role: str: 'barcode' or 'target'
    Returns:
        -- None: nothing
    """
    group.add_argument(f"--{role}_start",        type = int, default = 0,    help = "method pos: 0-based start")
    group.add_argument(f"--{role}_len",          type = int, default = 0,    help = "method pos: length (0 = to the end of the read)")
    group.add_argument(f"--{role}_up",           type = str, default = None, help = "method flank: upstream flanking sequence")
    group.add_argument(f"--{role}_down",         type = str, default = None, help = "method flank: downstream flanking sequence")
    group.add_argument(f"--{role}_min_len",      type = int, default = None, help = f"reject {role}s shorter than this (not set = no minimum)")
    if role == "target":
        group.add_argument(f"--{role}_max_len",  type = int, default = None, help = f"reject {role}s longer than this (not set = no maximum)")
    group.add_argument(f"--{role}_allowed_lens", type = str, default = None, help = f"keep only {role}s of lengths, e.g. '19,20,21'")


def parse_args(argv = None):
    """
    Define and parse the command line
    Parameters:
        -- argv: list[str] or None: argument list (None = sys.argv[1:])
    Returns:
        -- argparse.Namespace: parsed options
    """
    ap = argparse.ArgumentParser(
        prog            = "barcodex",
        description     = "Fast quality-aware barcode -> target association",
        formatter_class = argparse.ArgumentDefaultsHelpFormatter
    )

    ap.add_argument("--barcode_read",   type = str, nargs = "+", help = "Fastq files of barcodes")
    ap.add_argument("--target_read",    type = str, nargs = "+", help = "Fastq files of targets")
    ap.add_argument("--out",            type = str,              help="output prefix")
    ap.add_argument("--method",         type = str, nargs = 2,   choices = METHODS, metavar = ("BARCODE", "TARGET"),
                                        help = "method for barcode and target extraction from their reads."
                                               "none (the whole read), pos (by position), flank (between flanking sequences)."
                                               "eg: --method flank pos, flank for barcode, pos for target")
    ap.add_argument("--flank_mismatch", type = int, default = 2,
                                        help = "the max mismatches allowed in the flanking sequences "
                                               "when using the flank method")
    ap.add_argument("--do_rc",          action = "store_true",
                                        help = "read pairs whose barcode and target are not both found on the forward strand "
                                               "are searched again with BOTH reads reverse-complemented "
                                               "(e.g. PacBio reads of either strand)")

    g = ap.add_argument_group("barcode extraction")
    add_extraction_options(g, "barcode")

    g.add_argument("--barcode_temp",          type = str,   default = None, help = "the template sequence of barcode, eg: NNNNATNNNNATNNNNATNN")
    g.add_argument("--barcode_temp_mismatch", type = int,   default = 1,    help = "the max mismatches allowed in the barcode sequence")

    g = ap.add_argument_group("barcode clustering")
    g.add_argument("--barcode_dist",          type = int,   default = 1,    help = "the max dist/edits using to cluster barcodes")
    g.add_argument("--barcode_max_lowq",      type = int,   default = 1,    help = "the max mismatches at low quality bases, 0 = ignore quality")
    g.add_argument("--barcode_min_qual",      type = int,   default = 20,   help = "the min Phred quality score to consider a base as high quality")
    g.add_argument("--barcode_indel",         type = int,   default = 0,    help = "the max indels in a barcode")
    g.add_argument("--barcode_ratio",         type = float, default = 5.0,  help = "barcode parent count >= ratio x child count")
    g.add_argument("--min_child_reads",       type = int,   default = 1,    help = "speed-up: barcodes with fewer reads than this are skipped in the clustering")
    g.add_argument("--min_barcode_reads",     type = int,   default = None, help = "drop barcodes with fewer reads that match no parent (default: --min_pair_reads)")

    g = ap.add_argument_group("target extraction")
    add_extraction_options(g, "target")

    g = ap.add_argument_group("target clustering")
    g.add_argument("--target_dist",           type = int,   default = 2,    help = "the max dist/edits using to cluster targets")
    g.add_argument("--target_max_lowq",       type = int,   default = 5,    help = "the max mismatches at low quality bases, 0 = ignore quality")
    g.add_argument("--target_min_qual",       type = int,   default = 20,   help = "the min Phred quality score to consider a base as high quality")
    g.add_argument("--target_max_indel",      type = int,   default = 1,    help = "the max indels in a target")
    g.add_argument("--target_ratio",          type = float, default = 5.0,  help = "target parent count >= ratio x child count")
    g.add_argument("--target_lowq_ratio",     type = float, default = 1.0,  help = "same, when differences are only at low-quality bases")

    g = ap.add_argument_group("pairing resolution")
    g.add_argument("--min_pair_reads",        type = int,   default = 2,    help = "the min reads supporting the (barcode, target) pair")
    g.add_argument("--min_purity",            type = float, default = 0.8,  help = "the min fraction of a barcode's reads supporting its top target")
    g.add_argument("--min_purity_reads",      type = int,   default = None, help = "hard cut-off: purity counts only the targets with >= X reads after clustering, "
                                                                                   "purity = top target reads / reads of those targets (1 = all reads). "
                                                                                   "Not set (default): noise targets are found per barcode by a 2-means cut on "
                                                                                   "log1p counts, kept only if a beta-binomial test passes (--noise_alpha, --noise_nb_size)")
    g.add_argument("--noise_alpha",           type = float, default = 0.01, help = "without --min_purity_reads: significance level of the beta-binomial test that the "
                                                                                   "smallest signal target is above the noise targets")
    g.add_argument("--noise_nb_size",         type = float, default = 10.0, help = "without --min_purity_reads: negative-binomial size r of the read counts per target "
                                                                                   "(PCR overdispersion, variance = mu + mu^2/r; smaller = stricter, large = Poisson)")
    
    g.add_argument("--db",                                  default = "",   help = "DuckDB file to keep (default: in-memory, spills to <out>.duckdb.tmp)")
    g.add_argument("--resolve_only",          action = "store_true",        help = "skip S1-S4, re-run S5 on the existing <out>.meta/ files")
    g.add_argument("--no_resolve",            action = "store_true",        help = "stop after S4 (writes only <out>.meta/target_pairs.tsv)")
    g.add_argument("--clean_meta",            action = "store_true",        help = "delete <out>.meta")

    g = ap.add_argument_group("resources")
    g.add_argument("--threads",               type = int,   default = default_threads(), help = "worker processes")
    g.add_argument("--mem_gb",                type = float, default = default_mem_gb(),  help = "RAM limit")
    g.add_argument("--shards",                type = int,   default = 64,                help = "number of S3/S4 shards")
    g.add_argument("--chunk",                 type = int,   default = 100000,            help = "reads per parse chunk")
    g.add_argument("--agg_entries",           type = int,   default = 0,                 help = "max aggregated (barcode,target) per worker before a part is written (0 = derive from --mem_gb)")
    g.add_argument("--compact_parts",         type = int,   default = 12,                help = "compact text parts into parquet when X are pending")
    g.add_argument("--merge_files",           type = int,   default = 6,                 help = "merge X same-level parquet files into the next level")
    g.add_argument("--max_cand",              type = int,   default = 5000,              help = "seeds shared by more than X heavy barcodes are ignored")
    g.add_argument("--max_dp_group",          type = int,   default = 1000,              help = "barcodes with more distinct target variants than X skip the process")
    g.add_argument("--max_parents",           type = int,   default = 200,               help = "within one barcode, each target is compared only with X most abundant targets")
    g.add_argument("--tmp",                   type = str,   default = "",                help = "parent dir for the work dir (default: next to --out)")
    g.add_argument("--keep_tmp",              action = "store_true")
    g.add_argument("--resume",                action = "store_true")
    g.add_argument("--no_pigz",               action = "store_true")
    g.add_argument("--max_reads",             type = int,   default = 0,                 help = "pilot run: only use the first X reads")

    ap.add_argument("--phred_offset",         type = int,   default = 33)
    ap.add_argument("--barcode_map",          action="store_true",                       help = "write barcode -> centre table")
    ap.add_argument("--fastq",                action="store_true",                       help = "write representative FASTQ pair")
    ap.add_argument("--selftest",             action="store_true",                       help = "run on synthetic data and exit")
    ap.add_argument("--version",              action="version",                          version="%(prog)s " + __version__)

    return ap.parse_args(argv)


# ---- validation ------------------------------------------------------------

def resolve_option_errors(args):
    """
    Problems in the S5 options (checked for a full run and for --resolve_only).
    Parameters:
            -- args: argparse.Namespace: min_purity_reads, noise_alpha, noise_nb_size
    Returns:
            -- list[str]: error messages (empty when the options are valid)
    """
    errors = []
    if args.min_purity_reads is not None and args.min_purity_reads < 1:
        errors.append("--min_purity_reads must be >= 1")
    if not 0 < args.noise_alpha < 1:
        errors.append("--noise_alpha must be > 0 and < 1")
    if args.noise_nb_size <= 0:
        errors.append("--noise_nb_size must be > 0")
    return errors


def validate_args(args):
    """
    Check the inputs and the extraction options before any work starts.
    Parameters:
            -- args: argparse.Namespace: parsed options
    Returns:
            -- None: nothing (raises SystemExit with all problems found)
    """
    # step1 : input files and the required --method
    errors = []
    if not args.barcode_read or not args.target_read:
        errors.append("--barcode_read and --target_read are required")
    elif len(args.barcode_read) != len(args.target_read):
        errors.append("--barcode_read and --target_read need the same number of files")
    if not args.method:
        errors.append("--method is required, e.g. --method flank none "
                      f"(barcode method, target method; each one of {', '.join(METHODS)})")
    # step2 : extraction options of both roles
    for role in ("barcode", "target"):
        try:
            errors += validate_spec(spec_from_args(args, role, True))
        except ValueError as e:
            errors.append(f"--{role}_allowed_lens: {e}")
    errors += resolve_option_errors(args)
    if errors:
        raise SystemExit("ERROR:\n  " + "\n  ".join(errors))
    # step3 : flank method without a length filter can produce very short barcodes (S2 seeds)
    barcode_spec = spec_from_args(args, "barcode", require_full_len=True)
    if barcode_spec.method == "flank" and not (barcode_spec.allowed_lens or barcode_spec.min_len
                                               or barcode_spec.template):
        log("NOTE: barcode method flank without a length filter: very short barcodes "
            "can make S2 fail ('barcodes too short'); consider --barcode_allowed_lens, "
            "--barcode_min_len or --barcode_temp")


# ---- command log -----------------------------------------------------------

def command_text(argv):
    """
    The command as a copy-and-paste-able shell text: program, then one option per line.
    Parameters:
            -- argv: list[str] or None: arguments given to main() (None = sys.argv[1:])
    Returns:
            -- str: command text (lines joined with ' \\' line continuations)
    """
    # step1 : program: python <script> / python -m barcodex / installed command
    if argv is None:
        script, argv = sys.argv[0], sys.argv[1:]
        if script.endswith("__main__.py"):
            program = "python -m barcodex"
        elif script.endswith(".py"):
            program = "python " + shlex.quote(os.path.abspath(script))
        else:
            program = shlex.quote(script)
    else:
        program = "barcodex"
    # step2 : one line per option and its values
    lines = [program]
    for arg in argv:
        if arg.startswith("--") or len(lines) == 1:
            lines.append(shlex.quote(arg))
        else:
            lines[-1] += " " + shlex.quote(arg)
    return " \\\n    ".join(lines)


def write_cmd_log(args, argv):
    """
    Append the command of this run to <output dir>/cmd.log (date, version, host, working
    directory and the command), so the run can be documented and repeated.
    Parameters:
            -- args: argparse.Namespace: uses args.out
            -- argv: list[str] or None: arguments given to main()
    Returns:
            -- str: path of the log file
    """
    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, CMD_LOG)
    with open(path, "a") as fo:
        stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        fo.write(f"# {stamp}  barcodex {__version__}  host {socket.gethostname()}\n")
        fo.write(f"cd {shlex.quote(os.getcwd())}\n{command_text(argv)}\n\n")
    return path


# ---- entry point -----------------------------------------------------------

def main(argv=None):
    """
    Parse the command line and run the steps (S1..S5), the self-test or S5 only.
    Parameters:
            -- argv: list[str] or None: argument list (None = sys.argv[1:])
    Returns:
            -- None: nothing (exits with a message on invalid input)
    """
    # step1 : parse; --selftest leaves early
    args = parse_args(argv)
    if args.selftest:
        from .selftest import selftest
        return selftest()
    if not args.out:
        raise SystemExit("ERROR: --out is required")
    threads = max(1, args.threads)
    # step2 : --resolve_only: S5 only
    if args.resolve_only:
        errors = resolve_option_errors(args)
        if errors:
            raise SystemExit("ERROR:\n  " + "\n  ".join(errors))
        log(f"command written to {write_cmd_log(args, argv)}")
        from .resolve import resolve_pairs
        resolve_pairs(args, threads)
        return
    # step3 : validate the options, record the command, then run S1 -> S5
    validate_args(args)
    log(f"command written to {write_cmd_log(args, argv)}")
    from .steps import run_steps
    run_steps(args, threads)
