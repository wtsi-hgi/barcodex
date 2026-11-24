"""
Targets longer than 256 bp (no length limit, --target_max_len) and --do_rc (both reads of a pair
searched again as reverse complements).
"""

import json
import os
import random
import threading
import unittest

from helpers import TempDirTestCase, read_parquet
from barcodex.cli import main
from barcodex.compaction import Compactor
from barcodex.extract import ExtractSpec, SequenceExtractor, reject_reason_order
from barcodex.ingest import (COMPLEMENT, flush_part, ingest_chunk, make_lowq_table,
                             make_sequence_tables)
from barcodex.targets import init_s4_worker, pack_key, run_groups, unpack_key

BUP, BDOWN = "TGTGTGGAATTGTGCGTACG", "CCTAGGCAGCTATGACCATG"
TUP, TDOWN = "GCTGCTCTAGAATGGCTAGC", "AAGCTTGGCGGTGGCGGGTC"


def revcomp(seq):
    """Reverse complement of a str."""
    return seq.encode().translate(COMPLEMENT)[::-1].decode()


def fastq_bytes(records):
    """FASTQ chunk (bytes) of [(sequence, quality or None)]."""
    return b"".join(b"@r\n%s\n+\n%s\n" % (s.encode(), (q or "I" * len(s)).encode())
                    for s, q in records)


def parse(barcode_records, target_records, barcode_spec, target_spec, use_qual=False,
          do_rc=False):
    """Run ingest_chunk on one chunk pair; returns (n_reads, agg, rejects, info)."""
    cfg = {"use_barcode_qual": use_qual, "use_target_qual": use_qual, "do_rc": do_rc,
           "reject_rank": {key: rank for rank, (key, _) in
                           enumerate(reject_reason_order(barcode_spec, target_spec))}}
    tables = make_sequence_tables() + (make_lowq_table(33, 20), make_lowq_table(33, 20))
    agg, rejects, info = {}, {}, {}
    n = ingest_chunk(fastq_bytes(barcode_records), fastq_bytes(target_records), cfg, agg,
                     tables, (SequenceExtractor(barcode_spec), SequenceExtractor(target_spec)),
                     rejects, info)
    return n, agg, rejects, info


BARCODE_SPEC = ExtractSpec("barcode", method="flank", up=BUP, down=BDOWN, flank_mismatch=2)
TARGET_SPEC = ExtractSpec("target", method="flank", up=TUP, down=TDOWN, flank_mismatch=2)


class TestDoRc(unittest.TestCase):

    BARCODE = "ACGTACGTAAACCCGGGTTT"
    TARGET = "GATTACA" * 50                                        # 350 bp

    def read(self):
        return "CCCC" + BUP + self.BARCODE + BDOWN + "GG" + TUP + self.TARGET + TDOWN + "AAAA"

    def test_forward_read_needs_no_rc(self):
        _, agg, rejects, info = parse([(self.read(), None)], [(self.read(), None)],
                                      BARCODE_SPEC, TARGET_SPEC, do_rc=True)
        self.assertEqual(list(agg), [(self.BARCODE + "\t" + self.TARGET).encode()])
        self.assertEqual((rejects, info), ({}, {}))

    def test_reverse_read_without_do_rc_is_rejected(self):
        read = revcomp(self.read())
        _, agg, rejects, _ = parse([(read, None)], [(read, None)], BARCODE_SPEC, TARGET_SPEC)
        self.assertEqual(agg, {})
        self.assertEqual(rejects, {"target_upstream_not_found": 1})

    def test_reverse_read_with_do_rc(self):
        read = revcomp(self.read())
        _, agg, rejects, info = parse([(read, None)], [(read, None)], BARCODE_SPEC, TARGET_SPEC,
                                      do_rc=True)
        self.assertEqual(list(agg), [(self.BARCODE + "\t" + self.TARGET).encode()])
        self.assertEqual(rejects, {})
        self.assertEqual(info, {"rc_read_pairs": 1})

    def test_mixed_strands_are_never_combined(self):
        # barcode read forward, target read reverse (and vice versa): no orientation has both
        forward, reverse = self.read(), revcomp(self.read())
        for barcode_read, target_read in ((forward, reverse), (reverse, forward)):
            _, agg, rejects, info = parse([(barcode_read, None)], [(target_read, None)],
                                          BARCODE_SPEC, TARGET_SPEC, do_rc=True)
            self.assertEqual(agg, {})
            self.assertEqual(sum(rejects.values()), 1)
            self.assertEqual(info, {})

    def test_failing_both_ways_counts_the_further_reason(self):
        # reverse read with a broken barcode downstream flank: forward fails at the target
        # upstream flank, the reverse complement gets further (barcode downstream flank)
        read = revcomp(self.read().replace(BDOWN, "A" * len(BDOWN)))
        _, _, rejects, _ = parse([(read, None)], [(read, None)], BARCODE_SPEC, TARGET_SPEC,
                                 do_rc=True)
        self.assertEqual(rejects, {"barcode_downstream_not_found": 1})

    def test_rc_reverses_the_qualities(self):
        # one low-quality base at target position 3 of the forward read
        read = self.read()
        start = read.index(TUP) + len(TUP)
        qual = ["I"] * len(read)
        qual[start + 3] = "#"
        rc_read, rc_qual = revcomp(read), "".join(qual)[::-1]
        _, agg, _, _ = parse([(rc_read, rc_qual)], [(rc_read, rc_qual)], BARCODE_SPEC,
                             TARGET_SPEC, use_qual=True, do_rc=True)
        value = agg[(self.BARCODE + "\t" + self.TARGET).encode()]
        target_mask = value >> (32 + 64)
        self.assertEqual(target_mask, 1 << (len(self.TARGET) - 1 - 3))


class TestTargetMaxLen(unittest.TestCase):

    def test_no_limit_by_default(self):
        target = "A" * 2000
        self.assertEqual(SequenceExtractor(ExtractSpec("target")).locate(target.encode()),
                         (0, 2000))

    def test_max_len(self):
        spec = ExtractSpec("target", max_len=100)
        self.assertEqual(SequenceExtractor(spec).locate(b"A" * 101), "target_too_long")
        self.assertEqual(SequenceExtractor(spec).locate(b"A" * 100), (0, 100))


class TestLongTargetMasks(TempDirTestCase):

    def test_flush_and_compact_long_target_mask(self):
        parts = os.path.join(self.tmp, "parts")
        tuples = os.path.join(self.tmp, "tuples")
        os.makedirs(parts)
        os.makedirs(tuples)
        abort = threading.Event()
        n = 300
        key = b"AAAA\t" + b"C" * n
        short = b"GGGG\tTTTT"
        # positions 0, 1 (extra bits) and 299 (tm0) low in read 1; 0 and 299 in read 2
        mask1 = (1 << (n - 1)) | (1 << (n - 2)) | 1
        mask2 = (1 << (n - 1)) | 1
        # extra bits all 0 in read 3 of another target: NULL wins the AND
        key3 = b"TTTT\t" + b"G" * n
        flush_part({key: (mask1 << 96) | 1, key3: (mask1 << 96) | 1}, parts, 0, 0, 0, abort)
        flush_part({key: (mask2 << 96) | 2, short: 1, key3: (1 << 96) | 1}, parts, 1, 0, 0,
                   abort)
        Compactor(self.tmp, 1, 1, batch=10, fanout=10).finish()
        rows = read_parquet(tuples + "/t*.parquet",
                            "SELECT barcode, cnt, tm0, tmx FROM t ORDER BY barcode")
        self.assertEqual(rows[0], ("AAAA", 3, 1, "1" + "0" * (n - 256 - 1)))
        self.assertEqual(rows[1], ("GGGG", 1, 0, None))
        self.assertEqual(rows[2], ("TTTT", 2, 1, None))

    def test_pack_key_round_trip(self):
        for length in (1, 254, 255, 256, 1000, 70000):
            packed = bytes((length + 3) >> 2)
            self.assertEqual(unpack_key(pack_key(packed, length)), (packed, length))

    def test_run_groups_long_targets(self):
        rnd = random.Random(3)
        target = "".join(rnd.choice("ACGT") for _ in range(800))
        variant = target[:500] + ("A" if target[500] != "A" else "C") + target[501:]
        init_s4_worker({"max_parents": 200, "max_dp_group": 1000})
        import io
        out = io.StringIO()
        # the variant's mismatching base (position 500) is low quality -> extra bits
        tmx = format(1 << (800 - 1 - 500 - 256), f"0{800 - 256}b")
        run_groups([("BC1", target, 50, 0, 0, 0, 0, None), ("BC1", variant, 3, 0, 0, 0, 0, tmx)],
                   out, None, None, (0, 5, 1, 5.0, 1.0, True))
        lines = [line.split("\t") for line in out.getvalue().splitlines()]
        # max_hard 0: the variant joins the target only because its difference is low quality
        self.assertEqual(len(lines), 1)
        self.assertEqual((lines[0][3], lines[0][5]), ("53", target))


class TestPacbioLikeRun(TempDirTestCase):

    def test_long_targets_both_strands(self):
        rnd = random.Random(11)

        def random_seq(n):
            return "".join(rnd.choice("ACGT") for _ in range(n))

        template = "NNNNATNNNNATNNNNATNN"
        truth = {}
        while len(truth) < 60:
            barcode = "".join(rnd.choice("ACGT") if c == "N" else c for c in template)
            truth[barcode] = random_seq(rnd.choice((400, 600, 900)))
        path = os.path.join(self.tmp, "reads.fq")
        n_reads = 0
        with open(path, "w") as fo:
            for barcode, target in truth.items():
                for _ in range(6):
                    read = (random_seq(30) + BUP + barcode + BDOWN + random_seq(40) + TUP
                            + target + TDOWN + random_seq(30))
                    # scattered low-quality bases (target masks of > 256 bp use tmx)
                    qual = "".join("#" if rnd.random() < 0.01 else "I" for _ in read)
                    if rnd.random() < 0.5:
                        read, qual = revcomp(read), qual[::-1]
                    n_reads += 1
                    fo.write(f"@r{n_reads}\n{read}\n+\n{qual}\n")
        out = os.path.join(self.tmp, "pb")
        main(["--barcode_read", path, "--target_read", path, "--out", out,
              "--method", "flank", "flank", "--barcode_up", BUP, "--barcode_down", BDOWN,
              "--barcode_temp", template, "--target_up", TUP, "--target_down", TDOWN,
              "--do_rc", "--threads", "2", "--mem_gb", "2", "--chunk", "50", "--shards", "2"])
        got = {}
        with open(out + ".barcode_target.details.tsv") as fh:
            next(fh)
            for line in fh:
                fields = line.split("\t")
                got[fields[0]] = fields[1]
        self.assertEqual(got, truth)
        with open(out + ".meta/ingest_stats.json") as fh:
            stats = json.load(fh)
        self.assertEqual(stats["extracted_read_pairs"], n_reads)
        self.assertGreater(stats["rc_read_pairs"], n_reads // 4)
        with open(out + ".stats.tsv") as fh:
            self.assertIn("reads_reverse_complemented", fh.read())


if __name__ == "__main__":
    unittest.main()
