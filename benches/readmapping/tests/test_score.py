"""Read-mapping scorer, asserted on hand-computed cases.

Truth layout used by every case: pair p (1-based) has mate 1 on contig c1 at
0-based [1000p, 1000p + 100) on the forward strand and mate 2 at
[1000p + 200, 1000p + 300) on the reverse strand. A perfect record puts a mate
at its truth start (SAM positions are 1-based) with a 100M CIGAR. Records carry
SEQ ``*`` unless a test checks the sequence length against the CIGAR.
"""

import gzip
import importlib.util
import tomllib
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "nbb_readmapping_score", Path(__file__).resolve().parents[1] / "score.py"
)
assert _spec is not None
assert _spec.loader is not None
score = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(score)

TRUTH_HEADER = "pair\tmate\tcontig\tstart0\tend0\tstrand\teligible\n"
FORWARD_PROPER = {1: 99, 2: 147}
REVERSE_PROPER = {1: 83, 2: 163}


def truth_rows(pairs, *, eligible=1):
    """Return truth lines for the given pair numbers."""
    return [
        f"{p}\t1\tc1\t{1000 * p}\t{1000 * p + 100}\t+\t{eligible}\n"
        f"{p}\t2\tc1\t{1000 * p + 200}\t{1000 * p + 300}\t-\t{eligible}\n"
        for p in pairs
    ]


def record(name, flag, contig, pos, mapq, cigar="100M", *, seq="*"):
    """Return one SAM line; SEQ is ``*`` unless a test needs a sequence."""
    qual = "*" if seq == "*" else "I" * len(seq)
    return f"{name}\t{flag}\t{contig}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t{seq}\t{qual}\n"


def perfect(pair, mate, *, mapq=60, name_suffix=True, flag=None):
    """Return the SAM line of a mate placed exactly at its truth interval."""
    start = 1000 * pair + (0 if mate == 1 else 200)
    default_flag = FORWARD_PROPER[mate]
    name = f"r{pair}/{mate}" if name_suffix else f"r{pair}"
    return record(name, flag or default_flag, "c1", start + 1, mapq)


def evaluator_inputs(tmp_path, truth):
    rows = [line.split() for line in "".join(truth).splitlines()]
    names = []
    for mate in sorted({r[1] for r in rows}):
        name = f"reads_{mate}.fastq"
        names.append(name)
        with (tmp_path / name).open("w") as stream:
            for pair, m, _, start, end, strand, _ in rows:
                if m == mate:
                    n = int(end) - int(start)
                    base = "A" if strand == "+" else "T"
                    stream.write(f"@r{pair}/{m}\n{base * n}\n+\n{'I' * n}\n")
    (tmp_path / "manifest.tsv").write_text(
        "sample\ttech\tfiles\ntest\t"
        + ("illumina" if len(names) == 2 else "ont")
        + "\t"
        + ",".join(names)
        + "\n"
    )
    length = max(20_000, max(int(r[4]) for r in rows) + 10_000)
    if length >= 100_000:
        length = max(length, 1_000_000)
    (tmp_path / "ref.fa").write_text(
        "".join(f">{c}\n{'A' * length}\n" for c in ("c1", "c2"))
    )


def run(tmp_path, truth, sam):
    """Score a SAM given as lines against truth lines; return the metrics."""
    if not (tmp_path / "reads.fastq.gz").exists():
        evaluator_inputs(tmp_path, truth)
    else:
        (tmp_path / "manifest.tsv").write_text(
            "sample\ttech\tfiles\ntest\tont\treads.fastq.gz\n"
        )
    (tmp_path / "truth.tsv").write_text(TRUTH_HEADER + "".join(truth))
    (tmp_path / "out.sam").write_text("@HD\tVN:1.6\n" + "".join(sam))
    return score.score_run(tmp_path, tmp_path / "out.sam", tmp_path, 1.0)


def test_score_run_perfect_mapping_scores_one(tmp_path):
    sam = [perfect(1, 1), perfect(1, 2), perfect(2, 1), perfect(2, 2)]

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is False
    assert metrics["f1"] == 1.0
    assert metrics["precision"] == 1.0
    assert metrics["recall"] == 1.0
    assert metrics["frac_mapped"] == 1.0
    assert metrics["frac_pair_ok"] == 1.0
    assert metrics["wrong_q30"] == 0.0
    assert metrics["n_reads"] == 4
    assert metrics["n_excluded"] == 0


@pytest.mark.parametrize(
    ("pos", "cigar", "expected_recall"),
    [
        (1001, "100M", 1.0),
        (1034, "100M", 1.0),  # shift 33: IoU 67/133 = 0.504
        (1035, "100M", 0.5),  # shift 34: IoU 66/134 = 0.493
        (1001, "50M50S", 1.0),  # IoU exactly 0.5
        (1001, "49M51S", 0.5),  # IoU 0.49
        (1001, "10S90M", 1.0),  # soft clip is outside the reference span
        (1001, "40M20D60M", 1.0),  # deletion widens the span to 120: IoU 0.83
    ],
)
def test_score_run_uses_interval_overlap(tmp_path, pos, cigar, expected_recall):
    sam = [record("r1/1", 99, "c1", pos, 60, cigar), perfect(1, 2)]

    metrics = run(tmp_path, truth_rows([1]), sam)

    assert metrics["recall"] == expected_recall


@pytest.mark.parametrize(
    ("flag", "contig"),
    [
        (115, "c1"),  # reverse strand instead of forward
        (99, "c2"),  # wrong contig
    ],
)
def test_score_run_wrong_strand_or_contig_is_wrong(tmp_path, flag, contig):
    sam = [record("r1/1", flag, contig, 1001, 60), perfect(1, 2)]

    metrics = run(tmp_path, truth_rows([1]), sam)

    assert metrics["recall"] == 0.5
    assert metrics["precision"] == 0.5


def test_score_run_picks_the_mapq_threshold_with_the_best_f1(tmp_path):
    sam = [
        perfect(1, 1, mapq=60),
        perfect(1, 2, mapq=40),
        record("r2/1", 99, "c1", 2501, 5),  # wrong place, low MAPQ
        record("r2/2", 147, "c1", 9201, 0),
    ]

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["mapq_threshold"] == 40
    assert metrics["oracle_f1"] == pytest.approx(2 / 3)
    assert metrics["f1"] == 0.5
    assert metrics["precision"] == 0.5
    assert metrics["recall"] == 0.5


def test_score_run_counts_unmapped_and_missing_reads_as_misses(tmp_path):
    sam = [
        perfect(1, 1),
        perfect(1, 2),
        record("r2/1", 69, "*", 0, 0, "*"),  # flag 4 set: unmapped
    ]

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["frac_mapped"] == 0.5
    assert metrics["recall"] == 0.5
    assert metrics["precision"] == 1.0
    assert metrics["f1"] == pytest.approx(2 / 3)


def test_score_run_ignores_secondary_and_supplementary_records(tmp_path):
    sam = [
        perfect(1, 1),
        perfect(1, 2),
        record("r1/1", 99 + 256, "c1", 5001, 60),
        record("r1/2", 147 + 2048, "c1", 5001, 60),
    ]

    metrics = run(tmp_path, truth_rows([1]), sam)

    assert metrics["f1"] == 1.0
    assert metrics["n_dup_records"] == 0


def test_score_run_scores_the_first_primary_record_of_a_read(tmp_path):
    sam = [
        record("r1/1", 99, "c1", 5001, 60),  # wrong, first
        perfect(1, 1),  # right, duplicate
        perfect(1, 2),
    ]

    metrics = run(tmp_path, truth_rows([1]), sam)

    assert metrics["recall"] == 0.5
    assert metrics["n_dup_records"] == 1


def test_score_run_leaves_ineligible_reads_out_of_every_denominator(tmp_path):
    truth = truth_rows([1]) + truth_rows([2], eligible=0)
    sam = [perfect(1, 1), perfect(1, 2), record("r2/1", 99, "c2", 7, 60)]

    metrics = run(tmp_path, truth, sam)

    assert metrics["n_reads"] == 2
    assert metrics["n_excluded"] == 2
    assert metrics["f1"] == 1.0
    assert metrics["frac_mapped"] == 1.0


def test_score_run_reports_wrong_reads_at_mapq_30_or_more(tmp_path):
    sam = [
        perfect(1, 1),
        perfect(1, 2),
        perfect(2, 1),
        record("r2/2", 147, "c1", 9201, 31),  # wrong at MAPQ 31
        record("r3/1", 99, "c1", 9201, 29),  # wrong below 30, not counted
    ]

    metrics = run(tmp_path, truth_rows([1, 2, 3]), sam)

    assert metrics["wrong_q30"] == 0.25


def test_score_run_pair_ok_needs_both_mates_correct_and_the_proper_flag(tmp_path):
    sam = [
        perfect(1, 1),
        perfect(1, 2),
        perfect(2, 1, flag=97),  # paired but not proper
        perfect(2, 2, flag=145),
        perfect(3, 1),
        record("r3/2", 147, "c1", 9201, 60),  # second mate wrong
    ]

    metrics = run(tmp_path, truth_rows([1, 2, 3]), sam)

    assert metrics["frac_pair_ok"] == pytest.approx(1 / 3)


def test_score_run_takes_the_mate_from_the_flags_when_names_have_no_suffix(tmp_path):
    sam = [perfect(1, 1, name_suffix=False), perfect(1, 2, name_suffix=False)]

    metrics = run(tmp_path, truth_rows([1]), sam)

    assert metrics["f1"] == 1.0


def test_score_run_does_not_depend_on_record_order(tmp_path):
    sam = [perfect(1, 1), perfect(2, 2, mapq=7), perfect(1, 2), perfect(2, 1)]
    truth = truth_rows([1, 2])

    forward = run(tmp_path, truth, sam)
    backward = run(tmp_path, truth, sam[::-1])

    assert forward == backward


def test_score_run_accepts_reverse_first_mates(tmp_path):
    truth = [
        "1\t1\tc1\t1000\t1100\t-\t1\n",
        "1\t2\tc1\t1200\t1300\t+\t1\n",
    ]
    sam = [
        record("r1/1", REVERSE_PROPER[1], "c1", 1001, 60),
        record("r1/2", REVERSE_PROPER[2], "c1", 1201, 60),
    ]

    metrics = run(tmp_path, truth, sam)

    assert metrics["f1"] == 1.0
    assert metrics["frac_pair_ok"] == 1.0


@pytest.mark.parametrize(
    ("sam_text", "reason_part"),
    [
        ("", "no alignment records"),
        ("@HD\tVN:1.6\n", "no alignment records"),
        ("r1/1\t99\tc1\n", "line 2"),
        ("r1/1\tx\tc1\t1001\t60\t100M\t*\t0\t0\tA\tI\n", "line 2"),
        (record("q9", 99, "c1", 1001, 60), "no record names a read"),
    ],
)
def test_score_run_rejects_unusable_output(tmp_path, sam_text, reason_part):
    evaluator_inputs(tmp_path, truth_rows([1]))
    (tmp_path / "truth.tsv").write_text(TRUTH_HEADER + "".join(truth_rows([1])))
    (tmp_path / "out.sam").write_text("@HD\tVN:1.6\n" + sam_text)

    metrics = score.score_run(tmp_path, tmp_path / "out.sam", tmp_path, 1.0)

    assert metrics["failed"] is True
    assert reason_part in metrics["reason"]
    with Path(score.__file__).with_name("bench.toml").open("rb") as catalog:
        declared = {row["key"] for row in tomllib.load(catalog)["bench"]["report_metrics"]}
    assert declared <= metrics.keys()
    assert metrics["wrong_q30"] is None
    assert metrics["f1_mapq20"] == metrics["ap_mapq"] == metrics["cigar_replay_n"] == 0
    assert metrics["f1"] == 0.0


def test_score_run_rejects_a_missing_output_file(tmp_path):
    evaluator_inputs(tmp_path, truth_rows([1]))
    (tmp_path / "truth.tsv").write_text(TRUTH_HEADER + "".join(truth_rows([1])))

    metrics = score.score_run(tmp_path, tmp_path / "out.sam", tmp_path, 1.0)

    assert metrics["failed"] is True
    assert "out.sam" in metrics["reason"]


@pytest.mark.parametrize(
    ("cigar", "expected"),
    [
        ("100M", (100, 100)),
        ("10S40M5D50M", (95, 100)),
        ("30M2I68M", (98, 100)),
        ("50M100N50M", (200, 100)),
        ("5H20M", (20, 20)),
        ("20=1X29=", (50, 50)),
    ],
)
def test_cigar_lengths_count_reference_and_read_bases(cigar, expected):
    assert score.cigar_lengths(cigar) == expected


@pytest.mark.parametrize(
    "cigar", ["100Mgarbage", "", "0M", "0S0M", "100M0I", "*", "٣M"]
)
def test_cigar_lengths_rejects_a_malformed_cigar(cigar):
    with pytest.raises(ValueError, match="CIGAR"):
        score.cigar_lengths(cigar)


def sam_with(*records):
    """Return the lines of a SAM whose first read is a perfect pair 1 plus records."""
    return [perfect(1, 1), perfect(1, 2), *records]


@pytest.mark.parametrize(
    "cigar",
    ["100Mgarbage", "garbage100M", "100M5", "M", "100", "100m", "10M 90M", "-5M95M"],
)
def test_score_run_rejects_a_mapped_record_with_a_malformed_cigar(tmp_path, cigar):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, cigar))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is True
    assert "CIGAR" in metrics["reason"]
    assert "line 4" in metrics["reason"]
    assert metrics["f1"] == 0.0


@pytest.mark.parametrize("cigar", ["", "0M", "0S0M", "100M0I", "0M0D"])
def test_score_run_rejects_an_empty_or_zero_length_cigar(tmp_path, cigar):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, cigar))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is True
    assert "CIGAR" in metrics["reason"]


def test_score_run_rejects_a_mapped_record_at_position_zero(tmp_path):
    sam = sam_with(record("r2/1", 99, "c1", 0, 60))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is True
    assert "POS" in metrics["reason"]
    assert "line 4" in metrics["reason"]


def test_score_run_rejects_a_sequence_that_disagrees_with_the_cigar(tmp_path):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, "100M", seq="ACGT"))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is True
    assert "SEQ" in metrics["reason"]


@pytest.mark.parametrize(
    ("cigar", "seq_length"),
    [
        ("100M", 100),
        ("5H10S40M5D45M", 95),  # clips and matches count, deletions do not
        ("30M2I68M", 100),  # an insertion counts
        ("5H95M", 95),  # hard-clipped bases are not in SEQ
        ("20=1M79=", 100),
    ],
)
def test_score_run_accepts_a_sequence_that_matches_the_cigar(
    tmp_path, cigar, seq_length
):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, cigar, seq="A" * seq_length))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is False


@pytest.mark.parametrize(
    "unmapped",
    [
        record("r2/1", 69, "*", 0, 0, "*"),  # no placement at all
        record("r2/1", 69, "c1", 2001, 0, "*"),  # placed at the position of its mate
        record("r2/1", 69, "c1", 0, 0, "*", seq="ACGT"),
    ],
)
def test_score_run_keeps_unmapped_records_valid(tmp_path, unmapped):
    metrics = run(tmp_path, truth_rows([1, 2]), sam_with(unmapped))

    assert metrics["failed"] is False
    assert metrics["frac_mapped"] == 0.5


def test_score_run_counts_a_mapped_record_with_cigar_star_as_wrong(tmp_path):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, "*"))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is False
    assert metrics["precision"] == pytest.approx(2 / 3)


@pytest.mark.parametrize(
    ("cigar", "seq_length"),
    [
        ("50M1H50M", 100),  # H inside the alignment
        ("50M1S50M", 101),  # S inside the alignment
        ("10S5H85M", 95),  # H inside S
        ("85M5H10S", 95),  # H inside S at the other end
        ("1S99M1S1H1S", 102),  # two S after the last M, H between them
    ],
)
def test_score_run_rejects_clipping_that_is_not_at_the_ends(
    tmp_path, cigar, seq_length
):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, cigar, seq="A" * seq_length))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is True
    assert "clipping" in metrics["reason"]
    assert "line 4" in metrics["reason"]


@pytest.mark.parametrize(
    ("cigar", "seq_length"),
    [
        ("100M", 100),
        ("5H95M", 95),
        ("10S90M", 100),
        ("5H10S85M", 95),  # H outside S is allowed
        ("85M10S5H", 95),
        ("30M2I68M", 100),
    ],
)
def test_score_run_accepts_clipping_at_the_ends(tmp_path, cigar, seq_length):
    sam = sam_with(record("r2/1", 99, "c1", 2001, 60, cigar, seq="A" * seq_length))

    metrics = run(tmp_path, truth_rows([1, 2]), sam)

    assert metrics["failed"] is False


@pytest.mark.parametrize(
    "cigar",
    [
        "50M1H50M",
        "50M1S50M",
        "10S5H85M",
        "85M5H10S",
        "1S99M1S1H1S",
        "5H5H90M",
        "5S5S90M",
    ],
)
def test_cigar_lengths_rejects_clipping_that_is_not_at_the_ends(cigar):
    with pytest.raises(ValueError, match="clipping"):
        score.cigar_lengths(cigar)


@pytest.mark.parametrize(
    ("cigar", "expected"),
    [("5H10S85M", (85, 95)), ("85M10S5H", (85, 95)), ("10S90M", (90, 100))],
)
def test_cigar_lengths_accepts_hard_clips_outside_soft_clips(cigar, expected):
    assert score.cigar_lengths(cigar) == expected


# Long reads are single-end: truth has only mate 1, reads are named ``r<N>`` and
# the SAM carries no pair flags. Read p sits at [100000 p, 100000 p + 10000) on
# c1; a perfect record starts at that interval with a 10000M CIGAR.
LONG_LENGTH = 10_000


def long_truth_rows(reads, *, strand="+", eligible=1):
    """Return single-end truth lines for the given read numbers."""
    return [
        f"{p}\t1\tc1\t{100_000 * p}\t{100_000 * p + LONG_LENGTH}\t{strand}"
        f"\t{eligible}\n"
        for p in reads
    ]


def long_record(read, flag=0, pos=None, mapq=60, cigar=f"{LONG_LENGTH}M", contig="c1"):
    """Return the SAM line of a long read; the default places it on its truth."""
    start = 100_000 * read + 1 if pos is None else pos
    return record(f"r{read}", flag, contig, start, mapq, cigar)


def test_score_run_scores_single_end_reads_without_pair_flags(tmp_path):
    sam = [long_record(1), long_record(2, flag=16)]
    truth = long_truth_rows([1]) + long_truth_rows([2], strand="-")

    metrics = run(tmp_path, truth, sam)

    assert metrics["failed"] is False
    assert metrics["f1"] == 1.0
    assert metrics["n_reads"] == 2
    assert metrics["n_excluded"] == 0
    assert metrics["n_unknown_records"] == 0


def test_score_run_reports_no_pair_metric_for_single_end_reads(tmp_path):
    metrics = run(tmp_path, long_truth_rows([1]), [long_record(1)])

    assert metrics["frac_pair_ok"] is None


def test_score_run_accepts_a_mate_suffix_on_single_end_names(tmp_path):
    sam = [record("r1/1", 0, "c1", 100_001, 60, f"{LONG_LENGTH}M")]

    metrics = run(tmp_path, long_truth_rows([1]), sam)

    assert metrics["f1"] == 1.0


@pytest.mark.parametrize(
    ("shift", "expected_recall"),
    [
        (0, 1.0),
        (3333, 1.0),  # IoU 6667 / 13333 = 0.50004
        (3334, 0.0),  # IoU 6666 / 13334 = 0.49993
        (-3333, 1.0),
        (-3334, 0.0),
    ],
)
def test_score_run_long_reads_need_half_of_the_union(tmp_path, shift, expected_recall):
    sam = [long_record(1, pos=100_001 + shift)]

    metrics = run(tmp_path, long_truth_rows([1]), sam)

    assert metrics["recall"] == expected_recall


@pytest.mark.parametrize(
    ("cigar", "expected_recall"),
    [
        (f"{LONG_LENGTH}M", 1.0),
        ("500S9000M500S", 1.0),  # clips lie outside the reference span
        ("5000M5000S", 1.0),  # half of the read: IoU exactly 0.5
        ("4999M5001S", 0.0),
        ("10000M10000D", 1.0),  # twice as long as the truth: IoU exactly 0.5
        ("10000M10001D", 0.0),
    ],
)
def test_score_run_long_reads_penalise_short_and_overlong_alignments(
    tmp_path, cigar, expected_recall
):
    sam = [long_record(1, cigar=cigar)]

    metrics = run(tmp_path, long_truth_rows([1]), sam)

    assert metrics["recall"] == expected_recall


@pytest.mark.parametrize(
    "wrong",
    [
        long_record(1, flag=16),  # opposite strand
        long_record(1, contig="c2"),  # other contig
        long_record(1, pos=900_001),  # other place on the contig
    ],
)
def test_score_run_long_read_on_the_wrong_strand_contig_or_place_is_wrong(
    tmp_path, wrong
):
    metrics = run(tmp_path, long_truth_rows([1]), [wrong])

    assert metrics["recall"] == 0.0
    assert metrics["precision"] == 0.0


def test_score_run_long_reads_ignore_supplementary_and_secondary_records(tmp_path):
    sam = [
        long_record(1, flag=2048, mapq=60),  # right place, but supplementary
        long_record(1, flag=256, mapq=60),  # right place, but secondary
        long_record(1, pos=900_001, mapq=3),  # the primary record, wrong
        long_record(2),
        long_record(2, flag=2048, pos=900_001),  # wrong supplementary
    ]

    metrics = run(tmp_path, long_truth_rows([1, 2]), sam)

    assert metrics["recall"] == 0.5
    assert metrics["n_dup_records"] == 0


def test_score_run_long_read_split_in_two_is_scored_by_its_primary_piece(tmp_path):
    sam = [
        long_record(1, cigar="3000M7000S"),  # primary covers 30 percent of the read
        long_record(1, flag=2048, pos=103_001, cigar="3000H7000M"),
    ]

    metrics = run(tmp_path, long_truth_rows([1]), sam)

    assert metrics["recall"] == 0.0


def test_score_run_long_unmapped_and_missing_reads_are_misses(tmp_path):
    sam = [long_record(1), record("r2", 4, "*", 0, 0, "*")]

    metrics = run(tmp_path, long_truth_rows([1, 2, 3]), sam)

    assert metrics["frac_mapped"] == pytest.approx(1 / 3)
    assert metrics["recall"] == pytest.approx(1 / 3)
    assert metrics["precision"] == 1.0


def test_score_run_long_reads_leave_ineligible_reads_out(tmp_path):
    truth = long_truth_rows([1]) + long_truth_rows([2], eligible=0)
    sam = [long_record(1), long_record(2, pos=900_001)]

    metrics = run(tmp_path, truth, sam)

    assert metrics["n_reads"] == 1
    assert metrics["n_excluded"] == 1
    assert metrics["f1"] == 1.0


def test_score_run_long_reads_pick_the_best_mapq_threshold(tmp_path):
    sam = [
        long_record(1, mapq=60),
        long_record(2, mapq=50),
        long_record(3, pos=900_001, mapq=2),  # wrong, low MAPQ
        long_record(4, pos=900_001, mapq=0),
    ]

    metrics = run(tmp_path, long_truth_rows([1, 2, 3, 4]), sam)

    assert metrics["mapq_threshold"] == 50
    assert metrics["precision"] == 0.5
    assert metrics["recall"] == 0.5
    assert metrics["oracle_f1"] == pytest.approx(2 / 3)
    assert metrics["f1"] == 0.5


def test_score_run_long_read_with_a_wrong_cigar_sequence_is_rejected(tmp_path):
    sam = [record("r1", 0, "c1", 100_001, 60, "100M", seq="ACGT")]

    metrics = run(tmp_path, long_truth_rows([1]), sam)

    assert metrics["failed"] is True
    assert "SEQ" in metrics["reason"]


def test_score_run_paired_truth_still_needs_mate_flags_or_suffixes(tmp_path):
    sam = [record("r1", 0, "c1", 1001, 60), perfect(1, 2)]

    metrics = run(tmp_path, truth_rows([1]), sam)

    assert metrics["n_unknown_records"] == 1
    assert metrics["recall"] == 0.5
    assert metrics["frac_pair_ok"] == 0.0


def test_panel_copy_recall_uses_eligible_reads_and_fixed_mapq(tmp_path):
    (tmp_path / "strata.tsv").write_text(
        "pair\tmate\tfamily\tstratum\tunique31\n"
        "1\t1\tdup\tinterior\t1\n1\t2\tdup\tboundary\t0\n"
        "2\t1\tdup\tinterior\t0\n2\t2\tdup\tinterior\t0\n"
    )
    truth = truth_rows([1]) + truth_rows([2], eligible=0)
    reads = [perfect(1, 1), record("r1/2", 147, "c1", 1201, 19, "100M"), perfect(2, 1)]
    result = run(tmp_path, truth, reads)
    assert result["recall_q20"] == 0.5
    assert result["interior_recall_q20"] == 1.0
    assert result["boundary_recall_q20"] == 0.0
    assert result["unresolved_reported_q20"] == 0.5


def test_panel_undefined_recall_and_unavailable_mapq(tmp_path):
    (tmp_path / "strata.tsv").write_text(
        "pair\tmate\tfamily\tstratum\tunique31\n"
        "1\t1\tx\tcontrol\t1\n1\t2\tx\tcontrol\t1\n"
        "2\t1\ty\tinterior\t0\n2\t2\ty\tinterior\t0\n"
    )
    reads = [record("r1/1", 99, "c1", 1001, 255, "100M"), perfect(1, 2)]
    result = run(tmp_path, truth_rows([1]) + truth_rows([2], eligible=0), reads)
    assert result["recall_q20"] == 0.5
    assert result["interior_eligible"] == 0
    assert result["interior_recall_q20"] is None
    result = run(tmp_path, truth_rows([1, 2]), reads)
    assert result["unresolved_reported_q20"] is None


def test_all_placement_and_tied_ap(tmp_path):
    m = run(
        tmp_path,
        truth_rows([1, 2]),
        [
            perfect(1, 1, mapq=255),
            perfect(2, 1, mapq=10),
            record("r1/2", 147, "c1", 1, 10),
        ],
    )
    assert m["f1"] == pytest.approx(4 / 7)
    assert m["f1_mapq20"] == 0
    assert m["ap_mapq"] == pytest.approx(1 / 4 * 1 / 2 + 1 / 4 * 2 / 3)
    assert m["mapq255_fraction"] == pytest.approx(1 / 3)
    assert m["mapq_bins"]["10-19"]["error_rate"] == 0.5


def test_deletion_clip_does_not_cover_query(tmp_path):
    m = run(
        tmp_path,
        ["1\t1\tc1\t0\t150\t+\t1\n"],
        [record("r1", 0, "c1", 1, 60, "1M149D149S")],
    )
    assert m["f1"] == 0


@pytest.mark.parametrize(
    ("cigar", "nm", "valid"), [("30=", 0, True), ("30X", 30, False), ("30M", 1, False)]
)
def test_cigar_replay_uses_input_read(tmp_path, cigar, nm, valid):
    (tmp_path / "ref.fa").write_text(">c1\n" + "ACCGTA" * 5 + "\n")
    with gzip.open(tmp_path / "reads.fastq.gz", "wt") as out:
        out.write("@r1\n" + "TACGGT" * 5 + "\n+\n" + "I" * 30 + "\n")
    sam = record("r1", 16, "c1", 1, 60, cigar).rstrip() + "\tNM:i:" + str(nm) + "\n"
    truth = ["1\t1\tc1\t0\t30\t-\t1\n"]
    if valid:
        assert run(tmp_path, truth, [sam])["f1"] == 1
    else:
        with pytest.raises(score.InvalidOutputError):
            run(tmp_path, truth, [sam])


def replay_read(tmp_path, query, reference, cigar, *tags, pos=1, flag=0, seq=None):
    """Score one sampled long read against a known reference."""
    (tmp_path / "ref.fa").write_text(f">c1\n{reference}\n")
    with gzip.open(tmp_path / "reads.fastq.gz", "wt") as stream:
        stream.write(f"@r1\n{query}\n+\n{'I' * len(query)}\n")
    sam = record("r1", flag, "c1", pos, 60, cigar, seq=query if seq is None else seq).rstrip()
    truth = [f"1\t1\tc1\t0\t{len(reference)}\t{'-' if flag & 16 else '+'}\t1\n"]
    return run(tmp_path, truth, ["\t".join([sam, *tags]) + "\n"])


@pytest.mark.parametrize("op", ["=", "X"])
@pytest.mark.parametrize(
    ("query", "reference"), [("N", "N"), ("A", "N"), ("R", "C"), ("N", "R")]
)
def test_ambiguous_column_accepts_either_operation(tmp_path, query, reference, op):
    metrics = replay_read(tmp_path, query, reference, f"1{op}")
    assert metrics["cigar_replay_n"] == 1
    assert metrics["f1"] == 1


@pytest.mark.parametrize(
    ("query", "ref", "cigar", "pos"),
    [
        ("A", "C", "1=", 1),
        ("A", "A", "1X", 1),
        ("A", "AC", "1=", 2),
        ("NA", "NC", "2=", 1),
        ("NA", "NA", "2X", 1),
    ],
)
def test_explicit_canonical_contradiction_fails(tmp_path, query, ref, cigar, pos):
    with pytest.raises(score.InvalidOutputError, match="CIGAR match/mismatch contradicts reference"):
        replay_read(tmp_path, query, ref, cigar, pos=pos)


def test_reverse_strand_ambiguity_replay(tmp_path):
    # Input read "AR" reverse-complements to "YT" (Y is ambiguous, T is canonical).
    assert replay_read(tmp_path, "AR", "NT", "2=", flag=16, seq="YT")["f1"] == 1
    assert replay_read(tmp_path, "AR", "NT", "2M", "NM:i:1", flag=16, seq="YT")["f1"] == 1
    with pytest.raises(score.InvalidOutputError, match="CIGAR match/mismatch contradicts reference"):
        replay_read(tmp_path, "AR", "NA", "2=", flag=16, seq="YT")


@pytest.mark.parametrize("cigar", ["4M2I3D1M", "1=1X1=1X2I3D1M"])
@pytest.mark.parametrize("nm", [7, 8, 9, 10, 11])
def test_nm_with_m_accepts_only_the_two_edit_totals(tmp_path, cigar, nm):
    # A/N, R/N and C/G differ. The two N/N columns can add zero or two
    # to the three substitutions and five inserted/deleted bases.
    args = (tmp_path, "NNARTTC", "NNNNTTTG", cigar, f"NM:i:+{nm}")
    if nm in (8, 10):
        assert replay_read(*args)["f1"] == 1
    else:
        with pytest.raises(score.InvalidOutputError, match="NM"):
            replay_read(*args)


@pytest.mark.parametrize("nm", [3, 999])
def test_explicit_cigar_accepts_event_counted_nm(tmp_path, nm):
    # One substitution, a two-base insertion and a three-base deletion.
    metrics = replay_read(tmp_path, "ACGGTT", "AGCCCTT", "1=1X2I3D2=", f"NM:i:{nm}")
    assert metrics["cigar_replay_n"] == 1
    assert metrics["f1"] == 1


@pytest.mark.parametrize("op", ["M", "="])
@pytest.mark.parametrize(
    "tags",
    [("NM:i:0", "NM:i:0"), ("NM:Z:0",), ("NM:i:-1",), ("NM:i:0x",), ("NM:i:",)],
)
def test_replay_rejects_duplicate_or_malformed_nm(tmp_path, op, tags):
    with pytest.raises(score.InvalidOutputError, match="NM"):
        replay_read(tmp_path, "A", "A", f"1{op}", *tags)


def test_first_primary_unmapped_cannot_be_replaced(tmp_path):
    m = run(
        tmp_path, truth_rows([1]), [record("r1/1", 69, "*", 0, 0, "*"), perfect(1, 1)]
    )
    assert m["f1"] == m["f1_mapq20"] == m["ap_mapq"] == 0


@pytest.mark.parametrize(
    ("pos", "cigar", "seq", "nm", "valid"),
    [
        (2, "30M", "*", "0", False),
        (1, "29M", "*", "0", False),
        (1, "2H28M", "A" * 28, "0", True),
        (1, "2H28M", "C" * 28, "0", False),
        (1, "14M1I1D15M", "*", "2", True),
        (1, "14M1I1D15M", "*", "1", False),
    ],
)
def test_replay_bounds_clipping_and_indels(tmp_path, pos, cigar, seq, nm, valid):
    (tmp_path / "ref.fa").write_text(">c1\n" + "A" * 30 + "\n")
    with gzip.open(tmp_path / "reads.fastq.gz", "wt") as stream:
        stream.write("@r1\n" + "A" * 30 + "\n+\n" + "!" * 30 + "\n")
    sam = (
        record("r1", 0, "c1", pos, 60, cigar, seq=seq).rstrip() + "\tNM:i:" + nm + "\n"
    )
    args = (tmp_path, ["1\t1\tc1\t0\t30\t+\t1\n"], [sam])
    if valid:
        assert run(*args)["f1"] == 1
    else:
        with pytest.raises(score.InvalidOutputError):
            run(*args)

@pytest.mark.parametrize(
    "missing", ["ref.fa", "reads_1.fastq", "reads_2.fastq", "manifest.tsv"]
)
def test_required_evaluator_inputs(tmp_path, missing):
    run(tmp_path, truth_rows([1]), [perfect(1, 1)])
    (tmp_path / missing).unlink()
    with pytest.raises(score.EvaluatorError):
        score.score_run(tmp_path, tmp_path / "out.sam", tmp_path, 0)


@pytest.mark.parametrize(("contig", "pos"), [("unknown", 1), ("c1", 30000), ("c1", 0)])
def test_star_cigar_requires_real_position(tmp_path, contig, pos):
    with pytest.raises(score.InvalidOutputError):
        run(tmp_path, truth_rows([1]), [record("r1/1", 99, contig, pos, 30, "*")])


def test_unavailable_mapq_excluded_from_confidence_diagnostics(tmp_path):
    m = run(
        tmp_path,
        truth_rows([1, 2]),
        [
            perfect(1, 1, mapq=255),
            record("r1/2", 147, "c1", 1, 255),
            perfect(2, 1, mapq=30),
        ],
    )
    assert m["wrong_q30"] == 0
    assert m["oracle_f1"] == pytest.approx(2 / 5)
    assert m["cigar_replay_n"] == 3


def test_corrupt_fastq_on_replay_is_evaluator_error(tmp_path, monkeypatch):
    original = score.input_reads
    calls = 0

    def reads(files, truth):
        nonlocal calls
        calls += 1
        if calls == 2:
            files[0].write_bytes(b"@r1/1\\n")
        yield from original(files, truth)

    monkeypatch.setattr(score, "input_reads", reads)
    with pytest.raises(score.EvaluatorError):
        run(tmp_path, truth_rows([1]), [perfect(1, 1)])


@pytest.mark.parametrize(
    "row",
    [
        "",
        "x\tont",
        "x\tillumina\treads_1.fastq",
        "x\tbogus\treads_1.fastq,reads_2.fastq",
    ],
)
def test_incomplete_manifest_is_a_host_error(tmp_path, row):
    run(tmp_path, truth_rows([1]), [perfect(1, 1)])
    (tmp_path / "manifest.tsv").write_text("sample\ttech\tfiles\n" + row + "\n")
    with pytest.raises(score.EvaluatorError):
        score.score_run(tmp_path, tmp_path / "out.sam", tmp_path, 0)
