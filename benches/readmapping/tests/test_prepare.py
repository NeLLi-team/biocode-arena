"""Check the deterministic read shuffle on a filesystem with slow random reads."""

import gzip
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

prepare = import_module("benches.readmapping.workflow.02_prepare")


@pytest.mark.parametrize("mate", [None, 1, 2])
def test_sequential_fastq_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mate: int | None
) -> None:
    """Shuffle variable-length records across chunk boundaries without paging."""
    source = tmp_path / "reads.fastq"
    target = tmp_path / "reads.fastq.gz"
    suffix = "" if mate is None else f"/{mate}"
    source.write_text(f"@r1{suffix}\nAA\n+\nII\n@r2{suffix}\nT\n+\n!\n")
    monkeypatch.setattr(prepare, "CHUNK_BYTES", 5)

    def no_mapping(*args, **kwargs) -> None:
        pytest.fail("Random file-backed reads stall on shared storage")

    monkeypatch.setattr(np, "memmap", no_mapping)
    order = np.array([1, 0])
    prepare.write_shuffled_fastq(source, order, mate, target)
    result = target.read_bytes()
    assert gzip.decompress(result).decode() == (
        f"@r1{suffix}\nT\n+\n!\n@r2{suffix}\nAA\n+\nII\n"
    )
    prepare.write_shuffled_fastq(source, order, mate, target)
    assert target.read_bytes() == result


@pytest.mark.parametrize("data", [b"", b"@r1\nA\n+\nI", b"@r1\nA\n+\n"])
def test_reject_partial_fastq(tmp_path: Path, data: bytes) -> None:
    """Reject incomplete inputs before publishing a shuffled file."""
    source = tmp_path / "reads.fastq"
    target = tmp_path / "reads.fastq.gz"
    source.write_bytes(data)
    with pytest.raises(ValueError, match="whole 4-line records"):
        prepare.write_shuffled_fastq(source, np.array([0]), None, target)
    assert not target.exists()
