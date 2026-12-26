"""Behavioral tests for commit-pinned Hugging Face reference data transfers."""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

import pytest

from nbb import hf_data


def _make_manifest(tmp_path: Path) -> tuple[dict, dict[str, bytes]]:
    payload_a = b">c1\nACGTACGT\n"
    payload_b = b"contig\tbin\nc1\tb1\n"
    sha_a = hashlib.sha256(payload_a).hexdigest()
    sha_b = hashlib.sha256(payload_b).hexdigest()
    manifest = {
        "schema_version": 1,
        "repo_id": "DOEJGI/biocode-arena-reference",
        "commit": "0123456789abcdef0123456789abcdef01234567",
        "waves_included": ["1A", "1B"],
        "objects": {
            "binning/panels/cal50/contigs.fna": {
                "bytes": len(payload_a),
                "sha256": sha_a,
            },
            "binning/panels/cal50/truth.tsv": {
                "bytes": len(payload_b),
                "sha256": sha_b,
            },
            "genecalling/short-fragments/raw/frozen.gff.gz": {
                "bytes": len(payload_b),
                "sha256": sha_b,
            },
        },
        "datasets": {
            "binning": {
                "il-easy-one": {
                    "wave": "1B",
                    "license": "CC BY 4.0",
                    "files": {
                        "processed/binning/il-easy-one/contigs.fna": (
                            "binning/panels/cal50/contigs.fna"
                        ),
                        "private/binning/il-easy-one/truth.tsv": (
                            "binning/panels/cal50/truth.tsv"
                        ),
                    },
                },
                "il-easy-four": {
                    "wave": "1B",
                    "license": "CC BY 4.0",
                    "files": {
                        "processed/binning/il-easy-four/contigs.fna": (
                            "binning/panels/cal50/contigs.fna"
                        ),
                        "private/binning/il-easy-four/truth.tsv": (
                            "binning/panels/cal50/truth.tsv"
                        ),
                    },
                },
            },
            "genecalling": {
                "short-fragments": {
                    "wave": "1A",
                    "license": "NCBI Public Domain",
                    "files": {
                        "raw/downloads/frozen.gff.gz": (
                            "genecalling/short-fragments/raw/frozen.gff.gz"
                        ),
                    },
                }
            },
        },
    }
    blobs = {
        "binning/panels/cal50/contigs.fna": payload_a,
        "binning/panels/cal50/truth.tsv": payload_b,
        "genecalling/short-fragments/raw/frozen.gff.gz": payload_b,
    }
    return manifest, blobs


def test_install_deduplicates_downloads_and_hardlinks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Shared objects download once and restore via hardlinks across datasets."""
    manifest, blobs = _make_manifest(tmp_path)
    calls: list[str] = []

    def fake_download(
        url: str, dest: Path, expected_bytes: int, expected_sha: str
    ) -> None:
        calls.append(url)
        repo_path = url.split(f"/resolve/{manifest['commit']}/", 1)[1]
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blobs[repo_path])
        assert dest.stat().st_size == expected_bytes
        assert hf_data.sha256_file(dest) == expected_sha

    monkeypatch.setattr(hf_data, "download_object", fake_download)
    root = tmp_path / "data"
    restored = hf_data.install_datasets(
        "binning", ["il-easy-one", "il-easy-four"], root, manifest=manifest
    )
    assert len(calls) == 2
    one = root / "processed/binning/il-easy-one/contigs.fna"
    four = root / "processed/binning/il-easy-four/contigs.fna"
    assert one.stat().st_ino == four.stat().st_ino
    assert set(restored) == {"binning/il-easy-one", "binning/il-easy-four"}
    assert hf_data.verify_datasets(
        "binning", ["il-easy-one", "il-easy-four"], root, manifest=manifest
    )
    assert not hf_data.hf_cases_for("genecalling", manifest=manifest)


def test_transfer_objects_counts_shared_files_once(tmp_path: Path) -> None:
    """Transfer sizing deduplicates shared canonical repo paths."""
    manifest, blobs = _make_manifest(tmp_path)
    objs = hf_data.transfer_objects(
        "binning", ["il-easy-one", "il-easy-four"], manifest=manifest
    )
    assert len(objs) == 2
    assert sum(sz for sz, _ in objs.values()) == len(
        blobs["binning/panels/cal50/contigs.fna"]
    ) + len(blobs["binning/panels/cal50/truth.tsv"])


def test_download_retries_with_retry_after_and_rejects_bad_hash(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """curl retry honors Retry-After and removes corrupt .part files."""
    sleeps: list[float] = []
    attempts = 0
    payload = b"valid-bytes"
    sha = hashlib.sha256(payload).hexdigest()

    def fake_run(
        cmd: list[str], *, check: bool, stdout: int
    ) -> subprocess.CompletedProcess[bytes]:
        nonlocal attempts
        assert not check
        attempts += 1
        hdr = Path(cmd[cmd.index("-D") + 1])
        out = Path(cmd[cmd.index("-o") + 1])
        if attempts == 1:
            hdr.write_text("HTTP/2 429\r\nRetry-After: 7\r\n\r\n", encoding="latin-1")
            return subprocess.CompletedProcess(cmd, 22, stdout=b"429")
        out.write_bytes(payload)
        return subprocess.CompletedProcess(cmd, 0, stdout=b"200")

    monkeypatch.setattr(hf_data.subprocess, "run", fake_run)
    monkeypatch.setattr(hf_data.time, "sleep", sleeps.append)

    dest = tmp_path / "obj.bin"
    hf_data.download_object("https://example.test/obj", dest, len(payload), sha)
    assert dest.read_bytes() == payload
    assert sleeps == [7.0]

    bad_dest = tmp_path / "bad.bin"
    with pytest.raises(ValueError, match="expected"):
        hf_data.download_object(
            "https://example.test/bad", bad_dest, len(payload), "0" * 64
        )
    assert not bad_dest.exists()
    assert not (tmp_path / "bad.bin.part").exists()


def test_fetch_raw_file_restores_frozen_gff(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """fetch_raw_file resolves raw objects by byte size and SHA-256."""
    manifest, blobs = _make_manifest(tmp_path)
    meta = manifest["objects"]["genecalling/short-fragments/raw/frozen.gff.gz"]

    def fake_download(
        url: str, dest: Path, expected_bytes: int, expected_sha: str
    ) -> None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blobs["genecalling/short-fragments/raw/frozen.gff.gz"])

    monkeypatch.setattr(hf_data, "download_object", fake_download)
    out = hf_data.fetch_raw_file(
        tmp_path,
        "frozen.gff.gz",
        meta["bytes"],
        meta["sha256"],
        manifest=manifest,
    )
    assert out == tmp_path / "raw/downloads/frozen.gff.gz"
    assert out.read_bytes() == blobs["genecalling/short-fragments/raw/frozen.gff.gz"]
    # Existing mismatched file must raise instead of silently overwriting.
    out.write_bytes(b"corrupted-user-file")
    with pytest.raises(ValueError, match="checksum mismatch"):
        hf_data.fetch_raw_file(
            tmp_path,
            "frozen.gff.gz",
            meta["bytes"],
            meta["sha256"],
            manifest=manifest,
        )
    assert out.read_bytes() == b"corrupted-user-file"


def test_download_promotes_finished_part_without_curl(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An already-complete valid .part promotes directly without range requests."""
    payload = b"complete-partial-payload"
    sha = hashlib.sha256(payload).hexdigest()
    dest = tmp_path / "obj.bin"
    part = tmp_path / "obj.bin.part"
    part.write_bytes(payload)

    def fail_if_called(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("curl should not be called for a valid complete .part")

    monkeypatch.setattr(hf_data.subprocess, "run", fail_if_called)
    hf_data.download_object("https://example.test/obj", dest, len(payload), sha)
    assert dest.read_bytes() == payload
    assert not part.exists()


def test_download_progress_resets_stalls_and_404_fails_fast(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Byte progress resets stall budget while HTTP 404 aborts immediately."""
    sleeps: list[float] = []
    payload = b"0123456789abcdefghijklmnopqrstuvwxyzABCDEFGH"
    sha = hashlib.sha256(payload).hexdigest()
    chunks = [payload[i : i + 2] for i in range(0, len(payload), 2)]
    calls = 0

    def chunked_curl(
        cmd: list[str], *, check: bool, stdout: int
    ) -> subprocess.CompletedProcess[bytes]:
        nonlocal calls
        assert not check
        out = Path(cmd[cmd.index("-o") + 1])
        existing = out.read_bytes() if out.is_file() else b""
        out.write_bytes(existing + chunks[calls])
        calls += 1
        return subprocess.CompletedProcess(
            cmd, 0 if calls == len(chunks) else 56, stdout=b"206"
        )

    monkeypatch.setattr(hf_data.subprocess, "run", chunked_curl)
    monkeypatch.setattr(hf_data.time, "sleep", sleeps.append)
    dest = tmp_path / "chunked.bin"
    hf_data.download_object("https://example.test/chunked", dest, len(payload), sha)
    assert dest.read_bytes() == payload
    assert calls == len(chunks) > hf_data.MAX_STALLS
    assert all(delay == 2.0 for delay in sleeps)

    not_found_calls = 0

    def not_found_curl(
        cmd: list[str], *, check: bool, stdout: int
    ) -> subprocess.CompletedProcess[bytes]:
        nonlocal not_found_calls
        not_found_calls += 1
        hdr = Path(cmd[cmd.index("-D") + 1])
        hdr.write_text("HTTP/2 404\r\n\r\n", encoding="latin-1")
        return subprocess.CompletedProcess(cmd, 22, stdout=b"404")

    monkeypatch.setattr(hf_data.subprocess, "run", not_found_curl)
    with pytest.raises(ValueError, match="permanent HTTP 404"):
        hf_data.download_object("https://example.test/missing", tmp_path / "x", 10, sha)
    assert not_found_calls == 1


def test_curl_missing_headers_still_reports_final_status(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Old curl with --fail may dump only a redirect before the final 404."""
    part = tmp_path / "obj.part"
    part.write_bytes(b"saved")

    def failed_request(
        cmd: list[str], **kwargs: object
    ) -> subprocess.CompletedProcess[bytes]:
        headers = Path(cmd[cmd.index("-D") + 1])
        headers.write_bytes(b"HTTP/1.1 302 Found\r\n\r\n")
        status = b"404" if "%{http_code}" in cmd else b""
        return subprocess.CompletedProcess(cmd, 22, stdout=status)

    monkeypatch.setattr(hf_data.subprocess, "run", failed_request)
    monkeypatch.setattr(hf_data, "MAX_STALLS", 1)
    with pytest.raises(ValueError, match="permanent HTTP 404"):
        hf_data.download_object(
            "https://example.test/obj", tmp_path / "obj", 10, "0" * 64
        )
    assert part.read_bytes() == b"saved"


def test_stalled_transfer_reports_how_to_resume(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Report retained bytes and resume the saved part on the next install."""
    target = tmp_path / "example.fastq.gz"
    part = target.with_suffix(".gz.part")
    part.write_bytes(b"abc")
    sha = hashlib.sha256(b"abcdef").hexdigest()
    url = "https://example.test/example.fastq.gz"
    monkeypatch.setattr(hf_data, "MAX_STALLS", 1)
    monkeypatch.setattr(hf_data, "_curl_resume_once", lambda *args: (28, 0))
    with pytest.raises(ValueError, match=r"3/6 bytes.*rerun"):
        hf_data.download_object(url, target, 6, sha)
    assert part.read_bytes() == b"abc"

    def resume(url: str, path: Path, headers: Path) -> tuple[int, int]:
        assert path == part
        with path.open("ab") as stream:
            stream.write(b"def")
        return 0, 206

    monkeypatch.setattr(hf_data, "_curl_resume_once", resume)
    hf_data.download_object(url, target, 6, sha)
    assert target.read_bytes() == b"abcdef"


def test_manifest_runtime_validation_and_verify_mismatch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Malformed digests, bad commits, escaping targets, and tampered files fail."""
    manifest, blobs = _make_manifest(tmp_path)
    bad_commit = {**manifest, "commit": "not-a-commit"}
    with pytest.raises(ValueError, match="invalid HF manifest commit"):
        hf_data.install_datasets(
            "binning", ["il-easy-one"], tmp_path, manifest=bad_commit
        )

    bad_target = {
        **manifest,
        "datasets": {
            "binning": {
                "il-easy-one": {
                    "files": {
                        "processed/binning/other-case/contigs.fna": (
                            "binning/panels/cal50/contigs.fna"
                        )
                    }
                }
            }
        },
    }
    with pytest.raises(ValueError, match="escapes dataset root"):
        hf_data.install_datasets(
            "binning", ["il-easy-one"], tmp_path, manifest=bad_target
        )

    def fake_download(
        url: str, dest: Path, expected_bytes: int, expected_sha: str
    ) -> None:
        repo_path = url.split(f"/resolve/{manifest['commit']}/", 1)[1]
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blobs[repo_path])

    monkeypatch.setattr(hf_data, "download_object", fake_download)
    root = tmp_path / "verify"
    hf_data.install_datasets("binning", ["il-easy-one"], root, manifest=manifest)
    (root / "processed/binning/il-easy-one/contigs.fna").write_bytes(b"tampered!!")
    assert not hf_data.verify_datasets(
        "binning", ["il-easy-one"], root, manifest=manifest
    )


def test_shipped_hf_manifest_integrity_and_no_leaks() -> None:
    """Shipped HF reference manifest is well-formed and omits internal files."""
    manifest = hf_data.load_manifest()
    assert manifest["schema_version"] == 1
    assert manifest["repo_id"] == "DOEJGI/biocode-arena-reference"
    commit = manifest["commit"]
    assert len(commit) == 40
    assert all(ch in "0123456789abcdef" for ch in commit)
    objects = manifest["objects"]
    assert objects
    forbidden_names = {"read-name.key", "complete.json"}
    for repo_path, meta in objects.items():
        assert int(meta["bytes"]) > 0
        sha = str(meta["sha256"])
        assert len(sha) == 64
        assert all(ch in "0123456789abcdef" for ch in sha)
        parts = Path(repo_path).parts
        assert ".." not in parts
        assert not Path(repo_path).is_absolute()
        assert Path(repo_path).name not in forbidden_names
        assert not (
            parts[:1] == ("homology",) and Path(repo_path).name == "manifest.json"
        )
    for bench, entries in manifest["datasets"].items():
        for name, row in entries.items():
            assert row["files"], f"empty files for {bench}/{name}"
            for target_rel, repo_path in row["files"].items():
                assert repo_path in objects
                rel = Path(target_rel)
                assert not rel.is_absolute()
                assert ".." not in rel.parts
                assert rel.parts[0] in {"processed", "private", "raw"}


def test_wrong_size_completed_download_fails_fast(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A completed curl transfer (exit 0) with wrong byte count fails immediately."""
    expected = b"expected-16bytes"
    sha = hashlib.sha256(expected).hexdigest()

    for wrong in (b"short", b"much-longer-than-expected-payload"):
        calls = 0

        def wrong_curl(
            cmd: list[str], *, check: bool, stdout: int, body: bytes = wrong
        ) -> subprocess.CompletedProcess[bytes]:
            nonlocal calls
            assert not check
            calls += 1
            Path(cmd[cmd.index("-o") + 1]).write_bytes(body)
            return subprocess.CompletedProcess(cmd, 0, stdout=b"200")

        monkeypatch.setattr(hf_data.subprocess, "run", wrong_curl)
        monkeypatch.setattr(hf_data.time, "sleep", lambda _s: None)
        dest = tmp_path / f"wrong-{len(wrong)}.bin"
        with pytest.raises(ValueError, match="expected 16 bytes"):
            hf_data.download_object(
                "https://example.test/changed", dest, len(expected), sha
            )
        assert calls == 1
        assert not dest.with_name(dest.name + ".part").exists()


def test_transient_http_403_retries_without_discarding_part(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Transient HTTP 403 (such as CDN rate limiting) preserves .part and retries."""
    payload = b"hello-ebi-resume"
    sha = hashlib.sha256(payload).hexdigest()
    dest = tmp_path / "reads.fastq.gz"
    calls = 0

    def flaky_curl(
        cmd: list[str], *, check: bool, stdout: int
    ) -> subprocess.CompletedProcess[bytes]:
        nonlocal calls
        assert not check
        calls += 1
        headers = Path(cmd[cmd.index("-D") + 1])
        out = Path(cmd[cmd.index("-o") + 1])
        if calls == 1:
            out.write_bytes(payload[:6])
            headers.write_text("HTTP/1.1 200 OK\r\n", encoding="ascii")
            return subprocess.CompletedProcess(cmd, 56, stdout=b"200")
        if calls == 2:
            headers.write_text("HTTP/1.1 403 Forbidden\r\n", encoding="ascii")
            return subprocess.CompletedProcess(cmd, 22, stdout=b"403")
        assert out.read_bytes() == payload[:6]
        out.write_bytes(payload)
        headers.write_text("HTTP/1.1 206 Partial Content\r\n", encoding="ascii")
        return subprocess.CompletedProcess(cmd, 0, stdout=b"200")

    monkeypatch.setattr(hf_data.subprocess, "run", flaky_curl)
    monkeypatch.setattr(hf_data.time, "sleep", lambda _s: None)
    hf_data.download_object(
        "https://example.test/reads.fastq.gz", dest, len(payload), sha
    )
    assert calls == 3
    assert dest.read_bytes() == payload
