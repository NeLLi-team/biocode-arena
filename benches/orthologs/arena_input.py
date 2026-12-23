"""Package masked species FASTAs as the arena's single proteomes.tar input."""

import argparse
import os
import re
import secrets
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
from collections.abc import Iterator
from contextlib import ExitStack, contextmanager
from pathlib import Path
from typing import BinaryIO

FLAT_FASTA_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\.faa")


def _flat_fasta(name: str) -> bool:
    return FLAT_FASTA_RE.fullmatch(name) is not None


@contextmanager
def archive_members(archive: Path) -> Iterator[tarfile.TarFile]:
    """Open an uncompressed tar after checking every member type and name."""
    with tarfile.open(archive, mode="r:") as reader:
        seen = set()
        for member in reader:
            if (
                member.type not in (tarfile.REGTYPE, tarfile.AREGTYPE)
                or member.sparse is not None
                or not _flat_fasta(member.name)
                or member.name in seen
                or member.size < 0
            ):
                raise ValueError(f"Unsafe or repeated archive member {member.name!r}")
            seen.add(member.name)
        if not seen:
            raise ValueError("No FASTA members in archive")
        yield reader


def fasta_streams(archive: Path) -> Iterator[tuple[str, BinaryIO]]:
    """Yield one bounded read stream per checked regular member."""
    with archive_members(archive) as reader:
        for member in reader.getmembers():
            stream = reader.extractfile(member)
            if stream is None:
                raise ValueError(f"Unreadable archive member {member.name!r}")
            with stream:
                yield member.name, stream


def pack(proteomes: Path, archive: Path, *, replace: bool = False) -> None:
    """Create a deterministic uncompressed archive and publish it atomically.

    Writes via a regular sibling file so the directory's default ACL or process
    umask applies rather than NamedTemporaryFile's owner-only 0600 mode.
    """
    files = sorted(proteomes.iterdir())
    if not files:
        raise ValueError(f"No input FASTAs in {proteomes}")
    archive.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = (
        archive.parent / f".{archive.name}.{os.getpid()}.{secrets.token_hex(8)}.tmp"
    )
    try:
        with tmp_path.open("xb") as temp:
            with tarfile.open(
                fileobj=temp, mode="w:", format=tarfile.USTAR_FORMAT
            ) as writer:
                for path in files:
                    if not _flat_fasta(path.name) or not stat.S_ISREG(
                        path.lstat().st_mode
                    ):
                        raise ValueError(f"Expected a regular, flat .faa file: {path}")
                    member = tarfile.TarInfo(path.name)
                    with path.open("rb") as stream:
                        member.size = os.fstat(stream.fileno()).st_size
                        writer.addfile(member, stream)
            temp.flush()
        if replace:
            tmp_path.replace(archive)
        else:
            os.link(tmp_path, archive)
    finally:
        tmp_path.unlink(missing_ok=True)


def unpack(archive: Path, directory: Path) -> None:
    """Copy member payloads into a fresh directory without restoring tar metadata."""
    directory.mkdir()
    with ExitStack() as rollback:
        rollback.callback(shutil.rmtree, directory)
        for name, stream in fasta_streams(archive):
            with (directory / name).open("xb") as output:
                shutil.copyfileobj(stream, output)
        rollback.pop_all()


def _run(tool: str, archive: Path, output: Path, threads: int) -> None:
    # Tool wrappers run as standalone scripts; resolve sibling modules directly.
    bench_dir = Path(__file__).resolve().parent
    if str(bench_dir) not in sys.path:
        sys.path.insert(0, str(bench_dir))
    import cluster_workflow  # noqa: PLC0415  # Packaging and scoring stay standalone.
    import infer  # noqa: PLC0415  # Packaging and scoring stay standalone.

    if threads < 1 or tool not in {*infer.TOOLS, *cluster_workflow.PACKAGES}:
        raise ValueError(f"Unknown tool {tool!r} or invalid thread count {threads}")
    run_dir = Path(tempfile.mkdtemp(prefix=f"{tool}-", dir=Path.cwd()))
    inputs = run_dir / "unpacked-proteomes"
    unpack(archive, inputs)
    adapter = "infer.py" if tool in infer.TOOLS else "cluster_workflow.py"
    subprocess.run(
        [
            sys.executable,
            str(bench_dir / adapter),
            tool,
            str(inputs),
            str(output.resolve()),
            str(threads),
        ],
        cwd=run_dir,
        check=True,
    )


def main() -> None:
    """Pack, unpack, or run an installed adapter from an arena file input."""
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    pack_parser = subcommands.add_parser("pack")
    pack_parser.add_argument("proteomes", type=Path)
    pack_parser.add_argument("archive", type=Path)
    unpack_parser = subcommands.add_parser("unpack")
    unpack_parser.add_argument("archive", type=Path)
    unpack_parser.add_argument("directory", type=Path)
    run_parser = subcommands.add_parser("run")
    run_parser.add_argument("tool")
    run_parser.add_argument("archive", type=Path)
    run_parser.add_argument("out_tsv", type=Path)
    run_parser.add_argument("threads", type=int)
    args = parser.parse_args()
    if args.command == "pack":
        pack(args.proteomes, args.archive)
    elif args.command == "unpack":
        unpack(args.archive, args.directory)
    else:
        _run(args.tool, args.archive, args.out_tsv, args.threads)


if __name__ == "__main__":
    main()
