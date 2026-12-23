"""Build and verify OrthoHMM's native search libraries for the measured CPU."""

import argparse
import ctypes
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

LIBRARIES = ("hmm_viterbi", "kmer_prefilter", "pair_align")
FLAGS = ("-O3", "-march=native", "-fopenmp", "-shared", "-fPIC")
ROOT = Path(__file__).resolve().parents[4]


def digest(path: Path) -> str:
    """Return the SHA-256 digest of an extension or source file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def identity(source: Path) -> dict:
    """Bind native code to its sources, CPU model and instruction set."""
    cpu = dict(
        line.split(":", 1)
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
        if ":" in line
    )
    cpu = {key.strip(): value.strip() for key, value in cpu.items()}
    return {
        "build_recipe_sha256": digest(Path(__file__)),
        "arch": platform.machine(),
        "model": cpu["model name"],
        "flags": sorted(cpu["flags"].split()),
        "sources": {
            p.name: digest(p)
            for p in sorted(source.iterdir())
            if p.suffix in {".c", ".h"}
        },
        "compiler_flags": list(FLAGS),
    }


def verify(build: Path, target: dict) -> dict:
    """Verify source and ISA identity, content hashes and dynamic loading."""
    receipt = json.loads((build / "receipt.json").read_text())
    if not receipt.get("compiler_version"):
        raise ValueError(
            "OrthoHMM receipt lacks compiler version; rebuild the extensions"
        )
    if receipt["target"] != target:
        raise ValueError("OrthoHMM target CPU or source mismatch")
    for name in LIBRARIES:
        path = build / f"{name}.so"
        if digest(path) != receipt["sha256"][path.name]:
            raise ValueError(f"OrthoHMM extension checksum mismatch: {path}")
        ctypes.CDLL(str(path))
    return receipt


def compile_libraries(prefix: Path, source: Path, target: dict, build: Path) -> None:
    """Publish a complete verified build atomically, including for concurrent runs."""
    build.parent.mkdir(exist_ok=True, parents=True)
    compiler = next(
        (
            str(p)
            for name in ("x86_64-conda-linux-gnu-cc", "gcc", "cc")
            if (p := prefix / "bin" / name).is_file()
        ),
        os.environ.get("CC", "gcc"),
    )
    compiler = shutil.which(compiler)
    if compiler is None:
        raise FileNotFoundError("OrthoHMM C compiler is unavailable")
    compiler_version = subprocess.check_output(
        [compiler, "--version"], text=True
    ).splitlines()[0]
    with tempfile.TemporaryDirectory(dir=build.parent) as temp:
        staged = Path(temp) / "build"
        staged.mkdir()
        hashes = {}
        for name in LIBRARIES:
            library = staged / f"{name}.so"
            subprocess.run(
                [compiler, *FLAGS, "-o", library, source / f"{name}.c"], check=True
            )
            hashes[library.name] = digest(library)
        receipt = {
            "compiler": compiler,
            "compiler_version": compiler_version,
            "target": target,
            "sha256": hashes,
        }
        (staged / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        verify(staged, target)
        try:
            staged.rename(build)
        except OSError:
            if not build.is_dir():
                raise


def main() -> None:
    """Build once or stage the matching libraries for one inference."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["build", "stage"])
    parser.add_argument("prefix", type=Path)
    parser.add_argument("destination", type=Path, nargs="?")
    args = parser.parse_args()
    if args.action == "stage" and args.destination is None:
        parser.error("stage requires a destination directory")
    paths = args.prefix.glob("lib/python*/site-packages/orthohmm/search/csrc")
    (source,) = {path.resolve() for path in paths}
    target = identity(source)
    key = hashlib.sha256(json.dumps(target, sort_keys=True).encode()).hexdigest()
    build = ROOT / "bin/orthohmm" / key
    if args.action == "build" and not build.is_dir():
        compile_libraries(args.prefix, source, target, build)
    if not build.is_dir():
        raise SystemExit(
            "OrthoHMM extensions missing for this CPU/source. "
            "Run tools/orthohmm/build.sh on the target CPU before inference."
        )
    receipt = verify(build, target)
    if args.action == "stage":
        for name in LIBRARIES:
            shutil.copyfile(build / f"{name}.so", args.destination / f"{name}.so")
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
