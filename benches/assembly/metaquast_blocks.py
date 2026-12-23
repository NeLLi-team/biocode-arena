"""Run pinned MetaQUAST with an exact corrected-block receipt, without package edits."""

import hashlib
import importlib
import json
import os
import runpy
import shutil
import sys
from pathlib import Path
from types import CodeType, FunctionType

from quast_libs import aligned_stats, qconfig

ORIGINAL = aligned_stats.do
OVERLAP_CORRECTION = {
    "id": "final-trimmed-mappings-v1",
    "module_sha256": "a19a810d1c9b2069f331bb66a419ac49cba9eff0bfbd4aeddb53b7e975b13fe4",
    "caller_sha256": "02b70e3f5047e8adcbdd7fcede773061cd73fd794e3ed824464eb43180d9a45b",
}
PARTITION_SOURCE_SHA256 = (
    "29bb70ab5d058be3b1b70faec3b9f292b5f15aab8b4560006fa44b0bd0957ac6"
)


def install_correction() -> None:
    """Patch only verified QUAST code, before analyze_contigs binds its caller."""
    module_name = "quast_libs.ca_utils.analyze_misassemblies"
    caller_name = "quast_libs.ca_utils.analyze_contigs"
    if caller_name in sys.modules:
        raise ValueError("QUAST correction requires an unbound analyze_contigs caller")
    upstream = importlib.import_module(module_name)
    source_path = Path(qconfig.__file__).parent / "ca_utils/analyze_misassemblies.py"
    caller_path = source_path.with_name("analyze_contigs.py")
    source_bytes = source_path.read_bytes()
    if (
        qconfig.quast_version().split(",")[0] != "5.3.0"
        or Path(upstream.__file__).resolve() != source_path.resolve()
        or hashlib.sha256(source_bytes).hexdigest()
        != OVERLAP_CORRECTION["module_sha256"]
        or sha256(caller_path) != OVERLAP_CORRECTION["caller_sha256"]
    ):
        raise ValueError("QUAST overlap correction source/caller mismatch")
    source = source_bytes.decode("utf-8")
    edits = (
        ("    cur_aligned_length = prev_align.len2\n", ""),
        (
            "    contig_aligned_lengths = []\n",
            (
                "    cur_aligned_length = prev_align.len2\n"
                "    contig_aligned_lengths = []\n"
            ),
        ),
        ("            cur_aligned_length -= internal_overlap\n", ""),
    )
    corrected = source
    for old, new in edits:
        if corrected.count(old) != 1:
            raise ValueError("QUAST overlap correction patch site mismatch")
        corrected = corrected.replace(old, new, 1)
    function_name = "process_misassembled_contig"
    codes = [
        next(
            code
            for code in compile(text, str(source_path), "exec").co_consts
            if isinstance(code, CodeType) and code.co_name == function_name
        )
        for text in (source, corrected)
    ]
    if upstream.process_misassembled_contig.__code__ != codes[0]:
        raise ValueError("QUAST overlap calculation binding mismatch")
    upstream.process_misassembled_contig = FunctionType(
        codes[1], upstream.__dict__, function_name
    )
    caller = importlib.import_module(caller_name)
    if (
        Path(caller.__file__).resolve() != caller_path.resolve()
        or caller.analyze_contigs.__globals__[function_name]
        is not upstream.process_misassembled_contig
    ):
        raise ValueError("QUAST overlap correction caller binding mismatch")


def install_partition_optimization() -> None:
    """Replace membership lists only, in the verified one-process partitioner."""
    upstream = importlib.import_module("quast_libs.metautils")
    source_path = Path(qconfig.__file__).parent / "metautils.py"
    source_bytes = source_path.read_bytes()
    if (
        Path(upstream.__file__).resolve() != source_path.resolve()
        or hashlib.sha256(source_bytes).hexdigest() != PARTITION_SOURCE_SHA256
    ):
        raise ValueError("QUAST partition source mismatch")
    source = source_bytes.decode("utf-8")
    optimized = source
    for old, new in (
        ("ref_contigs_names = values[1:]", "ref_contigs_names = set(values[1:])"),
        (
            "aligned_contigs_for_each_ref[ref_name] = []",
            "aligned_contigs_for_each_ref[ref_name] = set()",
        ),
        (
            "aligned_contigs_for_each_ref[ref_name].append(cont_name)",
            "aligned_contigs_for_each_ref[ref_name].add(cont_name)",
        ),
    ):
        if optimized.count(old) != 1:
            raise ValueError("QUAST partition patch site mismatch")
        optimized = optimized.replace(old, new, 1)
    codes = [
        {
            code.co_name: code
            for code in compile(text, str(source_path), "exec").co_consts
            if isinstance(code, CodeType)
        }
        for text in (source, optimized)
    ]
    for name in ("parallel_partition_contigs", "partition_contigs"):
        function = getattr(upstream, name)
        if (
            not isinstance(function, FunctionType)
            or function.__code__ != codes[0][name]
        ):
            raise ValueError("QUAST partition function binding mismatch")
    function_name = "parallel_partition_contigs"
    setattr(
        upstream,
        function_name,
        FunctionType(codes[1][function_name], upstream.__dict__),
    )


def capture_blocks(
    ref_fpath: str,
    aligned_contigs_fpaths: list[str],
    output_dirpath: str,
    aligned_lengths_lists: list[list[int]],
    aligned_stats_dirpath: str,
) -> dict:
    """Save only the combined-reference lists; later per-genome runs are separate."""
    if qconfig.is_combined_ref:
        receipt = {
            "schema": "assembly-corrected-blocks-v1",
            "quast_version": qconfig.quast_version().split(",")[0],
            "overlap_correction": OVERLAP_CORRECTION,
            "strict_na": qconfig.strict_NA,
            "linear_references": not qconfig.prokaryote,
            "reference_path": ref_fpath,
            "reference_sha256": sha256(Path(ref_fpath)),
            "assemblies": [
                snapshot_assembly(path, list(lengths), Path(output_dirpath), index)
                for index, (path, lengths) in enumerate(
                    zip(aligned_contigs_fpaths, aligned_lengths_lists, strict=True)
                )
            ],
        }
        path = Path(output_dirpath) / "corrected-blocks.json"
        with path.open("x", encoding="utf-8") as handle:
            json.dump(receipt, handle)
            handle.write("\n")
    return ORIGINAL(
        ref_fpath,
        aligned_contigs_fpaths,
        output_dirpath,
        aligned_lengths_lists,
        aligned_stats_dirpath,
    )


def snapshot_assembly(path: str, lengths: list[int], output: Path, index: int) -> dict:
    """Retain QUAST's exact normalized assembly when its temporary tree is removed."""
    snapshot = output / f"assessed-contigs-{index}.fa"
    os.link(path, snapshot)
    return {
        "path": path,
        "snapshot": snapshot.name,
        "sha256": sha256(snapshot),
        "lengths": lengths,
    }


def sha256(path: Path) -> str:
    """Bind QUAST's actual evaluated input bytes to the block inventory."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main() -> None:
    """Install a process-local hook before MetaQUAST imports the QUAST runner."""
    executable = shutil.which("metaquast.py")
    if executable is None:
        raise FileNotFoundError("locked metaquast.py is unavailable")
    install_correction()
    install_partition_optimization()
    aligned_stats.do = capture_blocks  # ty: ignore[invalid-assignment] # QUAST hook.
    sys.path.insert(0, str(Path(executable).parent))
    sys.argv[0] = executable
    runpy.run_path(executable, run_name="__main__")


if __name__ == "__main__":
    main()
