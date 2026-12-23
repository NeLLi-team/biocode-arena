"""Run within-species compression plus Proteinortho or pooled similarity controls.

DIAMOND uses approximate identity. Proteins of length at most 10 are retained
as distinct CD-HIT representatives because that program discards them.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Iterable, Iterator
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

import infer  # noqa: E402  # Allow standalone execution by wrappers and tests.

SCRIPT = Path(__file__).resolve()
ENVS = Path(
    os.environ.get("NBB_ORTHOLOGS_ENVS_ROOT") or (SCRIPT.parents[2] / ".pixi/envs")
).resolve()
CLUSTER_ENV = ENVS / "orthologs"
PACKAGES = {
    "linclust": "mmseqs2",
    "linclust-direct": "mmseqs2",
    "deepclust-direct": "diamond",
    "mmseqs": "mmseqs2",
    "deepclust": "diamond",
    "cd-hit": "cd-hit",
    "usearch": "usearch",
}


def _assign(rows: Iterable[tuple[str, str]], expected: set[str]) -> dict[str, str]:
    calls = {}
    for group, member in rows:
        if not group or member not in expected or member in calls:
            raise ValueError(f"Unknown or repeated cluster member: {member!r}")
        calls[member] = group
    if calls.keys() != expected:
        raise ValueError(f"Missing {len(expected - calls.keys())} cluster member(s)")
    return calls


def membership(rows: Iterable[tuple[str, str]], expected: set[str]) -> dict[str, str]:
    """Require a full partition with a self-assigned representative for each cluster."""
    calls = _assign(rows, expected)
    if any(calls.get(rep) != rep for rep in calls.values()):
        raise ValueError("Missing or inconsistent representative")
    return calls


def expand(calls: dict[str, str], groups: Iterable[tuple[str, str]]) -> dict[str, str]:
    """Propagate the group of each representative to every protein it represents."""
    by_rep = _assign(groups, set(calls.values()))
    return {gene: by_rep[rep] for gene, rep in calls.items()}


def _commands(tool: str, threads: int) -> list[list[str]]:
    count = str(threads)
    match tool:
        case "linclust" | "linclust-direct" | "mmseqs":
            mode = "easy-cluster" if tool == "mmseqs" else "easy-linclust"
            commands = [
                [
                    "mmseqs",
                    mode,
                    "seq.faa",
                    "clu",
                    "tmp",
                    "--min-seq-id",
                    "0.35" if tool == "linclust-direct" else "0.90",
                    "-c",
                    "0.8",
                    "--cov-mode",
                    "0",
                    "--alignment-mode",
                    "3",
                    "--remove-tmp-files",
                    "1",
                    "--threads",
                    count,
                ]
            ]
        case "cd-hit":
            commands = [
                [
                    "cd-hit",
                    "-i",
                    "seq.faa",
                    "-o",
                    "clu",
                    "-c",
                    "0.90",
                    "-n",
                    "5",
                    "-aL",
                    "0.8",
                    "-aS",
                    "0.8",
                    "-T",
                    count,
                    "-M",
                    "0",
                    "-d",
                    "0",
                ]
            ]
        case "deepclust" | "deepclust-direct":
            mode = "cluster" if tool == "deepclust" else "deepclust"
            identity = ["--approx-id", "90"] if tool == "deepclust" else []
            commands = [
                [
                    "diamond",
                    "makedb",
                    "--in",
                    "seq.faa",
                    "-d",
                    "seq",
                    "--threads",
                    count,
                ],
                [
                    "diamond",
                    mode,
                    "-d",
                    "seq",
                    "-o",
                    "clu.tsv",
                    *identity,
                    "--mutual-cover",
                    "80",
                    "-p",
                    count,
                    "--tmpdir",
                    ".",
                ],
            ]
        case "usearch":
            commands = [
                [
                    "usearch",
                    "-cluster_fast",
                    "seq.faa",
                    "-id",
                    "0.90",
                    "-query_cov",
                    "0.8",
                    "-target_cov",
                    "0.8",
                    "-threads",
                    count,
                    "-uc",
                    "clu.uc",
                ]
            ]
        case _:
            raise ValueError(f"Unknown tool {tool!r}")
    return [[str(CLUSTER_ENV / "bin" / binary), *args] for binary, *args in commands]


def _tsv(path: Path) -> Iterator[tuple[str, str]]:
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            group, member = line.rstrip("\n").split("\t")
            yield group, member


def _cdhit_rows(path: Path) -> Iterator[tuple[str, str]]:
    for block in path.read_text(encoding="utf-8").split(">Cluster ")[1:]:
        members = []
        reps = []
        for line in block.splitlines()[1:]:
            match = re.fullmatch(r"\d+\s+\d+aa, >(p\d+)\.\.\. (.+)", line)
            if not match:
                raise ValueError(f"Unexpected CD-HIT row: {line!r}")
            gene, assignment = match.groups()
            members.append(gene)
            if assignment == "*":
                reps.append(gene)
        (rep,) = reps
        for gene in members:
            yield rep, gene


def _rows(tool: str, stage: Path) -> Iterator[tuple[str, str]]:
    if tool == "cd-hit":
        yield from _cdhit_rows(stage / "clu.clstr")
    elif tool == "usearch":
        with (stage / "clu.uc").open(encoding="utf-8") as stream:
            for line in stream:
                fields = line.rstrip("\n").split("\t")
                if fields[0] == "S":
                    yield fields[8], fields[8]
                elif fields[0] == "H":
                    yield fields[9], fields[8]
    else:
        yield from _tsv(
            stage / ("clu.tsv" if tool.startswith("deepclust") else "clu_cluster.tsv")
        )


def _read_staged(path: Path) -> dict[str, str]:
    # infer._stage_inputs already checked the original sequences and IDs.
    records = {}
    for record in path.read_text(encoding="utf-8").split(">")[1:]:
        name, *lines = record.splitlines()
        records[name] = "".join(lines)
    return records


def _compress(
    tool: str, fasta: Path, commands: list[list[str]], dest: Path
) -> dict[str, str]:
    stage = Path(fasta.stem)
    stage.mkdir()
    sequences = _read_staged(fasta)
    skipped = {
        name for name, seq in sequences.items() if tool == "cd-hit" and len(seq) <= 10
    }
    selected = sequences.keys() - skipped
    order = sorted(selected, key=lambda name: (-len(sequences[name]), name))
    with (stage / "seq.faa").open("w", encoding="utf-8") as stream:
        for name in order:
            stream.write(f">{name}\n{sequences[name]}\n")
    executed = commands if len(selected) > 1 else []
    (stage / "argv.json").write_text(json.dumps(executed) + "\n", encoding="utf-8")
    if executed:
        with (stage / "cluster.log").open("w", encoding="utf-8") as log:
            for command in executed:
                subprocess.run(
                    command, cwd=stage, stdout=log, stderr=subprocess.STDOUT, check=True
                )
        calls = membership(_rows(tool, stage), set(selected))
    else:
        calls = {name: name for name in selected}
    calls.update((name, name) for name in skipped)
    with dest.open("x", encoding="utf-8") as stream:
        for rep in sorted(set(calls.values())):
            stream.write(f">{rep}\n{sequences[rep]}\n")
    return calls


def _package(prefix: Path, package: str) -> dict[str, str]:
    for receipt in (prefix / "conda-meta").glob(f"{package}-*.json"):
        record = json.loads(receipt.read_text(encoding="utf-8"))
        if record["name"] == package:
            return {key: record[key] for key in ("name", "version", "build")}
    raise ValueError(f"No {package} package in {prefix}")


def _direct(
    tool: str, original: dict[str, str], output: Path, commands: list[list[str]]
) -> None:
    """Cluster the union of the proteomes and require native assignment of every ID."""
    with Path("seq.faa").open("xb") as pooled:
        for fasta in sorted(Path("input").glob("*.faa")):
            with fasta.open("rb") as species:
                shutil.copyfileobj(species, pooled)
    receipt = {
        "tool": tool,
        "method": "pooled_similarity",
        "clusterer": _package(CLUSTER_ENV, PACKAGES[tool]),
        "argv": commands,
        "input_proteins": len(original),
    }
    Path("command.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
    with Path("cluster.log").open("w", encoding="utf-8") as log:
        for command in commands:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    calls = membership(_rows(tool, Path.cwd()), set(original))
    with output.open("w", encoding="utf-8") as stream:
        for token, rep in sorted(calls.items()):
            stream.write(f"{rep}\t{original[token]}\n")


def main() -> None:
    """Run one compression and inference pipeline in a fresh working directory."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", choices=PACKAGES)
    parser.add_argument("proteomes", type=Path)
    parser.add_argument("out_tsv", type=Path)
    parser.add_argument("threads", type=int)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    os.environ["PATH"] = f"{CLUSTER_ENV}/bin:{os.environ['PATH']}"
    original = infer._stage_inputs(args.proteomes)  # noqa: SLF001  # Shared FASTA contract.
    commands = _commands(args.tool, args.threads)
    if args.tool.endswith("-direct"):
        _direct(args.tool, original, args.out_tsv, commands)
        return
    representatives = Path("representatives").resolve()
    representatives.mkdir()
    calls = {}
    for fasta in sorted(Path("input").glob("*.faa")):
        calls.update(
            _compress(args.tool, fasta, commands, representatives / fasta.name)
        )
    if calls.keys() != original.keys():
        raise ValueError("Incomplete compression partition")
    native = Path("inference")
    native.mkdir()
    output = (native / "representative_groups.tsv").resolve()
    command = [
        sys.executable,
        str(SCRIPT.with_name("infer.py")),
        "proteinortho",
        str(representatives),
        str(output),
        str(args.threads),
    ]
    po_env = infer.ENVS / infer.TOOLS["proteinortho"][0]
    receipt = {
        "tool": args.tool,
        "precluster": _package(CLUSTER_ENV, PACKAGES[args.tool]),
        "proteinortho": _package(po_env, "proteinortho"),
        "diamond": _package(po_env, "diamond"),
        "argv": command,
        "per_species_argv": "s*/argv.json",
        "native_argv": "inference/command.json",
        "input_proteins": len(calls),
        "representatives": len(set(calls.values())),
    }
    Path("command.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
    subprocess.run(command, cwd=native, check=True)
    if "using diamond" not in (native / "native.log").read_text(encoding="utf-8"):
        raise ValueError("Proteinortho did not report the DIAMOND search step")
    partition = expand(calls, _tsv(output))
    with args.out_tsv.open("w", encoding="utf-8") as stream:
        for token, group in sorted(partition.items()):
            stream.write(f"{group}\t{original[token]}\n")


if __name__ == "__main__":
    main()
