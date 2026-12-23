#!/usr/bin/env python3
"""Run a pinned native orthogroup caller in a fresh working directory.

Native identifiers are replaced by opaque tokens before inference. Any protein
absent from the native groups becomes a singleton. Broccoli chimeras belonging
to multiple groups become singletons if the exact overlap is declared in the
native chimeric_proteins report. Other duplicate assignments are errors.
"""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from collections.abc import Iterable, Iterator
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENVS = Path(
    os.environ.get("NBB_ORTHOLOGS_ENVS_ROOT") or (ROOT / ".pixi/envs")
).resolve()
TOOLS = {
    "orthofinder": ("orthologs-orthofinder", "3.2"),
    "proteinortho": ("orthologs-proteinortho", "6.3.7"),
    "broccoli": ("orthologs-broccoli", "2.0.1"),
    "sonicparanoid": ("orthologs-sonicparanoid", "2.0.9"),
    "orthohmm": ("orthologs-orthohmm", "0.2.0"),
}
PROTEINORTHO_SHA256 = "5732317cb843480e276e70267deb05362e618adffd5feef85f74d09f2aea48a7"
FASTA_SUFFIXES = {".faa", ".fasta", ".fa", ".fas", ".pep", ".prot"}
Groups = list[tuple[str, list[str]]]


def normalize(
    rows: Iterable[tuple[str, list[str]]],
    ids: dict[str, str],
    chimeras: dict[str, set[str]],
) -> list[list[str]]:
    """Restore original names and require a complete, disjoint partition."""
    grouped: dict[str, list[str]] = {}
    memberships: dict[str, set[str]] = defaultdict(set)
    for group, members in rows:
        if (
            not group
            or group in grouped
            or not members
            or len(set(members)) != len(members)
        ):
            raise ValueError(f"Malformed or repeated group {group!r}")
        grouped[group] = []
        for member in members:
            if member not in ids:
                raise ValueError(f"Unknown native ID {member!r} in {group}")
            memberships[member].add(group)
    if chimeras.keys() - ids.keys():
        raise ValueError("Unknown ID in chimeric protein report")
    partition = []
    for token, name in ids.items():
        groups = memberships[token]
        if (token in chimeras or len(groups) > 1) and groups != chimeras.get(token):
            raise ValueError(f"Undeclared overlap for {token}: {groups}")
        if len(groups) == 1:
            grouped[next(iter(groups))].append(name)
        else:
            partition.append([name])
    partition.extend(sorted(members) for members in grouped.values() if members)
    return sorted(partition)


def _stage_inputs(source: Path) -> dict[str, str]:
    files = sorted(
        p
        for p in source.iterdir()
        if p.is_file() and p.suffix.lower() in FASTA_SUFFIXES
    )
    if not files:
        raise ValueError(f"No proteome FASTA files in {source}")
    staged = Path("input")
    staged.mkdir()
    ids: dict[str, str] = {}
    seen: set[str] = set()
    for index, file in enumerate(files):
        header = False
        has_sequence = False
        with (
            file.open(encoding="utf-8") as fasta,
            (staged / f"s{index:05d}.faa").open("w", encoding="utf-8") as out,
        ):
            for raw in fasta:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if header and not has_sequence:
                        raise ValueError(f"Empty protein in {file}")
                    fields = line[1:].split()
                    if not fields or fields[0] in seen:
                        raise ValueError(
                            f"Empty or repeated FASTA ID in {file}: {line!r}"
                        )
                    token = f"p{len(ids):09d}"
                    ids[token] = fields[0]
                    seen.add(fields[0])
                    out.write(f">{token}\n")
                    header, has_sequence = True, False
                else:
                    if not header or not re.fullmatch(r"[A-Za-z*.-]+", line):
                        raise ValueError(f"Invalid FASTA sequence in {file}")
                    out.write(line + "\n")
                    has_sequence = True
            if not has_sequence:
                raise ValueError(f"Empty FASTA record or file in {file}")
    return ids


def _command(tool: str, threads: int) -> list[str]:
    count = str(threads)
    match tool:
        case "orthofinder":
            return [tool, "-f", "input", "-o", "native", "-t", count, "-a", count]
        case "proteinortho":
            return [
                tool,
                "-project=native",
                f"-cpus={count}",
                *map(str, sorted(Path("input").glob("*.faa"))),
            ]
        case "broccoli":
            return [tool, "-dir", "input", "-output", "native", "-threads", count]
        case "sonicparanoid":
            return [
                tool,
                "-i",
                "input",
                "-o",
                "native",
                "-p",
                "run",
                "-t",
                count,
                "--graph-only",
            ]
        case "orthohmm":
            Path("native").mkdir()
            return [tool, "input", "-o", "native", "-c", count]
        case _:
            raise ValueError(f"Unknown tool {tool!r}")


def proteinortho_cache(
    stock: Path, species_count: int, scratch: Path
) -> tuple[list[str], dict[str, str]]:
    """Select the native file cache, avoiding the two v6.3.7 SQLite defects."""
    source = stock.read_bytes()
    pristine_hash = hashlib.sha256(source).hexdigest()
    receipt = {
        "policy": "stock filesystem cache below ten input species",
        "pristine_sha256": pristine_hash,
        "executed_sha256": pristine_hash,
    }
    if species_count < 10:
        return [str(stock)], receipt
    if pristine_hash != PROTEINORTHO_SHA256:
        raise ValueError(f"Unexpected Proteinortho source SHA-256: {pristine_hash}")
    old = b"\nour $sql_min_files = 10;"
    if source.count(old) != 1:
        raise ValueError("Expected exactly one Proteinortho SQLite threshold")
    modified = source.replace(
        old, f"\nour $sql_min_files = {species_count + 1};".encode()
    )
    script = scratch / "proteinortho-filesystem-cache.pl"
    with script.open("xb") as stream:
        stream.write(modified)
    receipt.update(
        policy="native filesystem cache forced above the current species count",
        executed_sha256=hashlib.sha256(modified).hexdigest(),
    )
    return [
        str(stock.parent / "perl"),
        str(script),
        f"-binpath={stock.parent}",
    ], receipt


def _run(tool: str, threads: int) -> None:
    prefix, version = TOOLS[tool]
    env_dir = ENVS / prefix
    env = dict(
        os.environ,
        PATH=f"{env_dir}/bin:{os.environ['PATH']}",
        PYTHONNOUSERSITE="1",
        OMP_NUM_THREADS=str(threads),
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        RAYON_NUM_THREADS=str(threads),
        PYTHONDONTWRITEBYTECODE="1",
    )
    extension_receipt = None
    if tool in ("sonicparanoid", "orthohmm"):
        # SonicParanoid installs executables beside its own module on startup.
        # Stage the verified host build over OrthoHMM's bundled libraries.
        (module,) = {
            p.resolve() for p in env_dir.glob(f"lib/python*/site-packages/{tool}")
        }
        local = Path("local-site").resolve()
        local.mkdir()
        installed = local / module.name
        ignored = ("__pycache__", "*.so") if tool == "orthohmm" else ("__pycache__",)
        shutil.copytree(module, installed, ignore=shutil.ignore_patterns(*ignored))
        env["PYTHONPATH"] = str(local)
        if tool == "orthohmm":
            env.update(
                OMP_NUM_THREADS="1",
                OMP_THREAD_LIMIT="1",
                NUMBA_NUM_THREADS="1",
                CUDA_VISIBLE_DEVICES="",
                NUMBA_CACHE_DIR=str(Path("numba-cache").resolve()),
            )
            stage = subprocess.run(
                [
                    str(env_dir / "bin/python"),
                    str(ROOT / "benches/orthologs/tools/orthohmm/extensions.py"),
                    "stage",
                    str(env_dir),
                    str(installed / "search/csrc"),
                ],
                env=env,
                check=True,
                text=True,
                stdout=subprocess.PIPE,
            )
            extension_receipt = json.loads(stage.stdout)
    command = _command(tool, threads)
    executable = env_dir / "bin" / command[0]
    command[0] = str(executable)
    cache = {}
    if tool == "proteinortho":
        species_count = len(list(Path("input").glob("*.faa")))
        prefix_cmd, cache = proteinortho_cache(executable, species_count, Path.cwd())
        command = [*prefix_cmd, *command[1:]]
    Path("command.json").write_text(
        json.dumps(
            {
                "tool": tool,
                "version": version,
                "argv": command,
                "build": [],
                **({"extensions": extension_receipt} if extension_receipt else {}),
                **({"proteinortho_cache": cache} if cache else {}),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    with Path("native.log").open("w", encoding="utf-8") as log:
        subprocess.run(
            command, check=True, stdout=log, stderr=subprocess.STDOUT, env=env
        )


def _table(path: Path, prefix: tuple[str, ...]) -> Iterator[list[str]]:
    csv.field_size_limit(min(sys.maxsize, 1 << 31))
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if tuple(header[: len(prefix)]) != prefix:
            raise ValueError(f"Unexpected header in {path}: {header!r}")
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"Malformed row in {path} at line {reader.line_num}")
            yield row


def _members(cells: list[str]) -> list[str]:
    return [
        token.strip()
        for cell in cells
        if cell not in ("", "*")
        for token in cell.split(",")
    ]


def _read_broccoli(base: Path) -> tuple[Groups, dict[str, set[str]]]:
    chimeras: dict[str, set[str]] = {}
    stage = base / "dir_step3"
    groups = [
        (group, members.split())
        for group, members in _table(
            stage / "orthologous_groups.txt", ("#OG_name", "protein_names")
        )
    ]
    for _, member, count, fused in _table(
        stage / "chimeric_proteins.txt",
        ("#species_file", "protein_name", "nb_OG_fused", "list_fused_OGs"),
    ):
        declared = set(fused.split())
        if len(declared) != int(count) or member in chimeras:
            raise ValueError(f"Malformed chimeric declaration for {member}")
        chimeras[member] = declared
    return groups, chimeras


def _read_native(tool: str) -> tuple[Groups, dict[str, set[str]]]:
    base = Path("native")
    groups: Groups = []
    chimeras: dict[str, set[str]] = {}
    if tool == "orthofinder":
        (working,) = base.glob("Results_*/WorkingDirectory")
        sequence_ids = dict(
            line.split(": ", 1)
            for line in (working / "SequenceIDs.txt")
            .read_text(encoding="utf-8")
            .splitlines()
        )
        for row in _table(
            working / "N0.ids.tsv", ("HOG", "OG", "Gene Tree Parent Clade")
        ):
            groups.append(
                (row[0], [sequence_ids[token] for token in _members(row[3:])])
            )
    elif tool == "proteinortho":
        for index, row in enumerate(
            _table(
                Path("native.proteinortho.tsv"), ("# Species", "Genes", "Alg.-Conn.")
            )
        ):
            members = _members(row[3:])
            if len(members) != int(row[1]):
                raise ValueError(f"Incorrect gene count in proteinortho row {index}")
            groups.append((str(index), members))
    elif tool == "broccoli":
        return _read_broccoli(base)
    elif tool == "sonicparanoid":
        path = base / "runs/run/ortholog_groups/flat.ortholog_groups.tsv"
        groups = [(row[0], _members(row[1:])) for row in _table(path, ("group_id",))]
    elif tool == "orthohmm":
        with (base / "orthohmm_orthogroups.txt").open(encoding="utf-8") as handle:
            for line in handle:
                group, *members = line.split()
                groups.append((group, members))
    return groups, chimeras


def main() -> None:
    """Run inference under the current scratch directory and export a two-column TSV."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", choices=TOOLS)
    parser.add_argument("proteomes", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("threads", type=int)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    ids = _stage_inputs(args.proteomes)
    _run(args.tool, args.threads)
    groups, chimeras = _read_native(args.tool)
    partition = normalize(groups, ids, chimeras)
    with args.output.open("w", encoding="utf-8") as out:
        for index, members in enumerate(partition, 1):
            for member in members:
                out.write(f"OG{index:08d}\t{member}\n")


if __name__ == "__main__":
    main()
