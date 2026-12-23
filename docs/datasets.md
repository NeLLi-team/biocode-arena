# Benchmark datasets

BioCode Arena scores 70 ranked datasets across nine categories. Previously
published datasets that can be downloaded and postprocessed deterministically
from their original sources are rebuilt locally via pinned recipes in
`kit/recipes/` instead of being redistributed. BioCode Arena-original datasets
are hosted separately and remain private for now.

## Category breakdown

| Category | Ranked | Upstream fetch + postprocess | Privately hosted | Hosted size |
| --- | ---: | --- | --- | ---: |
| `orthologs` | 6 | 6/6 (`YGOB`, `QfO`/Zenodo `10517603`, `Open_Orthobench`) | None | 0 B |
| `variantcalling` | 9 | 9/9 (NIST GIAB, `brain-genomics-public`, ONT EPI2ME) | None | 0 B |
| `readmapping` | 7 | 7/7 (deterministic simulation from NCBI RefSeq / UCSC / GIAB) | None | 0 B |
| `binning` | 12 | 12/12 (GradeBins Zenodo `10.5281/zenodo.18840800`; recipe pending) | None | 0 B |
| `msa` | 6 | 5/6 (`BAliBASE 3`, `PREFAB4`, `SABRE`, `OXBench`) | 1 (`jgi-protein-indels-v1`) | 0.25 MB |
| `genecalling` | 6 | 4/6 (`isolates-legacy`, `isolates-verified`, `contigs`, `short-fragments`) | 2 (`soil-metag-long`, `soil-metag-diverse`) | 62.5 MB |
| `homology` | 6 | 4/6 (`scope40-v2-heldout`, `mmseqs-{1m,sub,full}-v2-1k`) | 2 (`pfam38-twilight-multidom`, `alisim-remote-evol`) | 93.0 MB |
| `phylo` | 9 | 2/9 (`sate-1000M1`, `ft2-aa1250`) + 1 empirical (`published-hard-empirical-phylogenies`) | 6 (`jgi-medium-*`, `jgi-hard-*`) | 106.5 MB |
| `assembly` | 9 | 2/9 (`easy-short` PRJEB29504, `easy-long` PRJEB85558) | 7 (`medium-*` 3.15 GB; `synthetic-{500,1000}-*` 131.56 GB) | 134.71 GB |
| **Total** | **70** | **51–52 of 70** | **18–19 of 70** | **134.97 GB** *(3.41 GB excl. 4 synthetic assembly sets)* |

## Installing categories

```bash
pixi run --locked -e default python -m nbb data list
pixi run --locked -e default python -m nbb data install msa orthologs genecalling --output data
pixi run --locked -e default python -m nbb data verify msa orthologs genecalling --output data
```

Each category installs into `<output>/<category>/` with inputs under
`processed/<category>/` and evaluator references under `private/<category>/`.
To inspect or run upstream recipes directly:

```bash
pixi run --locked -e default python kit/recipes/rebuild.py --list
pixi run --locked -e genecalling python kit/recipes/rebuild.py --run genecalling --data-root data/genecalling
```

## Disk and runtime notes (upstream rebuilds)

- `genecalling` (4/6): ~42 MB download, ~1 GB free disk, minutes.
- `orthologs` (6/6): ~1.3 GB download, ~5 GB free disk, minutes.
- `homology` (4/6): ~5.5 GB download (Steinegger Lab AWS Open Data, CC BY 4.0), ~25 GB free disk.
- `readmapping` (7/7): ~876 MB download, ~25 GB free disk; `dmel-hifi` (`pbccs`) takes ~2 hours on 8 CPUs.
- `variantcalling` (9/9): ~24 GB download, ~50 GB free disk, several hours for chromosome slicing and indexing.
