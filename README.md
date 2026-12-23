# BioCode Arena (v1.0)

Bioinformatics benchmark harness for evaluating custom tools beside established
software under fixed CPU, memory, and wall-time limits. Live leaderboards and
submission intake are hosted at [biocode-arena.com](https://biocode-arena.com/).

![BioCode Arena workflow](assets/workflow.svg)

## Requirements

- x86-64 Linux with `bwrap` (bubblewrap)
- [Pixi](https://pixi.sh/latest/installation/) >= 0.72
- Systemd user session with cgroup v2 memory delegation for enforced caps
  (otherwise pass `--unenforced` to `nbb check` for local runs)

## 1. Clone and install environments

Install the harness environment plus one or more benchmark categories (`msa`
and `orthologs` shown below):

```bash
git clone https://github.com/NeLLi-team/biocode-arena.git
cd biocode-arena
pixi install --locked -e default -e agent-cpu -e msa -e orthologs
export NBB_AGENT_ENV="$PWD/.pixi/envs/agent-cpu"
export NBB_BWRAP="$PWD/.pixi/envs/default/bin/bwrap"
pixi run --locked -e default python -m nbb doctor msa
```

Category-specific extra environments when running local scorers:
`variantcalling` also requires `-e variantcalling-happy`.

## 2. Install benchmark datasets

List available categories and transfer sizes offline, then install and verify
one or more categories:

```bash
pixi run --locked -e default python -m nbb data list
pixi run --locked -e default python -m nbb data install msa orthologs --output data
pixi run --locked -e default python -m nbb data verify msa orthologs --output data
```

Previously published datasets are fetched and postprocessed from their original
upstream sources rather than redistributed. See [docs/datasets.md](docs/datasets.md)
for all 70 ranked datasets, upstream recipes, and disk requirements. Never pass
`$NBB_DATA/private/` to a tool under evaluation.

## 3. Benchmark your tool and create `biocode-arena.json`

Read `benches/<category>/README.md` for the exact `run.sh` arguments, file
formats, `tool.json` schema, and `NOTES.md` headings. Host your tool source
(<= 2 MiB, <= 256 regular files, no prebuilt binaries or external weights) in a
subdirectory of your own public GitHub repository, then initialize, check, and
validate the root descriptor:

```bash
export NBB_DATA="$PWD/data/msa"
pixi run --locked -e default python -m nbb submission init msa fastalign \
  --repo ~/fastalign --tool-path align \
  --builder "MODEL:EFFORT" --harness "HARNESS@VERSION" \
  --budget-h 3 --used-h 2.5 --net api-only \
  --data "public development set only" --license MIT

pixi run --locked -e msa python -m nbb check msa ~/fastalign/align --core \
  --report ~/fastalign/biocode-arena.json

pixi run --locked -e default python -m nbb submission validate ~/fastalign/biocode-arena.json
```

For upstream-rebuilt categories (`genecalling`, `readmapping`, `variantcalling`),
also set `NBB_INTERNAL_DATA="$NBB_DATA"` and pass `--datasets <comma-list>`
using the verified IDs printed by `nbb data verify`. To compare local runtime
against an established baseline on the same host:

```bash
pixi run --locked -e msa python -m nbb baseline msa --tools mafft --tier easy
```

## 4. Check listing criteria and submit

Check current category thresholds against the live Software Ranking:

```bash
pixi run --locked -e default python -m nbb standings msa --targets
```

To qualify for an official External listing on the Software Ranking, a tool
must pass `nbb check --core` and satisfy at least one of two criteria on the
reference host against all complete ranked tools in its category:

1. **Speed path:** Quality within 10% of the category leader
   (`Quality >= 0.90 × Q_max`) and at least **5× faster**
   (`wall_time <= T_fastest / 5`) than the fastest ranked tool.
2. **Quality path:** Exceeds the highest Quality by at least **10%** of
   remaining headroom (`Quality >= Q_max + 0.10 × (100 − Q_max)`) and runs at
   least as fast (`wall_time <= T_best_quality`) as the fastest tool currently
   at `Q_max`.

When public and official core panels match, submissions below `0.90 × Q_max`
are rejected before reference-host evaluation.

Push `biocode-arena.json` and your tool directory to your public GitHub
repository, copy the full 40-character commit SHA (`git rev-parse HEAD`), and
submit it at [biocode-arena.com/submit](https://biocode-arena.com/submit).

## Benchmark categories

| Category | Spec | Primary metric |
| --- | --- | --- |
| `assembly` | [benches/assembly/README.md](benches/assembly/README.md) | Assembly quality |
| `binning` | [benches/binning/README.md](benches/binning/README.md) | GradeBins normalized score |
| `genecalling` | [benches/genecalling/README.md](benches/genecalling/README.md) | Exact CDS F1 |
| `homology` | [benches/homology/README.md](benches/homology/README.md) | Family AUC1 |
| `msa` | [benches/msa/README.md](benches/msa/README.md) | Total-column score (TC) |
| `orthologs` | [benches/orthologs/README.md](benches/orthologs/README.md) | Weighted pair F1 |
| `phylo` | [benches/phylo/README.md](benches/phylo/README.md) | Split recall + focal quartet |
| `readmapping` | [benches/readmapping/README.md](benches/readmapping/README.md) | All-placement F1 |
| `variantcalling` | [benches/variantcalling/README.md](benches/variantcalling/README.md) | Mean SNP + INDEL F1 |

## License

BSD-3-Clause-LBNL. See [LICENSE](LICENSE).
