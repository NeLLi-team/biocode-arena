# BioCode Arena (v1.0)

Bioinformatics benchmark harness for evaluating custom tools beside established
software under fixed CPU, memory, and wall-time limits. Live leaderboards and
submission intake are hosted at [biocode-arena.com](https://biocode-arena.com/).
Coding agents can follow [AGENTS.md](AGENTS.md).

![BioCode Arena workflow](assets/workflow.svg)

## Requirements

- x86-64 Linux with `bwrap` (bubblewrap)
- [Pixi](https://pixi.sh/latest/installation/) >= 0.72
- Systemd user session with cgroup v2 memory delegation for enforced caps
  (otherwise pass `--unenforced` to `nbb check` for local runs)

## 1. Clone and install environments

Install the harness environment plus one or more benchmark categories (`msa`
and `orthologs` shown below).

```bash
git clone https://github.com/NeLLi-team/biocode-arena.git
cd biocode-arena
pixi install --locked -e default -e agent-cpu -e msa -e orthologs
export NBB_AGENT_ENV="$PWD/.pixi/envs/agent-cpu"
export NBB_BWRAP="$PWD/.pixi/envs/default/bin/bwrap"
pixi run --locked -e default python -m nbb doctor msa
```

`variantcalling` also requires `-e variantcalling-happy`.

## 2. Download, install and verify the category benchmark

Every official entry needs the selected category's benchmark data. Check
transfer sizes with `data list`. Run `data install` to download and prepare the
data, then `data verify` to check the installation. Stop if verification fails.
The example installs two categories. You can name just the one you need.

```bash
pixi run --locked -e default python -m nbb data list
pixi run --locked -e default python -m nbb data install msa orthologs --output data
pixi run --locked -e default python -m nbb data verify msa orthologs --output data
```

Some categories rebuild datasets from the original upstream sources.
See [docs/datasets.md](docs/datasets.md)
for all 70 ranked datasets, upstream recipes, and disk requirements. Never pass
`$NBB_DATA/private/` to a tool under evaluation.

## 3. Benchmark your tool and create `biocode-arena.json`

Read `benches/<category>/README.md` for the exact `run.sh` arguments, file
formats, `tool.json` schema, and `NOTES.md` headings. Keep your tool source
(<= 2 MiB, <= 256 regular files, no prebuilt binaries or external weights) in a
subdirectory of your own repository. Replace the example paths and builder
details with your own. Run the full public self-test and validate the report.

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

A successful `check --core --report` runs the development and all public core
cases and writes `self_test` into the root descriptor. Repeat the check and
validation after any tool change. A development run or a selection made with
`--datasets` cannot produce the submission report.

For a separate timing comparison on the same machine, run a baseline.

```bash
pixi run --locked -e msa python -m nbb baseline msa --tools mafft --tier easy
```

## 4. Compare with the current leader

Refresh the category's Software Ranking before submitting.

```bash
pixi run --locked -e default python -m nbb standings msa --top 1 --targets
```

If the main site is unavailable, add
`--feed https://biocode-arena.newlineages.com/api/rankings.csv` to use the
official mirror.

Use Quality `Q` and total wall time in seconds `T` from **the same row, rank 1 by
Combined**. An External listing requires a passing self-test and either of
these results on the reference host.

| Path | Minimum Quality (0 to 100) | Maximum wall time |
| --- | --- | --- |
| Quality | `min(100, 1.05 × Q)` and strictly above `Q` | `T` |
| Speed | `0.90 × Q` | `T / 2` |

For a leader scoring 80 in 100 seconds, a 5% relative Quality gain means
scoring at least 84 in at most 100 seconds. The speed path requires at
least 72 in at most 50 seconds. If the leader scores 99, a score of 100
in the same time qualifies. At a leader score of 100, only the speed
path remains open.

When public and official panels match, use `self_test.quality` and the sum
of core `self_test.datasets` wall times (`wall_s`) for a local estimate.
Replace these sample numbers with your measurements.

```bash
pixi run --locked -e default python -m nbb standings orthologs --top 1 --targets --quality 84 --wall-s 100
```

If the panels differ, as for `msa`, use `--targets` alone. A partial panel
cannot predict official placement. Local timing is an estimate. The official
run determines eligibility. If the leader lacks a recorded time, neither
path can be verified.

## 5. Submit the tested commit

Submit only after the category benchmark and self-test pass. Check the
criteria above before you request an official run. Push
`biocode-arena.json` and your tool directory to your public GitHub
repository, copy the full 40-character commit SHA (`git -C ~/fastalign rev-parse HEAD`), and
submit it through [the official form](https://biocode-arena.newlineages.com/submit).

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
