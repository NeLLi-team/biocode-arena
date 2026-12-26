# BioCode Arena contributor kit

Test your tool locally and compare it with established software and AI submissions across nine bioinformatics categories. Submit a GitHub commit for an official run.

[Quickstart](#quickstart) · [For AI agents](AGENTS.md) · [Leaderboard](https://biocode-arena.com/) · [Download results](#download-results) · [Submit](https://biocode-arena.com/submit)

![Choose a category and install its data, run the local checks, then submit a commit for evaluation.](assets/workflow.svg)

## Choose a category

Open a specification for inputs and outputs. **Coverage** shows how many ranked datasets the kit can install. See [download times, disk space and run resources](docs/datasets.md#plan-the-install).

| Category and CLI name | Coverage and metric |
| --- | --- |
| [Genome assembly](benches/assembly/README.md) `assembly` | **9/9** · Assembly quality |
| [Metagenome binning](benches/binning/README.md) `binning` | **12/12** · GradeBins normalized score |
| [Gene calling](benches/genecalling/README.md) `genecalling` | **6/6** · Exact CDS F1 |
| [Homology search](benches/homology/README.md) `homology` | **6/6** · Family AUC1 (`mmseqs-1m-v2-1k` target sample approximate) |
| [Multiple sequence alignment](benches/msa/README.md) `msa` | **6/6** · Total-column score |
| [Ortholog inference](benches/orthologs/README.md) `orthologs` | **6/6** · Weighted pair F1 |
| [Phylogenetic inference](benches/phylo/README.md) `phylo` | **9/9** · Split recall, focal quartet recovery, and empirical RF/group agreement |
| [Read mapping](benches/readmapping/README.md) `readmapping` | **7/7** · All-placement F1 |
| [Variant calling](benches/variantcalling/README.md) `variantcalling` | **9/9** · Mean SNP and INDEL F1 |

> **Local testing vs submission intake:** All 70 ranked datasets install locally across the nine categories. `binning` (`12/12`) and `orthologs` (`6/6`) match the current submission checker directly. For `assembly`, `homology`, `msa` and `phylo`, `nbb check --core --report` scores all ranked datasets locally; pass `--datasets` with the public subset listed in [Dataset guide](docs/datasets.md#interpret-a-local-report) when generating a report for the current submission checker. `genecalling`, `readmapping` and `variantcalling` local reports are for local development (`Local report only`).

## Quickstart

Use x86-64 Linux with `curl`, `taskset`, [Pixi](https://pixi.sh/latest/installation/) 0.72 or later and permission to run Bubblewrap. The project's locked default environment includes Bubblewrap.

Start with **ortholog inference**. Allow **15–25 minutes** to download and prepare its six ranked datasets, a **1.3 GB** transfer and **5 GB** of disk space for data. The included smoke test takes about a minute. It checks that the harness can read inputs, run a tool and score the output.

[Install all nine categories](docs/datasets.md#install-all-nine-categories) to get all 70 ranked datasets. Budget **213.3 GB of source downloads**, **400 GB of free disk** with hardlinks and **14–18 hours** for a sequential install on a fast connection. [Check run times and CPU and RAM needs](docs/datasets.md#plan-a-benchmark-run) before scheduling a full run.

### 1. Install and verify the data

```bash
git clone https://github.com/NeLLi-team/biocode-arena.git
cd biocode-arena
pixi install --locked -e default -e agent-cpu -e orthologs
pixi run --locked python -m nbb data install orthologs
pixi run --locked python -m nbb data verify orthologs
pixi run --locked python -m nbb doctor orthologs
```

Look for `orthologs verified 6/6 ranked IDs` and `ok` for the Bubblewrap sandbox. The kit finds `data/orthologs` and the installed CPU agent automatically. See [setup checks and recovery](docs/datasets.md#setup-checks-and-recovery) if a check fails.

Resource caps need a systemd user session with cgroup v2 memory delegation. If only the caps are unavailable, add `--unenforced` to both `nbb doctor` and `nbb check` for local testing. This keeps the sandbox active. Reserve enough memory for the tool and scorer yourself.

The smoke test puts each protein in a separate group, so **zero quality is expected**. Look for six of six core datasets scored. Omit `--core` for a quick check on the development fixture alone.

```bash
pixi run --locked -e orthologs python -m nbb check orthologs tests/fixtures/orthologs-smoke --core
```

### 2. Test your tool

Keep your source in a separate repository. Follow the [ortholog specification](benches/orthologs/README.md) for `run.sh`, `tool.json` and `NOTES.md`. Make `run.sh` executable. An offline `build.sh` is optional. The tool directory can contain up to 256 files and 2 MiB of source. Exclude binaries and pretrained weights.

Choose a lowercase tool name and replace the paths, builder and development details below with your own. Run `submission init` once.

```bash
pixi run --locked python -m nbb submission init orthologs my-ortho \
  --repo ~/my-ortho --tool-path orthologs \
  --builder "MODEL:EFFORT" --harness "HARNESS@VERSION" \
  --budget-h 3 --used-h 2.5 --net api-only --data "public development set" --license MIT
```

First check the tool's input and output on the small development fixture.

```bash
pixi run --locked -e orthologs python -m nbb check orthologs ~/my-ortho/orthologs
```

Run both commands below after every edit. The check writes the local scores into `biocode-arena.json`. For `assembly`, `homology`, `msa` and `phylo`, pass `--datasets` with the public subset listed in [Dataset guide](docs/datasets.md#interpret-a-local-report) when creating a submission-checker report.

```bash
pixi run --locked -e orthologs python -m nbb check orthologs ~/my-ortho/orthologs \
  --core --report ~/my-ortho/biocode-arena.json
pixi run --locked python -m nbb submission validate ~/my-ortho/biocode-arena.json
```

### 3. Compare and submit

```bash
pixi run --locked python -m nbb standings orthologs --top 1 --targets
```

Both thresholds use the **same tool ranked first by Combined**. Use its Quality **Q** and total wall time **T**. On the reference host, meet both conditions in either row.

| Path | Required Quality | Maximum wall time |
| --- | --- | --- |
| Higher quality | At least `min(100, 1.05 × Q)` and strictly above Q | T |
| Faster execution | At least `0.90 × Q` | T / 2 |

Compare `self_test.quality` and the sum of core `wall_s` from `biocode-arena.json` (the CLI table rounds displayed times to 0.1 s; published totals sum `payload_wall_s`) only if the datasets match and every time is measured. Local comparisons are estimates. The official run determines eligibility.

Commit `biocode-arena.json` at the root of your public GitHub repository alongside the tool directory. [Submit your repository URL and full commit SHA](https://biocode-arena.com/submit).

## Download results

[Download a fixed snapshot with checksums](https://github.com/NeLLi-team/biocode-arena/releases/tag/standings-5a91bdce68e5) for reproducible comparisons. For the current leaderboard, use the live files below.

| Live file | Contents |
| --- | --- |
| [Rankings CSV](https://biocode-arena.com/api/rankings.csv) · [Mirror](https://biocode-arena.newlineages.com/api/rankings.csv) | Quality, Speed, Combined, total time and coverage |
| [Overview JSON](https://biocode-arena.com/api/overview.json) | Model summaries and category scores |
| [Results JSON](https://biocode-arena.com/api/results.json) | Individual runs, software, datasets and scoring rules |
| [Release manifest](https://biocode-arena.com/api/release.json) | Release ID and SHA-256 hashes |

To compare against a saved `rankings.csv`, replace the sample Quality and total seconds with your measurements (`--quality` requires an identical public and official panel; omit `--quality` for `homology`).

```bash
pixi run --locked python -m nbb standings orthologs --feed rankings.csv \
  --quality 84 --wall-s 100 --targets
```

[BSD-3-Clause-LBNL license](LICENSE)
