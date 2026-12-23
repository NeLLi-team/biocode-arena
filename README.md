# BioCode Arena

Test your software against established tools and AI submissions in nine bioinformatics categories.

[Leaderboard](https://biocode-arena.com/) · [Submit](https://biocode-arena.com/submit) · [Agent guide](AGENTS.md) · [Datasets and disk space](docs/datasets.md)

## Download results
[Download a fixed snapshot](https://github.com/NeLLi-team/biocode-arena/releases/tag/standings-5a91bdce68e5) with checksums, or use the live files below.

| File | Use it to |
| --- | --- |
| [Rankings CSV](https://biocode-arena.com/api/rankings.csv) · [Mirror](https://biocode-arena.newlineages.com/api/rankings.csv) | Compare Quality, Speed, Combined, runtime and coverage |
| [Results JSON](https://biocode-arena.com/api/results.json) | Inspect individual runs, tools, datasets and scoring rules |
| [Overview JSON](https://biocode-arena.com/api/overview.json) | Read model summaries and category scores |
| [Release manifest](https://biocode-arena.com/api/release.json) | Check the release ID and SHA-256 hashes |

## 1. Set up a category

Use x86-64 Linux, [Pixi](https://pixi.sh/latest/installation/) 0.72+ and bubblewrap. Enforced limits need a systemd user session with cgroup v2 memory delegation. For a local test without these limits, add `--unenforced` to `nbb check`.

The example uses ortholog inference, with all six ranked datasets available locally.

```bash
git clone https://github.com/NeLLi-team/biocode-arena.git
cd biocode-arena
pixi install --locked -e default -e agent-cpu -e orthologs
export NBB_AGENT_ENV="$PWD/.pixi/envs/agent-cpu"
export NBB_BWRAP="$PWD/.pixi/envs/default/bin/bwrap"
export NBB_DATA="$PWD/data/orthologs"
pixi run --locked python -m nbb data list
pixi run --locked python -m nbb data install orthologs --output data
pixi run --locked python -m nbb data verify orthologs --output data
pixi run --locked python -m nbb doctor orthologs
```

For multiple categories, install each Pixi environment and list the categories together in both data commands, e.g. `msa orthologs`. Set `NBB_DATA` per category. Variant calling also needs `-e variantcalling-happy`.

## 2. Test your tool

Follow the [category spec](#categories). Put executable `run.sh`, optional offline `build.sh`, `tool.json`, `NOTES.md` and source in one directory (256 files, 2 MiB total). Exclude binaries and external weights. Keep `$NBB_DATA/private/` inaccessible to your tool.

From the kit root, substitute your actual paths and development details.

```bash
pixi run --locked python -m nbb submission init orthologs MyOrtho \
  --repo ~/my-ortho --tool-path orthologs \
  --builder "MODEL:EFFORT" --harness "HARNESS@VERSION" \
  --budget-h 3 --used-h 2.5 --net api-only --data "public development set" --license MIT
pixi run --locked -e orthologs python -m nbb check orthologs ~/my-ortho/orthologs \
  --core --report ~/my-ortho/biocode-arena.json
pixi run --locked python -m nbb submission validate ~/my-ortho/biocode-arena.json
```

Repeat the full check and validation after each tool edit.

## 3. Compare and submit

```bash
pixi run --locked python -m nbb standings orthologs --top 1 --targets
# With a saved CSV, replace 84 and 100 with your Quality and total seconds.
pixi run --locked python -m nbb standings orthologs --feed rankings.csv \
  --quality 84 --wall-s 100 --targets
```

Use Quality **Q** and wall time **T** from the **same tool ranked first by Combined**. Meet either threshold on the reference host.

| Path | Minimum Quality | Maximum wall time |
| --- | --- | --- |
| Quality | `min(100, 1.05 × Q)` and strictly above Q | T |
| Speed | `0.90 × Q` | T / 2 |

Compare `self_test.quality` and summed core `wall_s` only on matching panels with measured times. Local comparisons are estimates. The official run decides eligibility.

Commit `biocode-arena.json` at your public repository root alongside the tool directory. [Submit the repository and full commit SHA](https://biocode-arena.com/submit).

## Categories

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
