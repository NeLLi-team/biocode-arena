# Benchmark datasets

[Back to the quickstart](../README.md#quickstart) · [Category specifications](../README.md#choose-a-category)

The public kit provides **36 of 70 ranked datasets**. The official leaderboard covers all 70. Download [leaderboard results](../README.md#download-results) separately to compare scores.

## Check coverage before installing

```bash
pixi run --locked python -m nbb data list
pixi run --locked python -m nbb data list msa
```

The second command lists the available and missing dataset IDs for alignment. The prepared download includes two BAliBASE cases. The alignment leaderboard calls the JGI case `jgi-easy-protein-indels-v1`. Its dataset ID is `jgi-protein-indels-v1`, which the public kit omits.

| Category | Local / ranked | Default source | Transfer |
| --- | ---: | --- | ---: |
| `assembly` | 2/9 | Prepared archive | 18.5 GB |
| `binning` | 0/12 | Recipe pending | — |
| `genecalling` | 4/6 | Original sources | 41.5 MB |
| `homology` | 4/6 | Original sources | 5.5 GB |
| `msa` | 2/6 | Prepared archive | 37.2 MB |
| `orthologs` | 6/6 | Original sources | 1.3 GB |
| `phylo` | 2/9 | Prepared archive | 110.4 MB |
| `readmapping` | 7/7 | Original sources | 876.2 MB |
| `variantcalling` | 9/9 | Original sources | 24.0 GB |

Transfer size excludes environments, unpacked files and temporary space. For local rebuilds, allow about 1 GB for gene calling, 5 GB for orthologs, 25 GB each for homology and read mapping, and 50 GB for variant calling. Read mapping and variant calling can take hours.

## Install one or more categories

Run these commands from the kit root. Replace the category names in all three commands to change the selection. For variant calling, add `-e variantcalling-happy` to `pixi install`. Leave binning out until its recipe is available.

```bash
pixi install --locked -e default -e agent-cpu -e msa -e orthologs
pixi run --locked python -m nbb data install msa orthologs --output data
pixi run --locked python -m nbb data verify msa orthologs --output data
```

Each category has its own directory under `data/`. For example, `data/msa/processed/msa/` contains the alignment inputs and `data/msa/private/msa/` holds the evaluator references. Give the tool only the inputs selected by the harness. Keep the entire `private/` directory out of the tool's reach.

Set `NBB_DATA` to the category root before running `doctor` or `check`. Use the [environment variables from the quickstart](../README.md#1-install-and-verify-the-data) for the sandbox.

```bash
export NBB_DATA="$PWD/data/msa"
pixi run --locked python -m nbb doctor msa
```

## Interpret a local report

For **gene calling, read mapping and variant calling**, use the local report for development. The submission checker expects different case IDs in these categories. Local validation alone cannot establish that the submission checker will accept the report.

`nbb check --core` runs the development example and the available ranked datasets compatible with the tool. Use `nbb data verify` before checking a tool. Review `self_test.datasets` and `self_test.configuration_exclusions` in the descriptor afterward.

Only compare Quality against the leaderboard when all ranked IDs match. Use `nbb standings CATEGORY --top 1 --targets` without `--quality` to inspect the leader for an incomplete panel. A verified partial installation can still support development.
