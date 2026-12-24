# Benchmark datasets

[Back to the quickstart](../README.md#quickstart) · [Category specifications](../README.md#choose-a-category)

The public kit provides **39 of 70 ranked datasets**. The official leaderboard covers all 70. Download [leaderboard results](../README.md#download-results) separately to compare scores.

## Check coverage before installing

```bash
pixi run --locked python -m nbb data list
pixi run --locked python -m nbb data list msa
```

The second command lists the available and missing dataset IDs for alignment. The original-source recipe builds five published panels (BAliBASE 3 RV11-12, BAliBASE 3 RV20-50, PREFAB4, SABRE and OXBench). The alignment leaderboard calls the omitted JGI case `jgi-easy-protein-indels-v1` (dataset ID `jgi-protein-indels-v1`).

| Category | Coverage and download |
| --- | --- |
| `assembly` | **2/9** · Prepared archive · 18.5 GB |
| `binning` | **0/12** · Recipe pending |
| `genecalling` | **4/6** · Original sources · 41.5 MB |
| `homology` | **4/6** · Original sources · 5.5 GB |
| `msa` | **5/6** · Original sources · 32.3 MB |
| `orthologs` | **6/6** · Original sources · 1.3 GB |
| `phylo` | **2/9** · Prepared archive · 110.4 MB |
| `readmapping` | **7/7** · Original sources · 876.2 MB |
| `variantcalling` | **9/9** · Original sources · 24.0 GB |

Transfer size excludes environments, unpacked files and temporary space. For local rebuilds, allow about 250 MB for alignment, 1 GB for gene calling, 5 GB for orthologs, 25 GB each for homology and read mapping, and 50 GB for variant calling. Read mapping and variant calling can take hours.

## Install one or more categories

Run these commands from the kit root. Replace the category names in all three commands to change the selection. For variant calling, add `-e variantcalling-happy` to `pixi install`. Leave binning out until its recipe is available.

```bash
pixi install --locked -e default -e agent-cpu -e msa -e orthologs
pixi run --locked python -m nbb data install msa orthologs --output data
pixi run --locked python -m nbb data verify msa orthologs --output data
```

Each category has its own directory under `data/`. For example, `data/msa/processed/msa/` contains the alignment inputs and `data/msa/private/msa/` holds the evaluator references. Give the tool only the inputs selected by the harness. Keep the entire `private/` directory out of the tool's reach. If upgrading `msa` from an earlier prepared-archive install, use a fresh `--output` directory or remove the old `data/msa` directory first.

Set `NBB_DATA` to the category root before running `doctor` or `check`. Set `NBB_AGENT_ENV` as shown in the [quickstart](../README.md#1-install-and-verify-the-data).

```bash
export NBB_DATA="$PWD/data/msa"
pixi run --locked python -m nbb doctor msa
```

## Interpret a local report

For **gene calling, read mapping and variant calling**, use the local report for development. The submission checker expects different case IDs in these categories. For **alignment (`msa`)**, `nbb check --core` evaluates all five installed ranked datasets locally; pass `--datasets balibase-rv11-rv12,balibase-rv20-rv50` when generating a report for the current two-case submission checker. Local validation alone cannot establish that the submission checker will accept the report.

For **homology (`mmseqs-1m-v2-1k`)**, the original-source rebuild uses the exact 1,000 released queries, but samples one million targets in public sequence-digest order instead of the private-salted reference sample. Treat local `mmseqs-1m-v2-1k` scores as approximate until an exact target membership list is published.

`nbb check --core` runs the development example and the available ranked datasets compatible with the tool. Use `nbb data verify` before checking a tool. Review `self_test.datasets` and `self_test.configuration_exclusions` in the descriptor afterward.

Only compare Quality against the leaderboard when all ranked IDs match. Use `nbb standings CATEGORY --top 1 --targets` without `--quality` to inspect the leader for an incomplete panel. A verified partial installation can still support development.
