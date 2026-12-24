# Benchmark datasets

[Back to the quickstart](../README.md#quickstart) · [Category specifications](../README.md#choose-a-category)

The public kit installs **70 of 70 ranked datasets** across all nine categories (69 exact reference reproductions plus `homology/mmseqs-1m-v2-1k`, whose public target sample approximates the private-salted official sample). Datasets come either from pinned original upstream sources or from commit-pinned reference files hosted on [DOEJGI/biocode-arena-reference](https://huggingface.co/datasets/DOEJGI/biocode-arena-reference) (downloaded directly over HTTPS with `curl` and verified by SHA-256; no Hugging Face client or account is required). Download [leaderboard results](../README.md#download-results) separately to compare scores.

## Check coverage before installing

```bash
pixi run --locked python -m nbb data list
pixi run --locked python -m nbb data list msa
```

The second command prints the local development fixture, available ranked IDs, and pinned data sources for one category.

| Category | Coverage and download |
| --- | --- |
| `assembly` | **9/9** · Upstream + HF · 140.2 GB |
| `binning` | **12/12** · Hugging Face · 41.2 GB |
| `genecalling` | **6/6** · Upstream + HF · 104.0 MB |
| `homology` | **6/6** · Upstream + HF · 5.6 GB |
| `msa` | **6/6** · Upstream + HF · 32.5 MB |
| `orthologs` | **6/6** · Original sources · 1.3 GB |
| `phylo` | **9/9** · Upstream + HF · 130.6 MB |
| `readmapping` | **7/7** · Original sources · 876.2 MB |
| `variantcalling` | **9/9** · Original sources · 24.0 GB |

Transfer sizes deduplicate shared reference and BAM files across datasets (using SHA-256 hardlinks inside each category root) and exclude Pixi environments, unpacked files and temporary space. On a filesystem that supports hardlinks, allow roughly:

- `msa`: 300 MB
- `phylo`: 600 MB
- `genecalling`: 1 GB
- `orthologs`: 5 GB
- `homology`: 35 GB (peaks near 29 GB during database shuffling)
- `readmapping`: 25 GB
- `variantcalling`: 50 GB (prepared references are copied rather than hardlinked)
- `binning`: 45 GB (about 100 GB without hardlinks)
- `assembly`: 170 GB (about 310 GB without hardlinks; includes 16.8 GB of EBI reads, 123.4 GB of Hugging Face reads and references, and ~9 GB of scorer index cache)

`readmapping`, `variantcalling` and `assembly` installation can take hours: `assembly` and `variantcalling` transfer tens of gigabytes, while `readmapping` downloads 876 MB in minutes and then runs roughly 3.5 hours of local read simulation. Whole-file downloads resume automatically on retry; completed files are always reused, and interrupted `variantcalling` remote BAM slices restart their individual slice. If a long upstream transfer exits after repeated stalls (for example, on EBI), keep the `.part` files under `data/<category>/raw/downloads/` and rerun the same `nbb data install` command to resume from the saved bytes.

## Install one or more categories

Run these commands from the kit root. Replace the category names in all three commands to change the selection. For variant calling, add `-e variantcalling-happy` to `pixi install`. For `binning`, `nbb data install` uses the `default` environment; install `-e binning-cpu` on CPU-only hosts (or `-e binning` on CUDA 12 GPUs) to run `nbb doctor` and `nbb check`.

```bash
pixi install --locked -e default -e agent-cpu -e msa -e orthologs
pixi run --locked python -m nbb data install msa orthologs --output data
pixi run --locked python -m nbb data verify msa orthologs --output data
```

Each category has its own directory under `data/`. For example, `data/msa/processed/msa/` contains the alignment inputs and `data/msa/private/msa/` holds the evaluator references. Give the tool only the inputs selected by the harness. Keep the entire `private/` directory and `raw/` cache out of the tool's reach. If upgrading from an older prepared-archive install, pass a fresh `--output` directory or remove the old category directory first.

Set `NBB_DATA` to the category root before running `doctor` or `check`. Set `NBB_AGENT_ENV` as shown in the [quickstart](../README.md#1-install-and-verify-the-data).

```bash
export NBB_DATA="$PWD/data/msa"
pixi run --locked python -m nbb doctor msa
```

## Interpret a local report

`nbb check --core --report` evaluates the development fixture and every ranked dataset compatible with the tool's declared `execution_profiles`.

- **`binning` (`12/12`) and `orthologs` (`6/6`):** `nbb check --core --report` matches the current submission checker directly.
- **`assembly`, `homology`, `msa` and `phylo`:** `nbb check --core --report` evaluates the full ranked panel locally (`Local report only` warning). To generate a report matching the current submission checker's public subset, combine `--core --datasets ... --report`:
  - `assembly`: `--datasets easy-short,easy-long`
  - `homology`: `--datasets scope40-v2-heldout,mmseqs-1m-v2-1k,mmseqs-sub-v2-1k,mmseqs-full-v2-1k`
  - `msa`: `--datasets balibase-rv11-rv12,balibase-rv20-rv50`
  - `phylo`: `--datasets sate-1000M1,ft2-aa1250`
- **`genecalling`, `readmapping` and `variantcalling`:** Use the full local panel (`6/6`, `7/7`, `9/9`) for development and local scoring; the current submission checker expects different validation fixtures (`startlink-k12`, `blend-yeast-ont` and `deepvariant-hg001-quickstart`, respectively; `Local report only`).

For **MSA (`dev/mini`)**, the eight verification families (`BB11001`–`BB11008`) also appear in `balibase-rv11-rv12`; use `dev/mini` for I/O checks only, not parameter tuning. Full `msa` `nbb check --core` runs 2,729 sandboxes and typically takes ~20–25 minutes even for a fast tool.

For **homology (`mmseqs-1m-v2-1k`)**, the original-source rebuild uses the exact 1,000 released queries, but samples one million targets in public sequence-digest order instead of the private-salted reference sample. Treat local `mmseqs-1m-v2-1k` and overall homology Quality scores as approximate until an exact target membership list is published. Scoring `mmseqs-full-v2-1k` can take ~10 minutes and peak near 41 GiB of RAM.

For **orthologs (`16c-128g`)** and **assembly (`synthetic-500-*` and `synthetic-1000-*`, 256 GiB to 480 GiB)**, official evaluation uses large CPU memory classes. On hosts with less memory or without systemd cgroup v2 delegation, add `--unenforced` to `nbb check` for local testing.

Use `nbb data verify` before checking a tool, and review `self_test.datasets` and `self_test.configuration_exclusions` in `biocode-arena.json` afterward. Local validation alone cannot establish official admission; the official run on the reference host determines leaderboard eligibility.
