# Benchmark datasets

[Back to the quickstart](../README.md#quickstart) · [Category specifications](../README.md#choose-a-category)

The public kit installs **70 of 70 ranked datasets** across all nine categories (69 exact reference reproductions plus `homology/mmseqs-1m-v2-1k`, whose public target sample approximates the private-salted official sample). Datasets come either from pinned original upstream sources or from commit-pinned reference files hosted on [DOEJGI/biocode-arena-reference](https://huggingface.co/datasets/DOEJGI/biocode-arena-reference) (downloaded directly over HTTPS with `curl` and verified by SHA-256; no Hugging Face client or account is required). Download [leaderboard results](../README.md#download-results) separately to compare scores.

## Check coverage before installing

```bash
pixi run --locked python -m nbb data list
pixi run --locked python -m nbb data list msa
```

The second command prints the local development fixture, available ranked IDs, and pinned data sources for one category.

## Plan the install

The nine categories transfer **213.3 GB** of source files, counting shared files once per category. At a sustained 100 Mbit/s, the bytes alone take about **4 h 44 min**. At 1 Gbit/s they take **28 min**. These are ideal times. Requests to many servers, retries, decompression and local preparation add time.

The transfer column assumes 100 Mbit/s throughout. Divide by ten for 1 Gbit/s. The last column includes the actual transfer on a different, faster network. Use the two columns separately.

| Category | Coverage and download | Transfer at 100 Mbit/s | Disk to allow | Install and verify |
| --- | --- | ---: | ---: | ---: |
| `assembly` | **9/9** · Upstream + HF · 140.2 GB | 3 h 07 min | 170 GB | ~6–7 h |
| `binning` | **12/12** · Hugging Face · 41.2 GB | 55 min | 45 GB | ~9–12 min |
| `genecalling` | **6/6** · Upstream + HF · 104.0 MB | 8 s | 1 GB | ~1–2 min |
| `homology` | **6/6** · Upstream + HF · 5.6 GB | 7 min 25 s | 35 GB | ~40–70 min |
| `msa` | **6/6** · Upstream + HF · 32.5 MB | 3 s | 300 MB | ~2–3 min |
| `orthologs` | **6/6** · Original sources · 1.3 GB | 1 min 41 s | 5 GB | ~15–25 min |
| `phylo` | **9/9** · Upstream + HF · 130.6 MB | 10 s | 600 MB | ~1 min |
| `readmapping` | **7/7** · Original sources · 876.2 MB | 1 min 10 s | 25 GB | ~5.5–7 h |
| `variantcalling` | **9/9** · Original sources · 24.0 GB | 32 min | 50 GB | ~1 h–1 h 45 min |

Allow **about 14–18 hours** if installing one category at a time. This estimate adds the per-category times from clean Linux installs on shared storage. It includes downloading, preparing the datasets and checking the results. Pixi installation and queue time are extra. The assembly estimate includes retries on the 16.8 GB of reads from EBI. Read mapping spends most of its time simulating reads after the download finishes.

A full install used **253 GB** for downloaded and prepared data. The 12 CPU environments and their package cache used about **12 GB** more with hardlinks. Start with **400 GB free** for data, temporary files and CPU environments on a filesystem with hardlinks. Without hardlinks allow **600 GB** (about 310 GB for assembly and 100 GB for binning). Leave extra space for your tool's work files. GB and MB are decimal. RAM figures below use GiB.

## Install one or more categories

Run commands from the kit root. For a small first test, use just `msa` or follow the [ortholog quickstart](../README.md#quickstart). Replace the names in all three commands to change the selection.

```bash
pixi install --locked -e default -e agent-cpu -e msa -e orthologs
pixi run --locked python -m nbb data install msa orthologs
pixi run --locked python -m nbb data verify msa orthologs
```

For `variantcalling`, install both `-e variantcalling` and `-e variantcalling-happy`. For `binning`, use `-e binning-cpu` on CPU hosts or `-e binning` on CUDA 12 hosts. The data installer uses the default environment for binning.

## Install all nine categories

On a cluster, use a compute node for preparation. Allow **16 CPUs and 32 GiB of RAM** for the sequential install. Read mapping uses eight threads and variant calling can use 15. The homology and read mapping rebuilds each peaked near 20 GiB in separate runs. Installing all 12 locked environments from an empty package cache took about five minutes on a fast connection. See the separate [run requirements](#plan-a-benchmark-run) before starting a tool.

```bash
pixi install --locked -e default -e agent-cpu -e assembly -e binning-cpu \
  -e genecalling -e homology -e msa -e orthologs -e phylo \
  -e readmapping -e variantcalling -e variantcalling-happy
pixi run --locked python -m nbb data list
pixi run --locked python -m nbb data install all
pixi run --locked python -m nbb data verify all
pixi run --locked python -m nbb doctor
```

Expect nine verification lines covering 70 ranked datasets. Each command reports elapsed time per category and a total for the selected categories. With eight categories already installed, `data install all` took **11 min 35 s** to check the existing files and install the missing phylogeny panel. A separate `data verify all` took **5 min 26 s** on the same storage.

Each category has its own directory under `data/`. For example, `data/msa/processed/msa/` holds alignment inputs and `data/msa/private/msa/` holds the evaluator references. Give the tool only the inputs selected by the harness. Keep `private/` and the `raw/` cache out of its reach.

## Setup checks and recovery

- **Missing development data.** Even a check without `--core` needs the category's data. For example, run `pixi run --locked python -m nbb data install orthologs` before testing the ortholog fixture. If the data already exist, check the path in the error message against the [storage settings](#custom-storage).
- **Slow download.** One 14.8 GB assembly file from EBI needed 47 retries in one clean install and 167 in another. The retry messages show saved bytes and expected bytes. If the saved count keeps increasing, let the transfer continue. Each increase resets the stall counter.
- **Interrupted download.** If the installer stops, keep the `.part` files and repeat the same command. It checks completed categories and reuses matching builds. It resumes whole-file downloads and checks their SHA-256 digests. An interrupted remote BAM slice for variant calling restarts that slice. An unfinished category can repeat preparation. Once installation completes, run `data verify` again. Stop if verification fails.
- **Upstream outage.** The installer retries temporary errors such as HTTP 504. If a host keeps timing out, install other categories by name and retry later. HTTP 404 stops the download immediately. Check the source URL in the error message and the pinned version before retrying.
- **Checksum mismatch.** Preserve the old directory for inspection. A prepared file can share its contents with the download cache through a hardlink. Use a fresh `--output` directory to reinstall and verify just the affected category. Point `NBB_DATA` at the new category directory before running checks.
- **Wrong environment or sandbox.** Clear stale `NBB_AGENT_ENV`, `NBB_BWRAP` and `NBB_DATA` overrides. If an install stopped halfway, repeat the locked Pixi install command. The kit checks for the environment's Python executable and tries Pixi's Bubblewrap if the system copy fails its sandbox probe. If both fail, check that your host permits user namespaces.
- **No systemd user session, memory delegation or enough CPUs.** `doctor` checks the CPU count for the requested ranked panel. Run `pixi run --locked python -m nbb doctor msa --unenforced` to check local prerequisites for MSA. Add the same flag to `nbb check` only for local testing. The sandbox still applies. The kit cannot guarantee the official resource limits in this mode.
- **CPU selection.** Leave `NBB_CORES` unset to use the CPUs assigned by your scheduler. An explicit CPU list such as `2,4-6` must stay within that allocation. On Slurm the kit serializes timed phases within each job. Elsewhere it serializes them per user on each host.
- **Baseline comparisons.** The separate `nbb baseline` command requires enforced resource limits. It checks that the host can apply the selected class before running the tool. If that check fails, run `nbb doctor CATEGORY` on a host with a delegated systemd user session. Use `nbb check --unenforced` for local tests of your own tool.

### Custom storage

Pass the same `--output /scratch/arena` to install and verify. For a single category, set `export NBB_DATA=/scratch/arena/msa` before `doctor msa` and `check msa`. Unset it when changing categories. Start in a fresh directory when moving from a prepared archive.

To use several roots, set `NBB_DATA_CONFIG` to a TOML file like this before installing, verifying and running checks. Add one section per category. The installer resolves all selected paths before starting the first download.

```toml
schema_version = 1

[benchmarks.msa]
data_root = "/scratch/arena/msa"

[benchmarks.orthologs]
data_root = "/scratch/arena/orthologs"
```

## Plan a benchmark run

Use the category's Pixi environment for `nbb check`, with `-e binning-cpu` for CPU binning. Start with a development run, then add `--core` for the ranked panel. Both `--core` and `--datasets` use each ranked dataset's CPU class by default. Replace the path with your tool directory.

```bash
pixi run --locked -e msa python -m nbb check msa ~/my-tool/msa
pixi run --locked -e msa python -m nbb check msa ~/my-tool/msa --core
```

The middle half of successful software runs gives a rough time range for **one tool on one full ranked panel**. Published times sum the seconds spent running the tool on each ranked dataset. Add time for building, the development run, sandbox startup and scoring. The final column gives a sense of that extra work from local `--core` checks with lightweight test tools. It includes the development fixture. Actual scoring can take longer with large outputs.

| Category | CPUs | RAM limit (GiB) | Median tool time | Middle half | Local check with test tool |
| --- | ---: | ---: | ---: | ---: | ---: |
| `assembly` | 16 | 64, 256, 384, 480 | 6 h | 2.2–11.6 h | ~13 min |
| `binning` | 8 | 64, 96 | 4 min | 2–16 min | ~2 min |
| `genecalling` | 8 | 64 | 2 min | 0.4–8 min | ~1 min |
| `homology` | 8 | 32, 64, 128 | 115 min | 37–240 min | ~6 min |
| `msa` | 8 | 64 | 59 min | 31–132 min | ~37 min |
| `orthologs` | 16 | 128 | 8 min | 3–14 min | <1 min |
| `phylo` | 8 | 64 | 47 min | 30–162 min | ~1 min |
| `readmapping` | 8 | 64 | 13 min | 7–20 min | ~12 min |
| `variantcalling` | 8 | 64 | 7 min | 3–23 min | ~3 min |

CPU and RAM columns show the [official CPU resource classes](../config/policy.yaml). These are per-dataset limits. A tool may use much less. To accommodate the full assembly panel at its limits, plan for up to 480 GiB plus space for the scorer. The nine medians sum to **about 10 h 15 min of tool time** for one tool per category. The nine lightweight local checks took about **1 h 15 min** in total. Allow extra time for builds and scoring larger outputs.

To reproduce the time estimates, use `rankings.csv` from [standings-5a91bdce68e5](https://github.com/NeLLi-team/biocode-arena/releases/tag/standings-5a91bdce68e5). Within each category select ranked `software` rows with `resource_tier=1` and `datasets_succeeded = timed_datasets = core_total`. Take the median and inclusive 25th and 75th percentiles of `run_time_s`. This gives 240 entries across CPU and GPU profiles, 11–38 per category. Excluding failures, timeouts and incomplete runs favors faster tools. Hardware and tool choice affect results.

## Interpret a local report

`nbb check --core --report` evaluates the development fixture and every ranked dataset compatible with the tool's declared `execution_profiles`.

- **`binning` (`12/12`) and `orthologs` (`6/6`):** `nbb check --core --report` matches the current submission checker directly.
- **`assembly`, `homology`, `msa` and `phylo`:** `nbb check --core --report` evaluates the full ranked panel locally (`Local report only` warning). To generate a report matching the current submission checker's public subset, combine `--core --datasets ... --report`:
  - `assembly`: `--datasets easy-short,easy-long`
  - `homology`: `--datasets scope40-v2-heldout,mmseqs-1m-v2-1k,mmseqs-sub-v2-1k,mmseqs-full-v2-1k`
  - `msa`: `--datasets balibase-rv11-rv12,balibase-rv20-rv50`
  - `phylo`: `--datasets sate-1000M1,ft2-aa1250`
- **`genecalling`, `readmapping` and `variantcalling`:** Use the full local panel (`6/6`, `7/7`, `9/9`) for development and local scoring; the current submission checker expects different validation fixtures (`startlink-k12`, `blend-yeast-ont` and `deepvariant-hg001-quickstart`, respectively; `Local report only`).

For **MSA (`dev/mini`)**, the eight verification families (`BB11001`–`BB11008`) also appear in `balibase-rv11-rv12`. Use `dev/mini` only for I/O checks. A full `nbb check msa ... --core` starts 2,729 sandboxes. Allow 20–40 minutes even for a fast tool.

For **homology (`mmseqs-1m-v2-1k`)**, the original-source rebuild uses the exact 1,000 released queries and samples one million targets in public sequence-digest order. The official sample uses a private salt. Treat local `mmseqs-1m-v2-1k` and overall homology Quality scores as approximate until an exact target membership list is published. The full local check peaked near 12 GiB with a tiny test output. Allow more RAM for larger hit lists.

For **orthologs (`16c-128g`)** and **assembly (`synthetic-500-*` and `synthetic-1000-*`, 256 GiB to 480 GiB)**, official evaluation uses large CPU memory classes. On hosts with less memory or without systemd cgroup v2 delegation, add `--unenforced` to `nbb check` for local testing.

Use `nbb data verify` before checking a tool, and review `self_test.datasets` and `self_test.configuration_exclusions` in `biocode-arena.json` afterward. Local validation alone cannot establish official admission; the official run on the reference host determines leaderboard eligibility.
