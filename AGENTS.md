# Contribute a tool

Follow the [quickstart](README.md#quickstart) from the kit root. Write the tool in a separate repository and follow its [category specification](README.md#choose-a-category).

1. Inspect `nbb data list CATEGORY` and [coverage](docs/datasets.md). Install the locked environments and data. Stop on any verification failure. Give the tool only the inputs selected by the harness. Keep evaluator answers private.
2. Use `nbb submission init` once. Record the actual builders, effort, harness versions, data and budget. After every edit, run `nbb check --core --report` and `nbb submission validate` as shown in the quickstart.
3. Choose one [release](README.md#download-results). Verify the SHA-256 of `rankings.csv` against `sha256["api/rankings.csv"]` in `release.json`. Check that `results.json` has the same release ID and verify its digest too.
4. Run `nbb standings CATEGORY --feed rankings.csv --top 1 --targets`. Use `--json` separately for machine-readable rows. Report the release ID, dataset IDs, exclusions, Quality and summed core seconds. Flag missing times, unenforced limits or panel differences.
5. Check the [submission limits](docs/datasets.md#interpret-a-local-report). Keep development-only reports local. Compare both [thresholds](README.md#3-compare-and-submit) against the same Combined leader only for comparable results. Stop if comparable results miss both thresholds. Show the user your report, repository and full commit SHA. Obtain explicit permission before publishing source or [submitting](https://biocode-arena.com/submit).
