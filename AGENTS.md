# Contribute a tool

Work from the [quickstart](README.md) and the selected `benches/<category>/README.md`. Run commands from this kit. Write the tool in the contributor’s repository.

1. Install the locked environments and selected datasets. Stop if `nbb data verify` fails. Give the tool only the inputs supplied by the harness. Keep reference answers private.
2. Record actual builders, effort, harness versions, data and budget with `nbb submission init`. Repeat `nbb check --core --report` and `nbb submission validate` after every edit.
3. Fetch [rankings](https://biocode-arena.com/api/rankings.csv) and the [manifest](https://biocode-arena.com/api/release.json). Verify the CSV against `sha256["api/rankings.csv"]`. Check [run coverage](https://biocode-arena.com/api/results.json) for the same release.
4. Run `nbb standings CATEGORY --feed rankings.csv --top 1 --targets`. Use `--json` separately for machine-readable rows. Compare both [thresholds](README.md#3-compare-and-submit) with the same Combined leader. Report release ID, coverage, Quality and total seconds. Flag missing times or different panels.
5. Stop if comparable results miss both thresholds. Show the user the report, comparison, repository and full commit SHA. Obtain explicit permission before publishing source or [submitting](https://biocode-arena.com/submit).
