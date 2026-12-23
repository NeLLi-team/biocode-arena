# Prepare an official BioCode Arena entry

1. Follow [README.md](README.md) and the category README. Work in the
   submitter's tool repository. Run harness commands from this checkout.
2. Install the locked environments. Run `nbb data list`, then download and
   install the selected category with `nbb data install` and run
   `nbb data verify`. Stop if verification fails. Give the tool only the
   inputs the harness provides. Keep evaluator references private.
3. Record the actual builders, effort, harness versions and data use with
   `nbb submission init`. Run the full `nbb check --core --report` and
   `nbb submission validate`. Repeat both after any tool edit.
4. Run `nbb standings CATEGORY --top 1 --targets`. Compare with that one
   Combined leader. At its wall time or less, beat its Quality and reach
   at least `min(100, 1.05 × Q)`, where Q is the leader's Quality.
   Or retain at least 90% of Q in half the time or less. Report any
   panel mismatch or missing time. Stop if comparable measurements
   miss both thresholds.
   Only the official run can confirm eligibility.
5. Show the user the report, comparison, repository and exact commit.
   Get explicit permission before publishing source or submitting the
   entry at [the submission form](https://biocode-arena.newlineages.com/submit).
