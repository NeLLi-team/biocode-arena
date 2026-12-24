# Protein homology search

Search protein queries against a protein database and report ranked hits.

## Command and I/O

```text
search/run.sh <queries.faa> <db.faa> <out.tsv> <threads>
```

- Input: query and database protein FASTA files.
- Output: nonempty file with 4 tab-separated columns (`query_id`, `target_id`, `evalue`, `bitscore`) grouped contiguously by query, sorted by ascending finite nonnegative E-value then descending finite bit score, up to 4,000 unique nonself hits per query.

## Tool directory

Include executable `run.sh`, optional offline `build.sh`, `tool.json`, and `NOTES.md` (<= 2 MiB pure source, <= 256 files; deterministic; no external bioinformatics binaries or pretrained weights):

```json
{
  "name": "Example",
  "version": "1.0.0",
  "execution_profiles": [{"device": "cpu", "sequence_type": "protein"}]
}
```

`NOTES.md` (<= 64 KiB UTF-8) requires nonempty `##` sections: `Algorithm`, `Workflow`, `References`, `Development results`, and `Limits`.

## Scoring

Scorer `score.py` computes mean family AUC1 (fraction of same-family targets ranked before the first false positive, skipping self and same-accession hits). Timing includes index construction.

For `mmseqs-1m-v2-1k`, the public original-source recipe reproduces the exact 1,000 released queries but samples one million targets in public sequence-digest order rather than the private-salted reference sample. Local scores on `mmseqs-1m-v2-1k` therefore approximate the official reference panel.
