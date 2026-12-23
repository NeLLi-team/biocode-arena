# Ortholog inference

Assign proteins across proteomes to orthogroups.

## Command and I/O

```text
orthologs/run.sh <proteomes.tar> <out.tsv> <threads>
```

- Input: flat uncompressed `.tar` archive of `.faa` proteome files with globally unique protein IDs (no species tree).
- Output: headerless tab-separated `group_id<TAB>protein_id` covering every protein once, with a unique group ID per singleton and no whitespace inside IDs.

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

Scorer `score.py` computes weighted orthologous pair F1, dividing each reference family's pair counts by `n - 1` before pooling precision and recall.
