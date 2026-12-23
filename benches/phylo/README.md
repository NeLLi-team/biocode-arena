# Phylogenetic inference

Infer an unrooted phylogenetic tree from a DNA or protein alignment.

## Command and I/O

```text
treebuild/run.sh <msa.fasta> <out.nwk> <threads>
```

- Input: aligned FASTA (plus optional adjacent `loci.tsv` with `locus`, `start`, `end` 1-based inclusive coordinates).
- Output: one unrooted Newick tree containing every case-sensitive taxon name once (polytomies allowed).

## Tool directory

Include executable `run.sh`, optional offline `build.sh`, `tool.json`, and `NOTES.md` (<= 2 MiB pure source, <= 256 files; deterministic; no external bioinformatics binaries or pretrained weights):

```json
{
  "name": "Example",
  "version": "1.0.0",
  "execution_profiles": [
    {"device": "cpu", "sequence_type": "dna"},
    {"device": "cpu", "sequence_type": "protein"}
  ]
}
```

Keep only profiles your tool supports. `NOTES.md` (<= 64 KiB UTF-8) requires nonempty `##` sections: `Algorithm`, `Workflow`, `References`, `Development results`, and `Limits`.

## Scoring

Scorer `score.py` evaluates unrooted split recall, split recall plus focal quartet recovery, or Robinson-Foulds agreement plus group recovery depending on the dataset definition in `bench.toml`.
