# Multiple sequence alignment

Align a family of protein sequences.

## Command and I/O

```text
align/run.sh <in.fasta> <out.afa> <threads>
```

- Input: unaligned protein FASTA.
- Output: aligned FASTA containing every input sequence name once, equal row lengths, and identical ungapped residues ignoring case.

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

Scorer `score.py` computes mean total-column score (TC) across reference core columns (and reports sum-of-pairs score SP).
