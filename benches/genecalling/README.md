# Prokaryotic gene calling

Predict protein-coding genes on nucleotide sequences.

## Command and I/O

```text
genecaller/run.sh <genome.fna> <out.gff3> <threads>
```

- Input: genomic FASTA (translation table is not passed as an input; tools infer or choose the genetic code from the sequence).
- Output: 9-column GFF3 `CDS` features with input contig ID, 1-based inclusive coordinates including the stop codon, and strand (`+` or `-`).

## Tool directory

Include executable `run.sh`, optional offline `build.sh`, `tool.json`, and `NOTES.md` (<= 2 MiB pure source, <= 256 files; deterministic; no external bioinformatics binaries or pretrained weights):

```json
{
  "name": "Example",
  "version": "1.0.0",
  "execution_profiles": [{"device": "cpu", "sequence_type": "dna"}]
}
```

`NOTES.md` (<= 64 KiB UTF-8) requires nonempty `##` sections: `Algorithm`, `Workflow`, `References`, `Development results`, and `Limits`.

## Scoring

Scorer `score.py` computes exact CDS F1 averaged over items (matching contig, strand, start, and stop; partial 5' edge calls must reach the contig boundary in frame).
