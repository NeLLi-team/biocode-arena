# Read mapping

Map sequencing reads to a nucleotide reference.

## Command and I/O

```text
mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
```

- Input: reference FASTA and tab-separated manifest (`sample`, `tech`, `files`) with FASTQ paths relative to the manifest (optionally gzip-compressed; Illumina pairs list `R1,R2`, while `ont` and `hifi` list one file).
- Output: plain SAM with valid 1-based coordinates, CIGAR operations matching `SEQ`, and mate flags for paired reads. The scorer uses the first primary alignment per read.

## Tool directory

Include executable `run.sh`, optional offline `build.sh`, `tool.json`, and `NOTES.md` (<= 2 MiB pure source, <= 256 files; deterministic; no external bioinformatics binaries or pretrained weights):

```json
{
  "name": "Example",
  "version": "1.0.0",
  "execution_profiles": [
    {"device": "cpu", "sequence_type": "dna", "read_technologies": ["illumina"]},
    {"device": "cpu", "sequence_type": "dna", "read_technologies": ["ont"]},
    {"device": "cpu", "sequence_type": "dna", "read_technologies": ["hifi"]}
  ]
}
```

Keep only profiles your tool supports. `NOTES.md` (<= 64 KiB UTF-8) requires nonempty `##` sections: `Algorithm`, `Workflow`, `References`, `Development results`, and `Limits`.

## Scoring

Scorer `score.py` computes all-placement F1 (correct contig and strand, reference span IoU >= 0.5, at least half of the query aligned, and at least 25 aligned bases for paired-end reads). Timing includes index construction.
