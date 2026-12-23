# Metagenome assembly

Assemble metagenomic sequencing reads into contigs.

## Command and I/O

```text
assemble/run.sh <manifest.tsv> <out.fa> <threads>
```

- Input: tab-separated manifest (`sample`, `tech`, `files`) with comma-separated FASTQ paths relative to the manifest (optionally gzip-compressed). Illumina pairs list `R1,R2`; `ont` and `hifi` list one file.
- Output: assembled contigs in FASTA format (`>= 500 bp` enter scoring).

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

Scorer `score.py` evaluates reference coverage, gross chain breaks per Mbp, duplication, and length-weighted chain contiguity via sparse minimap2 placements.
