# Germline variant calling

Call small diploid variants from aligned reads and a nucleotide reference.

## Command and I/O

```text
variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
```

- Input: indexed BAM and indexed reference FASTA. Read-group `PL` selects the platform (`PACBIO` = HiFi, `ONT` = Oxford Nanopore, omitted = Illumina).
- Output: plain VCF 4.2 with one sample, nondecreasing positions on the supplied contig, valid `REF`/`ALT`, and diploid `GT` first in `FORMAT`. Only `PASS` and `.` `FILTER` records enter scoring.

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

Scorer `score.py` runs haplotype-aware variant comparison (`hap.py` / RTG Tools) inside confident regions and averages SNP F1 and INDEL F1.
