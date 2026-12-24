# Germline variant calling

Call small diploid variants from aligned reads and a nucleotide reference.

## Command and I/O

```text
variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
```

- Input: indexed BAM and indexed reference FASTA. Read-group `PL` selects the platform (`PACBIO` = HiFi, `ONT` = Oxford Nanopore, `ILLUMINA` or omitted = Illumina).
- Output: plain VCF 4.2 with one sample, at least one variant record (header-only VCFs fail with `no variant records`), nondecreasing positions on the supplied contig, valid `REF`/`ALT`, and diploid `GT` first in `FORMAT`. Only `PASS` and `.` `FILTER` records enter scoring.

Minimal valid output example:

```text
##fileformat=VCFv4.2
##contig=<ID=chr20>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
chr20	10001	.	A	G	30	PASS	.	GT	0/1
```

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
