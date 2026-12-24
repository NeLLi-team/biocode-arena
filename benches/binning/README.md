# Metagenome binning

Group metagenomic contigs into genome bins.

## Command and I/O

```text
binner/run.sh <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>
```

- Input: contig FASTA, depth table (`contigName`, `contigLen`, `totalAvgDepth`, then per-sample mean and variance), and a BAM manifest listing one BAM path per line relative to the manifest (or `-` when absent).
- Output: headerless tab-separated `contig_id<TAB>bin_id` rows (for example `contig_0001\tbin_1`); contigs may stay unassigned, and at least one assigned contig must overlap an eligible truth genome.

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

Scorer `score.py` computes GradeBins quality: sum of `max(0, C - 5K)^2` over predicted bins divided by the number of eligible sources, where `C` is bin completeness and `K` is bin contamination.
