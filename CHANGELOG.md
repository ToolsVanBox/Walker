# Changelog

## 3.0.0 (2026-12-01) - the corrected Walker 2.x

Walker 2.2.0 with its bugs fixed and its linked-read test corrected; same inputs and outputs. The extended method
developed on the way (noise model, gHet QC, pooling, learned artefact model, classes, burden, QC report) moved to
Dioscuri, a separate tool.

### Bugs fixed
- Likelihood underflow (many consistent trans reads gave WS 0).
- Bin boundaries: SNVs at position k x 10^7 + 1 missing, multi-base REF alleles across a boundary written twice; every
  input record is now written exactly once (checked).
- Indel classification: reads with the gHet ALT allele but without the indel counted as "other" (chained comparisons
  that never matched); any indel length counted as ALT.
- File handles shared across forked worker processes.
- Reads with the variant at query position 0 skipped; possible hang of the process loop.
- Reads counted twice: gHets fetched for the read's and the mate's span without de-duplication; overlapping mates
  counted as two reads.
- Mates never used (observations from the mate skipped; confirmed unintended).

### Model corrected
- Only the haplotype carrying the candidate is evidence (2.2.0 counted the other haplotype's REF reads as support).
- Fragment counts instead of summed base qualities; symmetric error model; only informative gHets in the mean.
- Read filters: MAPQ >= 20, BQ >= 20, proper pairs, primary alignments (2.2.0 behaviour available as options).
- ε estimated per cell from gHet pairs (fallback 0.001).
- PTATO thresholds for the new WS scale: supported WS >= 10, contradicted WS < 1 (2.2.0: 1000 / 1).
- `--legacy-scoring` reproduces the 2.2.0 score for comparisons.
