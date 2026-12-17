# Walker 3.0.0 - the corrected Walker 2.x

Linked-read evidence for somatic variants in single-cell (PTA) whole-genome sequencing: each somatic candidate is
phased with nearby germline heterozygous SNVs (gHets) through the reads and read pairs that cover both, as in LiRA
(Bohrson et al., *Nat Genet* 2019). Used by PTATO v1 to set each cell's PTAprob cutoff from the Walker score (WS).

**Walker 3.0.0 is Walker 2.2.0 with its bugs fixed and its linked-read test corrected - nothing more.** Same inputs,
same outputs (VCF FORMAT `WS` per cell), so it can replace 2.2.0 in old PTATO runs (for example to see how much the
PASS sets change). The extended method developed from it - noise model, gHet QC, haplotype-block pooling, learned
artefact model with purity, per-cell classes with an expected false discovery rate, copy-number table, burden, QC
report - is **Dioscuri** (DIscovery Of Somatic Changes Using Read-linked Inference), a separate tool.

## What was corrected

Bugs (all fixed): likelihood underflow (many consistent reads gave WS 0); bin boundaries (records missing or written
twice); indel classification (discordant reads counted as "other"); file handles shared across processes; reads at
query position 0; reads counted twice (gHets fetched for the read and the mate span); mates never used.

Model: only the haplotype that carries the candidate is evidence (2.2.0 counted the other haplotype's REF reads as
support, so WS followed depth and allelic imbalance); fragment counts instead of summed base qualities; symmetric
error model; only informative gHets in the mean; MAPQ / base-quality filters, proper pairs, primary alignments.

The full tables (with evidence from the PQD6 test cells) are in Dioscuri's `docs/CHANGES.md`.

## Method

Per gHet, the fragments are split by haplotype (the gHet allele). On the haplotype with the candidate's ALT reads, a
true mutation shows ALT on every fragment (REF only at the background rate ε), an artefact on half of them
(`--artefact-fraction` 0.5); the other haplotype shows REF either way and carries no evidence.
WS = -10 log10 P(artefact | data) with equal priors, per informative gHet; the candidate's WS is the mean over its
informative gHets. ε is estimated per cell from pairs of gHets linked by the same fragments (the minor allele
combination rate; pairs with one haplotype only or > 30% discordance excluded), with `--epsilon-fixed` as fallback.
About 5 ALT fragments without REF give WS ≈ 15; REF fragments on the mutated haplotype pull WS towards 0.

**Thresholds for PTATO** (this WS is on a different scale from 2.2.0's): supported WS >= 10, contradicted WS < 1.

## Usage

```
python walker.py -g germline.vcf.gz -s somatic.vcf.gz -b cell.bam -o CELL -t 8 -f vcf -f txt --ghet-sample NORMAL
```

| Option | Default | |
|---|---|---|
| `--ghet-sample` | the cell | sample whose genotype defines the gHets (PTATO: the normal) |
| `--min-mapq` / `--min-bq` | 20 / 20 | read and base filters (2.2.0: 0 / 0) |
| `--max-insert` | 1000 | window for mates and gHets (bp) |
| `--no-mate-linkage`, `--include-improper-pairs` | off | 2.2.0 read handling |
| `--epsilon` | `auto` | per-cell estimate or a fixed number |
| `--epsilon-fixed` | 0.001 | fallback; also `WS_fixed_epsilon` |
| `--artefact-fraction` | 0.5 | φ of the artefact model |
| `--legacy-scoring` | off | the 2.2.0 score (numerically stable), for comparisons |

Outputs: `<prefix>.walker.vcf` (FORMAT `WS`, `WSN`, `WSF`, `WSD`; header `##walkerVersion`, `##walkerEpsilon`),
`.walker.bed`, `.walker.txt` (per candidate: WS, counts, per-gHet `pos:Ra,Rr,Aa,Ar,o:score`), `.walker.pairs.txt`
and `.walker.qc.tsv` (ε and the WS classes per cell).

## Tests

```
python3 -m unittest discover -s tests -v
```

Synthetic fixtures (needs samtools, bgzip, tabix): scoring symmetry and scale, the other haplotype carries no
evidence, monotonic in ALT, no underflow, bin boundaries, mate-only linkage, overlapping mates, supplementary reads,
indels, MAPQ-0 reads, ε estimate, identical output with 1 and n threads; with PyVCF3 installed, `--legacy-scoring`
with the 2.x read handling reproduces Walker 2.2.0 where 2.2.0 had no bug.
