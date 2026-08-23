# Research architecture for DMD exon-skipping targetability

## Model naming (fixed)

An earlier version of this document used "Model 2" for two different things: the
structural/domain-constrained theoretical model in section 0.2, and patient reach
in section 1. The layers are now numbered once and permanently:

| Layer | What it adds |
|---|---|
| M0 | unconstrained modulo-3 arithmetic (null model) |
| M1 | local splice topology — skip must border the deletion |
| M2 | essential-domain preservation (exclusion filter, both sides) |
| M3 | patient reach (frequency weighting) |
| M4 | structural viability of the restored product |
| M5 | therapeutic tractability |

The ClinVar work below is a **failed proxy experiment for M3**, not an
implementation of M2.

Companion to `README.md`. Specifies datasets, definitions, equations, validation
tests, figures, and novelty boundaries for the remaining layers. Every number
asserted here was computed in this workspace, not quoted from review.

---

## 0. Corrections to the incoming plan

Three items from external review needed adjustment before building on them.

**0.1 My own ranking function was wrong, and every rank in earlier versions of
this document was understated.** I wrote `competition_rank()` but implemented
DENSE ranking: it indexed into the sorted list of distinct values, which does not
skip positions after a tie. For values 53, 52, 52, 51, 51 dense gives 1, 2, 2, 3,
3 where competition gives 1, 2, 2, 4, 4. External review caught this. Corrected
competition ranks (`1 + count of exons scoring strictly higher`):

| Exon | M0 | M1 | M2 |
|---|---|---|---|
| 51 | 38 / 39 | 7 / 39 | 4 / 28 |
| 53 | 34 / 39 | 7 / 39 | 4 / 28 |
| 44 | 31 / 39 | 11 / 39 | 7 / 28 |
| 45 | 39 / 39 | 22 / 39 | 14 / 28 |

The ablation conclusion is unchanged and in fact stronger — exon 45 starts dead
last at 39/39 and the movement is larger — but every number in earlier drafts was
wrong. `dense_rank()` is retained in the code so the two can be compared
explicitly, and the correction is verified against the exon-51 literature benchmark.

**0.1b Historical provenance of the intermediate numbers.** An intermediate
implementation of this analysis reported exon 51 -> 5, 53 -> 5, 44 -> 6, 45 -> 13.
Those were dense ranks produced by the bug in 0.1, not competition ranks, and
they are superseded by the table above. External review had independently
reported 7, 8, 11, 23 using ordinal ranking with ties broken arbitrarily. All
three conventions operate on identical rescue counts; only competition ranking is
used in this document, because exons 51 and 53 rescue exactly the same number of
deletions (49) and any convention that separates them asserts an ordering the
data does not contain. M1 has 39 rankable exons and 19 distinct count values, so
ties are the norm and must be reported as such.

An earlier draft of this section said "604 of 1,164 (52%)". That was the count under
endpoint domain assignment, before the full-span rule was adopted in 0.4; the span
rule additionally excludes exons 8 and 69 and therefore removes 622 rather than 604.
The number was not updated when the implementation changed.

**0.1c The exon-51 benchmark is attributed to the literature, not the FDA.** Earlier
drafts called the seven-genotype set an "FDA benchmark" and the code constant was named
`FDA_AMENABLE`. The seven configurations (del45-50, del47-50, del48-50, del49-50, del50,
del52, del52-63) are well established in the exon-51-skipping literature and reviewed in
PMID 20677099, but no FDA document enumerating all seven was located during
verification. The eteplirsen indication covers mutations amenable to exon 51 skipping
without itself listing them, so the constant is now `EXON51_BENCHMARK` and the
attribution points at the literature. `validate_fda` survives as a deprecated alias.

**0.2 The domain filter must apply to the deletion, not only to the skip.**
Review's version of this layer excluded essential-domain exons from *skip candidacy*. That is
half the constraint. If the patient's deletion itself removes the actin-binding
domain, restoring the reading frame yields a nonfunctional protein and the skip
is pointless whichever exon is skipped. Requiring both sides to spare essential
domains removes 622 of 1,164 M1 relationships (53%), leaving
542, computed over all 1,651 out-of-frame contiguous deletions, and gives:

| Exon | M1 rank | Rank under skip-side filter only | Rank under M2 (both sides) |
|---|---|---|---|
| 51 | 7 of 39 | 5 of 28 | **4 of 28** |
| 53 | 7 of 39 | 5 of 28 | **4 of 28** |
| 44 | 11 of 39 | 8 of 28 | **7 of 28** |
| 45 | 22 of 39 | 18 of 28 | **14 of 28** |

(Competition ranks from `run_all.py`, span-based domain assignment, 28 rankable exons.)

The two-sided filter helps exon 45 more than the one-sided filter does (14th
versus 18th of 28), so the direction of this correction survives the ranking fix. But
exon 45 remains clearly the weakest of the four under every model, and the gap is
wider than the earlier dense-ranked numbers suggested: 14 of 28 rather than 7 of
30. **Its status as the residual question is real, not an artifact.** An earlier
version of this document claimed the opposite; that claim is withdrawn.

**0.3 M2 is a domain-exclusion filter, not structural modelling.** The name
"structural / domain viability" overstated what it does: M2 excludes exons in, and
deletions intersecting, a hand-specified essential set. Actual structural work —
translated junctions, hybrid versus fractional spectrin repeats, heptad phase —
belongs to M4 and is not implemented. M2 is therefore labelled **essential-domain
preservation** throughout.

**0.3b C-terminal is not essential in the same sense as cysteine-rich.**
Essentiality here is {ABD1, cysteine-rich}. Under endpoint assignment this
corresponds to 13 exons (1-7 and 63-68); under the adopted full-span rule the
boundary-straddling exons 8 and 69 are additionally excluded, giving the
operational set of 15: 1, 2, 3, 4, 5, 6, 7, 8, 63, 64, 65, 66, 67, 68, 69.
Experimental deletion work finds the cysteine-rich region critical while parts of
the extreme C-terminus tolerate loss, so treating both termini as equally
indispensable (as the first draft did) overstates the constraint. This tiering is
a modelling choice, must be reported as one, and needs a sensitivity analysis.


## 0.4 M2 sensitivity: is the trajectory an artifact of the essential-domain mask?

The essential set is a modelling choice, so the ablation is only credible if the
result survives reasonable alternatives. Five definitions are generated by
`write_sensitivity()` into `m2_sensitivity.csv`, including
one that assigns domains by each exon's **full residue span** rather than its
endpoint — five exons straddle a boundary under the endpoint rule, and the span
rule correctly adds exons 8 (aa 217-277, crossing ABD1/rod) and 69 (aa 3326-3362,
crossing CR/CT) to the essential set.

| Essential set | Exons excluded | Rankable | 51 | 53 | 44 | 45 |
|---|---|---|---|---|---|---|
| A: ABD1 + CR (full span, adopted) | 15 | 28 | 4 | 4 | 7 | 14 |
| A-endpoint: ABD1 + CR (endpoint assignment) | 13 | 30 | 4 | 4 | 7 | 14 |
| B: ABD1 + CR + CT | 25 | 24 | 4 | 4 | 7 | 14 |
| C: CR only | 7 | 33 | 5 | 5 | 8 | 17 |
| D: no exclusion (= M1) | 0 | 39 | 7 | 7 | 11 | 22 |

**The ranks are identical under A, A-endpoint and B, and shift by at most three
positions under C.** Exons 51 and 53 remain top-10 under every definition; exon
44 is top-10 under every domain-preservation specification and ranks 11th in the
no-exclusion M1 control. Exon 45 is top-10 under none of them. The trajectory is therefore not
an artifact of one hand-picked mask, and the span-versus-endpoint refinement — the
methodologically better choice — changes nothing.

## 0.5 Rank improvement versus absolute capacity

Rank can flatter a target when the candidate pool shrinks (39, 39, 28 rankable
across M0, M1, M2). The counts show what rank alone conceals:

| Exon | M0 count | M1 count | M2 count | change | M0 percentile | M2 percentile |
|---|---|---|---|---|---|---|
| 51 | 334 | 49 | 39 | -88% | 97% | 14% |
| 53 | 363 | 49 | 39 | -89% | 87% | 14% |
| 44 | 388 | 47 | 35 | -91% | 79% | 25% |
| 45 | 330 | 19 | 13 | -96% | 100% | 50% |

**Absolute theoretical reach collapses at every step while relative position
improves.** That is the scientifically interesting part: constraints do not
discover more rescuable deletions, they discard impossible ones, and what survives
is enriched for the exons industry actually pursued.

One check on the shrinkage concern: **M0 to M1 does not shrink the pool at all**
(39 rankable in both) yet produces the largest rank movement of any step. The
enrichment therefore cannot be explained by pool shrinkage alone.

---

## 1. M3: patient reach — and why ClinVar cannot supply it

### 1.1 The data problem, tested rather than assumed

Review recommends TREAT-NMD, which requires an application. Before accepting a
blocking dependency I tested the fully public alternative. **ClinVar via NCBI
E-utilities holds 1,620 DMD deletion records and 280 copy-number-loss records,
retrievable now with no registration.**

Two distinct queries are involved, and earlier drafts blurred them. Stated
explicitly so the cohort is reproducible:

- **Query A** — `DMD[gene] AND deletion[Type of variation]` -> N = 1,620. Not used
  for the pilot; quoted only to show the scale available.
- **Query B** — `DMD[gene] AND "copy number loss"[Type of variation]` -> N = 280.
  This is the pilot cohort. `retmax=300` was requested, which exceeds N, so all
  280 records were retrieved. Of those, 85 mapped to a contiguous coding-exon
  interval on GRCh38 and 191 carried no GRCh38 coordinates in `variation_loc`,
  with 4 mapping outside coding exons.

The pipeline on Query B:

1. `esearch` on `DMD[gene] AND "copy number loss"[Type of variation]`
2. `esummary` — not `efetch`, which for ClinVar returns only an ID list
3. read GRCh38 `start`/`stop` from `variation_loc`
4. map each genomic span onto coding-exon numbers using the Ensembl exon
   coordinates already in the pipeline; a round-trip test confirms the genomic
   span of exons 48-50 maps back to exactly {48, 49, 50}
5. keep spans whose exon set is contiguous

**Result: of 280 records, 85 mapped to contiguous coding-exon intervals,
yielding 34 distinct deletion genotypes.** The distribution is dominated
by del1-79 (n = 47) — a whole-gene deletion no exon skip can address — then
del49-51 (n = 4), del49-55 (n = 2), del45-50 (n = 2).

**This was then implemented, and the result is negative twice over: the pilot
cannot support a frequency-weighted ranking, and ClinVar record counts cannot
estimate patient reach at any sample size.**

**Finding 1: ClinVar is a variant archive, not an epidemiological sampling
frame.** Records are variant-level submissions from heterogeneous sources, so a
count of records collapsing onto a deletion genotype is not a count of patients.
A record-level provenance table (`clinvar_record_provenance.csv`, 280 rows)
makes this concrete. The 47 records that map to "exons 1-79" have genomic spans
from 1.8x to 69.0x the 2.26 Mb DMD gene footprint; **46 of 47 span more than
twice the gene**, and the cluster at 69x is a whole-arm chromosomal event. These
are contiguous-gene CNVs that happen to encompass DMD, not DMD whole-gene
alleles. Treating them as 47 whole-gene-deletion patients would be wrong twice:
they are records rather than patients, and most are not DMD-specific lesions.
Increasing from 300 to all 1,620 records improves pipeline validation and does
not turn record counts into frequencies. **ClinVar's role is therefore
re-scoped: it is a stress test of the software** — CNVs larger than the gene,
start/stop loss, unusual geometries, coordinate mapping, aggregation duplicates,
explicit model-failure states — and M3 must come from a registry or from
published registry-scale analyses.

**Finding 2: the reading-frame rule is undefined for most of these records.**
The whole CDS is 11,058 bp, divisible by three, so naive arithmetic classifies a
whole-gene deletion as *in frame*. Biologically it is a null: no start codon, no
protein. Applying a viability precondition (start codon exon retained, last
coding exon retained, at most half the CDS removed) reclassifies 52 of the
72 records the arithmetic called in-frame (72%),
leaving 20 genuinely in-frame by arithmetic. Auditing *why* each was excluded matters,
because one of the three criteria is a modelling assumption rather than a
mechanism: 47 records lost both the start codon exon and the last coding exon, 3
lost the start codon exon, and **only 2 were excluded by the >50% CDS threshold
alone.** The arbitrary threshold drives almost nothing here; mechanism does. That
is worth stating rather than hiding, since the threshold is the one part of the
filter that could not be defended on first principles.

Stratifying the 85 mapped records:

| Stratum | Genotypes | Records | Share |
|---|---|---|---|
| Frame-rule-inapplicable under current model | 6 | 52 | 61.2% |
| In-frame by CDS arithmetic (no frame-restoring skip indicated) | 16 | 20 | 23.5% |
| Out-of-frame, adjacent-skip amenable | 8 | 9 | 10.6% |
| Out-of-frame, no adjacent frame-restoring skip | 3 | 3 | 3.5% |
| Frame-restorable but intersects excluded domain | 1 | 1 | 1.2% |

**These are mapped ClinVar variant records, not patients, and the language must
say so every time.** "Only 11% of observations are skip-amenable" invites the
reading "11% of DMD patients are amenable", which is not shown. The defensible
statement is: 9 of 85 mapped ClinVar records in this pilot met the model's
single-exon skip-amenability criteria. Earlier drafts of this document quoted an
unreachable fraction of 66% and, before that, 34%, without naming a denominator;
both are withdrawn. Any such figure must state whether it is over all deletions,
out-of-frame deletions, or viable out-of-frame deletions.

**Finding 3: the reach ordering is unstable within the pilot itself.** Seven
exons carry any amenable record, at 1-2 records each: exon 51 (2), 44 (2), 45
(1), 52 (1), 21 (1), 53 (1), 55 (1). Bootstrapping 2,000 times with tie credit
split, the probability of ranking first is 30.8% for exon 51, 30.3% for 44, 8.3%
for 55, 8.1% for 52, 7.9% for 45, 7.3% for 21, 7.2% for 53. Exon 21 has no
development programme and is indistinguishable from exon 45. This is a
**descriptive stability analysis conditional on this record set**, not a test
against a null of equal probability — an earlier version of the figure drew a
"chance level" line at 1/7, which misrepresents what a nonparametric bootstrap
does and has been removed. External review reported exon 45 rising to rank 2 by
reach; that movement is inside this instability and should not be published.

### 1.2 What that result does to the design

- **ClinVar is viable but skewed.** It is a submission-driven pathogenicity
  archive, not an epidemiological registry. Whole-gene deletions are
  over-represented relative to true population frequency because they are
  unambiguous submissions. Naive ClinVar weighting will understate exactly the
  hotspot exons that matter therapeutically.
- **So ClinVar is the right *development* substrate and the wrong *headline*
  substrate.** Build and debug the M3 machinery on it today with the limits stated; apply to
  TREAT-NMD or UMD-DMD in parallel and re-run when access arrives. Do not let the
  application block the work.

### 1.3 Definition

For exon *e*, over observed genotypes *d* with counts *n(d)*:

```
reach(e) = SUM_d  n(d) * 1[ skip e restores frame in d
                            AND e is adjacent to d
                            AND d spares essential domains
                            AND e is not in an essential domain ]
           / SUM_d n(d)
```

Report as a fraction of *skippable* patients and separately of *all* deletion
patients. The difference is the population no skip reaches, and that number is
worth publishing plainly on its own.

### 1.4 Validation checkpoint, not a novelty claim

Aartsma-Rus and colleagues estimated the theoretic applicability of
antisense-mediated exon skipping from a DMD mutation database (Hum Mutat 2009,
PMID 19156838 — verified against PubMed in this workspace). Registry-scale
analyses of TREAT-NMD and UMD-DMD have addressed the same question; cite the
specific papers by PMID before submission rather than the database names, since
I have not verified those individually.
**M3 must reproduce their applicability ordering.** If it does not, the
pipeline is wrong and that is the thing to chase. Frame it as replication;
claiming novelty here would be indefensible.

### 1.5 Prediction recorded in advance

Exon 45 should rise most, because its amenable genotypes sit in the exon 45-55
hotspot. Recording this before running it is what makes either outcome
informative.

---

## 2. M4: functional quality of the product

Frame restoration predicts a protein exists, not that it works. Registry
analyses report reading-frame-rule exceptions in roughly 13% of deletion cases,
so this is where the model earns its keep.

### 2.1 Junction architecture

The central rod is 24 spectrin-like repeats plus hinges. An in-frame deletion can
fuse two half-repeats into one coherent hybrid repeat, or leave a broken
fractional repeat. Score each post-skip product by whether the junction
reconstitutes a plausible triple-helical coiled-coil:

- build the post-skip CDS by concatenating retained exon sequences
- translate; assert no premature stop
- locate the junction residue and compare against spectrin-repeat heptad phase
- classify: coherent hybrid repeat / fractional repeat / domain truncation

This needs real sequence, not lengths, so the pipeline must move from arithmetic
to in-silico transcript construction. That refactor also makes it extensible to
nonsense variants and duplications later.

### 2.2 Ground truth from nature

For each proposed post-skip product, find humans who already carry approximately
that protein as a naturally occurring in-frame deletion, and read their
phenotype: Duchenne vs Becker classification, age at loss of ambulation, residual
dystrophin, cardiomyopathy. Exon-51 skip-equivalent genotypes have been studied
this way. **This layer has the strongest claim to originality**, because it
replaces an assumption ("rod deletions are tolerated") with measured human
outcomes.

---

## 3. M5: therapeutic tractability

Last, deliberately. Splice-site strength, exon definition, ESE/ESS architecture,
RNA accessibility, ASO chemistry (PMO vs 2'-OMe), delivery and immunogenicity all
determine whether a skip is achievable. Modelling them badly would contaminate
the biological layers, so they stay downstream until M1-M4 hold.

---

## 4. The central figure

Rank trajectory across models is the paper's spine and already works with three
layers. Competition ranks, read from `model2_ranks.csv`:

| Exon | M0 | M1 | M2 |
|---|---|---|---|
| 51 | 38 | 7 | 4 |
| 53 | 34 | 7 | 4 |
| 44 | 31 | 11 | 7 |
| 45 | 39 | 22 | 14 |

Exons 51 and 53 are tied from M1 onward but start apart under M0 (38 and 34), so
they converge rather than travelling together. Extend with M3
(reach) and M4 (predicted function) as further columns. The axis must state the rankable-exon count at each
stage, because the denominator changes as constraints exclude exons: 39, 39, 28
so far.

Avoid the trap the first draft fell into — label tied series jointly. Exons 51
and 53 are tied at every stage after M0, and drawing them as separate ranks
invents precision the data does not have.

---

## 4b. What the project has become

The framing has shifted, and the shift is an improvement. It is no longer "which
DMD exon should be targeted." It is: **what goes wrong when progressively naive
computational models are used to predict therapeutic exon-skipping targets, and
how much does prediction improve as biologically valid information is added?**

Five falsifications now sit in the record, each found by testing rather than by
argument:

1. Global modulo-3 arithmetic fails because it permits non-local skips: of its
   20,414 rescue relationships only 1,164 survive the adjacency requirement, so
   94.3% are impossible.
2. Its rankings are explained by transcript geometry, not biology (r > 0.98
   against a positional null within frame class).
3. Dense ranking mislabelled as competition ranking invented apparent rank
   differences — my own bug, caught in review.
4. Frame restoration alone fails because a mathematically in-frame transcript
   need not be a viable protein (the whole CDS is divisible by three).
5. ClinVar record counts fail as patient frequencies because ClinVar is a variant
   archive, and small record sets fail to order targets even internally.

A paper whose spine is the ablation and whose findings are the failure modes is
more defensible than one claiming a target ranking, and it needs no controlled
registry access to publish.

## 5. What would count as novel

Withdrawn as novelty: frequency weighting (long precedent) and
transcriptome-wide targetability screening (CRISPR-SKIP and base-editing work
include genome-scale estimates).

Defensible contributions, ascending:

1. **An explicit ablation.** How much of clinical target selection each
   successive constraint explains, quantified as rank movement. The decomposition
   is the argument.
2. **The skip-inaccessible population, stated plainly.** What fraction of
   deletion patients no single-exon skip can reach. ClinVar already suggests this
   is large; a registry number would make it citable.
3. **Junction-architecture scoring validated against natural Becker
   phenotypes.** Predicting which frame-restored products function, tested on
   humans who already carry them.
4. **The negative control nobody runs.** Exons with high M3 reach, in
   dispensable domains, with no development programme. Either genuine
   opportunities, or a knowable constraint explains their absence; finding out
   which is a real result.

---

## 6. Engineering requirements — now implemented

- **One command regenerates the core outputs, offline.** The ClinVar analysis is
  network-dependent by nature and sits behind `--clinvar`; the core M0-M2 outputs the
  main-text figure and tables depend on regenerate offline. `python run_all.py` reads the
  frozen snapshot `inputs/ENST00000357033_GRCh38.json` (checksummed in
  `inputs/SHA256SUMS`) and writes `model2_ranks.csv`, `m2_sensitivity.csv` and
  `dmd_rank_trajectory.png` without contacting any API. Verified by running with
  all outbound socket connections denied and the cache deleted: exit 0.
  `--refresh` is the only path that re-fetches Ensembl and rewrites the snapshot;
  `--clinvar` adds the ClinVar fetch and its figure.
- **A caching mechanism is not a frozen dependency.** The earlier package cached
  responses but still required a live Ensembl call on first run, so it could not
  reproduce the paper offline. The snapshot fixes that; caching is now only an
  optimisation for `--refresh`.
- Assertions on load: CDS = 11,058 bp, protein = 3,685 aa, checksum match.
- Retry only on 429/500/502/503/504. A 404 is an answer, not a transient fault.
- Competition ranking everywhere, reported with the rankable count and tie count.
  `dense_rank()` is retained solely so the two conventions can be compared.
- Domains assigned by each exon's full residue span, not its endpoint.
- **Tests are executable, not asserted in prose.** `python test_models.py` runs
  23 tests covering input integrity, both ranking conventions, model nesting
  (M2 subset of M1 subset of M0), the both-sides domain filter, the twelve
  published ranks, all seven exon-51 benchmark genotypes, the viability precondition,
  the exon-to-genomic round trip, boundary-straddling exon assignment, and
  sensitivity stability. An earlier version of this document listed these tests as
  "currently passing" when no test code existed; they were verified interactively
  and the repository could not check them. Three tests are regressions for real
  bugs: dense-versus-competition ranking, the frame rule applied to null alleles,
  and non-local skips counted as rescues.

## 7. Sequence of work

1. Full ClinVar fetch as a pipeline stress test, whole-gene and contiguous-gene CNVs
   reported separately rather than silently discarded.
2. Reproduce published applicability rankings. Debug until it agrees.
3. Registry application in parallel, not as a blocker.
4. Refactor to build real post-skip CDS sequences.
5. Junction scoring plus natural-phenotype ground truth.
6. Ablation figure as centrepiece; M5 only after steps 1-5 hold.

## M3 IMPLEMENTED (v0.2.0)

M3 was pre-registered in v0.1.0 as "patient reach" (m3-patient-reach). That layer is
NOT what shipped. A reader with a del3-7 child asked what the model said about
skipping exon 2 or exon 8, which exposed that M2 vetoes every 5-prime genotype by
construction -- 189 of the 622 M2 exclusions are ABD1-only vetoes. The shipped M3 is
therefore an ABD1-tolerance layer anchored to patient evidence (PMIDs 7825572,
25108525, 27009627, 29907980), recovering 135 of those 189. Totals: M1 1164,
M2 542, M3 677. Ranks of exons 44/45/51/53 improve (7->6, 14->11, 4->3, 4->3) while
the rankable pool GROWS 28->33, so this step is not a shrinkage artifact.

The patient-reach layer remains unimplemented and is renumbered M4. See
EXON2_IRES_FOLLOWUP.md for the full account, including a public correction I owed the
reader: I had told him the exon 5 IRES explained del3-7, which is impossible because
del3-7 deletes exon 5.
