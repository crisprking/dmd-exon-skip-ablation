# I tried to turn a textbook rule into a model. It failed five times, and that was the interesting part.

*What Duchenne muscular dystrophy taught me about the distance between an elegant
rule and a working model.*

> **What this is:** an ablation study. I remove biological constraints from a model
> one at a time and measure how far its predictions degrade. It is *not* a claim that
> I could have predicted these drug targets in advance — the model uses biology that
> was already known. The value is in what each failure reveals.

---

One of the most useful rules in dystrophin genetics is the reading-frame rule.
Duchenne and Becker muscular dystrophy are caused by mutations in the same gene,
*DMD*, which encodes dystrophin — a long, flexible protein that anchors muscle fibres
against the force of their own contraction. What matters is often not which part of
the gene is damaged but whether the resulting dystrophin transcript preserves the
reading frame.

The arithmetic is simple. If the deleted exons remove a number of coding bases that
is not a multiple of three, every codon downstream is misread, translation runs into
a premature stop, and little or no functional dystrophin is made — usually Duchenne.
If the removal *is* a multiple of three the frame survives, a shortened dystrophin is
produced, and the phenotype is more often the milder but highly variable Becker.

The rule has important exceptions — registry-scale genotype-phenotype studies find
deletion cases that do not follow it in something like one in eight — and Becker
itself spans a wide range, from near-asymptomatic to substantial skeletal, respiratory
and cardiac involvement. But it is powerful enough to have motivated an entire
therapeutic strategy, which is why it is worth asking how far the arithmetic alone
gets you.

The therapeutic consequence is the part that makes people sit up. If a patient's
deletion breaks the frame, you can sometimes fix it by removing *more* sequence.
Persuade the splicing machinery to skip one additional exon, chosen so the total
removal returns to a multiple of three, and you convert a Duchenne genotype into a
Becker-like one. This is not hypothetical: several antisense oligonucleotide drugs
work exactly this way.

So the rule is arithmetic, the mechanism is arithmetic, and the therapy is
arithmetic. I wanted to know whether the arithmetic alone was enough to identify
which exons would become drug targets.

It was not. It failed five times. Three of those failures were my own errors, and
writing them down is the whole point of this post — because each failure named a
piece of biology the model was missing.

## The setup

I pulled the canonical *DMD* transcript from Ensembl (ENST00000357033.9, GRCh38, Ensembl release 116):
79 coding exons, 11,058 bases of coding sequence, 3,685 amino
acids. Then I enumerated every contiguous deletion of exons that breaks the reading
frame — there are **1,651** of them — and for each one asked which single
additional exon, if skipped, would restore it.

Score each exon by how many broken genotypes it could repair. Rank them. If the
arithmetic captures something real, the exons with drugs should be near the top.

There are four exons to watch. As of August 2026, exons **51**, **53** and **45** each
have an FDA-approved skipping drug, and exon **44** has a programme in Phase 3.
(Development status changes; that date is the one to check against.)

## Failure 1: the model gave a beautiful answer to the wrong question

The first run produced something that looked like a finding. The highest-scoring
exons were not the drug targets. They sat at the extreme ends of the protein, and
the clinical targets landed mid-pack. I wrote it up as a real result: *reading-frame
arithmetic does not predict therapeutic targets.*

It was an artifact. My model allowed **any** exon in the transcript to be the
therapeutic skip. But you cannot repair a deletion of exon 2 by skipping exon 76.
By the time the ribosome reaches exon 76 it has already been reading the wrong frame
for seventy-four exons and has almost certainly hit a premature stop. The skip has
to happen *at the junction* — the spliceosome must join the exon immediately before
the deletion to the exon immediately after it, and the skipped exon must be one of
those two neighbours.

Adding that single constraint destroyed most of the model. Of the **20,414**
rescue relationships the naive version counted, only **1,164** survive.
**94.3% were biologically impossible.**

And the result inverted. Under the naive model, exon 51 ranked 38th of
39. Under the local-splicing model it ranks **7th**. Exon 53 moved
from 34th to 7th, exon 44 from 31st to 11th.

My "surprising finding" had been an artifact of a rule I had never questioned.

## Failure 2: the naive model was measuring geometry, not biology

Worth understanding *why* the first version behaved as it did. Within a group of
exons whose lengths share the same remainder modulo three, I compared each exon's
score against a null quantity carrying no biology at all: simply the number of
deletion intervals that happen not to contain it.

The correlation was **r = 0.988** and **r = 0.991** for the two remainder classes.

The naive model was not measuring rescue capacity. It was measuring *where in the
transcript an exon sits*. Exons near the ends are excluded from more intervals, so
they scored higher. That is combinatorics, dressed as biology.

## Failure 3: my ranking function was wrong

Then a reader caught something I had written myself. My function was named
`competition_rank` and it implemented *dense* ranking. The difference: with scores
53, 52, 52, 51, 51, competition ranking gives 1, 2, 2, 4, 4 — positions are consumed
by ties. Dense ranking gives 1, 2, 2, 3, 3.

Every rank I had published was understated. There was a second, subtler problem in
the same place: I had reported ranks "out of 79." But **40 of the
79 exons have a length divisible by three**, so skipping them changes
nothing about the frame and they can never rescue anything. They have no position in
the ordering at all. The real denominator was 39.

That correction made one of my claims worse, not better. It also revealed that exons
51 and 53 score *identically* (49 and 49 rescued genotypes), so
any ranking that puts one above the other is inventing precision the data does not
contain.

## Failure 4: "in frame" is not the same as "makes a protein"

The next layer was supposed to add patient reality. Instead it exposed something
embarrassing about the whole framework.

The complete *DMD* coding sequence is 11,058 bases. That number is divisible
by three. So a deletion of the **entire gene** is, arithmetically, in frame — and my
model classified it as needing no rescue.

Biologically it is the worst possible allele. No start codon, no protein, nothing to
rescue. The reading-frame rule is not merely wrong here; it is undefined. It presumes
a protein is being made.

The fix is a viability precondition that runs *before* any frame arithmetic: is the
start codon retained, is the last coding exon retained, is most of the coding
sequence still present. Only then does asking about frame mean anything. This matters
more than it sounds, because the deletions that fail this test are common in real
data.

## Failure 5: the obvious data source cannot answer the obvious question

To ask *how many patients* each target could reach, I needed deletion frequencies. I
reached for ClinVar, the public archive of variant classifications, and built the
pipeline: query, map genomic coordinates onto exon numbers, stratify.

**280 records. 85 mapped to contiguous exon intervals. Nine
were amenable to a frame-restoring adjacent skip.**

Nine. You cannot stably rank seven candidate exons from nine amenable ClinVar records.
I bootstrapped those nine to be sure, counting every exon that shares the top score:
exons 51 and 44 each share first place in about 43% of resamples, while exon 21 —
for which I identified no development programme in the dated landscape search — shares
first place in about 14%. And in 32% of resamples there is no single leader at all.
That ordering is far too unstable to support a frequency-weighted target ranking.

But the deeper problem is categorical, not statistical. **ClinVar is a
variant-classification archive, not a patient-frequency registry.** The number of
records associated with a genotype cannot be read as the number of patients carrying
it: a variant seen in a thousand people may appear as one record, and a variant seen
once may be deposited by three laboratories.

And when I looked at the records that mapped to the whole gene — 47 of them — **46
spanned more than twice the *DMD* footprint**, one reaching 69 times its length. Those
are large chromosomal events that happen to encompass *DMD*. They certainly affect
*DMD*, but they are not the *DMD*-specific deletion alleles an exon-skipping model
assumes.

No sample size fixes this. Patient-frequency estimation needs patient-level registry
or cohort data with explicit ascertainment and defined denominators — a registry is not
automatically representative either, which is precisely why the ascertainment has to be
stated. That is now the next piece of real work rather than another debugging step.

## What survives

Strip out the five failures and a modest, defensible model remains, built in three
layers:

**M0** — naive modulo-3 arithmetic, any exon skippable. Retained deliberately as a
null model, because knowing what the naive version predicts is what makes the rest
interpretable.

**M1** — the skipped exon must border the deletion, so the spliceosome forms a real
junction. 1,164 relationships.

**M2** — essential-domain preservation. Many central-rod deletions are compatible
with partially functional dystrophin, whereas disruption of the N-terminal
actin-binding region or the cysteine-rich region that binds dystroglycan is generally
far less tolerated. M2 therefore excludes both skips and pre-existing deletions that
intersect those regions. This is a deliberately simplified biological filter, not a
structural model — which domains count as essential is a modelling choice, and I
report below how much the result depends on it. 542 relationships
across 28 rankable exons.

The trajectory:

| Exon | Drug status | M0 | M1 | M2 |
|---|---|---|---|---|
| 51 | approved | 38 / 39 | 7 / 39 | **4 / 28** |
| 53 | approved | 34 / 39 | 7 / 39 | **4 / 28** |
| 44 | Phase 3 | 31 / 39 | 11 / 39 | **7 / 28** |
| 45 | approved | 39 / 39 | 22 / 39 | **14 / 28** |

Each biologically motivated constraint moves the clinically pursued exons up.

## The caveat that matters more than the result

**This is an ablation, not a prediction.**

I am not claiming a model that would have identified these drug targets in advance.
M2 uses domain biology that was already known, and all four highlighted exons sit in
the tolerant central rod, so *some* enrichment is guaranteed by construction. What the
trajectory demonstrates is narrower and, I think, more useful: **you can measure how
much of a clinical outcome each biological constraint accounts for by removing it and
watching the model degrade.**

Two honest checks on that. First, the constraint that produces the largest rank
movement — M0 to M1 — does not shrink the candidate pool at all (39 rankable
before, 39 after), so the improvement is not an artifact of narrowing the
field. Second, absolute capacity *collapses* while rank improves: exon 51 goes from
334 rescuable genotypes to 49 to 39. Constraints do not
discover new possibilities. They discard impossible ones, and what remains is
enriched for what industry pursued.

The one external anchor I have: the published exon-51-skipping literature gives seven
canonical amenable deletion configurations — del45–50, del47–50, del48–50, del49–50,
del50, del52 and del52–63 — used here as an external benchmark. The local-splicing
model reproduces **all seven** from exon coordinates alone.

## The unresolved case

Exon 45 has an approved drug. It ranks **14 of 28** — the weakest of
the four by a clear margin, and it is last of all 39 under the naive model.

The obvious hypothesis is that sequence arithmetic is the wrong axis. Exon 45 sits at
the edge of the major deletion hotspot in *DMD*; its amenable genotypes may be rare
in theory but common in patients. Rank by *people* rather than by combinatorial
breadth and it should rise sharply.

That is a testable prediction, and I am writing it down before I have the data — which
makes it a prediction rather than a story. It is the next experiment.

## Why publish the failures

Three of the five failures above were mine, and I could have quietly fixed them and
presented the clean result. That version would have been weaker.

An ablation is only credible if each constraint is in the model for a demonstrated
reason. "The skip must border the deletion" is not an assumption I chose for
elegance — it is there because removing it produces a model whose predictions are
94.3% impossible and which correlates at r > 0.98 with pure
combinatorics. The failure *is* the justification.

Every core M0-M2 result here regenerates from a checksummed transcript snapshot with
one command and no network access. The ClinVar stress test is a separate,
network-dependent analysis: ClinVar changes over time, so the exact record-level
provenance behind the numbers above is archived with the release rather than
re-queried. 64 tests run on every push, including
regression tests for each of my three errors, and a suite that reads the prose of the
documentation and fails if any figure in it has drifted from the code. That last one
exists because hand-carried numbers went stale five separate times in this project,
and every one was caught by a reader rather than by me.

Code and data: <https://github.com/crisprking/dmd-exon-skip-ablation>.

---

## Sources

Verified against PubMed at the time of writing. Links are to the primary record.

- **DMD transcript and coordinates** — Ensembl release 116, transcript
  ENST00000357033.9, GRCh38, retrieved 2026-08-14.
  The frozen snapshot in the repository records the exact exon lengths and coordinates
  used. <https://rest.ensembl.org/lookup/id/ENST00000357033>
- **Reading-frame-rule exceptions** — Lim KRQ, Nguyen Q, Yokota T.
  "Genotype-Phenotype Correlations in Duchenne and Becker Muscular Dystrophy Patients
  from the Canadian Neuromuscular Disease Registry." *Journal of Personalized
  Medicine*, 2020;10(4):241. PMID 33238405. Reports reading-frame-rule exceptions in
  13% of deletion cases across a registry cohort — the source of the "roughly one in
  eight" figure above. <https://pubmed.ncbi.nlm.nih.gov/33238405/>
- **The seven exon-51-amenable deletion configurations** — the benchmark set used
  here. Reviewed in "PRO-051, an antisense oligonucleotide for the potential treatment
  of Duchenne muscular dystrophy." *Current Opinion in Molecular Therapeutics*, 2010.
  PMID 20677099. <https://pubmed.ncbi.nlm.nih.gov/20677099/>
- **Exon-skipping applicability from mutation databases** — Aartsma-Rus A, et al.
  "Theoretic applicability of antisense-mediated exon skipping for Duchenne muscular
  dystrophy mutations." *Human Mutation*, 2009. PMID 19156838.
  <https://pubmed.ncbi.nlm.nih.gov/19156838/>
- **Multi-exon skipping rationale** — Aartsma-Rus A, et al. "Antisense-induced
  multiexon skipping for Duchenne muscular dystrophy makes more sense." *American
  Journal of Human Genetics*, 2004. PMID 14681829.
  <https://pubmed.ncbi.nlm.nih.gov/14681829/>
- **Dystrophin spectrin-repeat architecture and domain boundaries** — "The crystal
  structures of dystrophin and utrophin spectrin repeats: implications for domain
  boundaries." *PLoS One*, 2012. PMID 22911693.
  <https://pubmed.ncbi.nlm.nih.gov/22911693/>
- **ClinVar data model** — NCBI ClinVar documentation on records, submissions and
  aggregation. <https://www.ncbi.nlm.nih.gov/clinvar/docs/>
- **Cardiac and multisystem involvement in Duchenne and Becker** — "Electrophysiologic
  and cardiovascular manifestations of Duchenne and Becker muscular dystrophies."
  *Heart Rhythm*, 2025. PMID 38997055. <https://pubmed.ncbi.nlm.nih.gov/38997055/>

**On sourcing.** Where I could not verify a citation I say so rather than attaching a
plausible-looking reference I have not read:

- **Drug development status (as of August 2026)** — exon 45: casimersen; exon 51:
  eteplirsen; exon 53: golodirsen and viltolarsen, all FDA-approved for mutations
  amenable to skipping the respective exon. Exon 44: delpacibart zotadirsen, Phase 3,
  ClinicalTrials.gov NCT07587242.
  <https://www.accessdata.fda.gov/scripts/cder/daf/> ·
  <https://clinicaltrials.gov/study/NCT07587242>
  Status changes; re-verify on the day of publication and link the specific approval
  letters.

**A note on what I deliberately did not cite.** An earlier draft attributed the
seven-genotype benchmark to "FDA regulatory materials." I could not locate an FDA
document that itself enumerates all seven configurations, so the attribution is now to
the published literature that does. The FDA indication for eteplirsen is for mutations
amenable to exon 51 skipping; it is the seven-item enumeration, not the approval, that
I could not source to a regulatory PDF.

---

*This is a computational analysis of published sequence data, written up for general
interest. It is not medical advice and says nothing about any individual's treatment.
Decisions about exon-skipping therapy depend on a confirmed genotype and belong with a
neuromuscular specialist.*
