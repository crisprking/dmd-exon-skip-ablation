# Where a reader's question broke the model, and what replaced it

A father of a child with DMD, deletion of exons 3-7, asked what my model would say
about skipping exon 2 or exon 8. Answering it properly required correcting a claim I
had made to him, adding a model layer, and finding that the relevant clinical
programme does not apply to his son's genotype. All three are below.

## 1. The correction I owe him

I told him the published mechanism was an internal ribosome entry site in exon 5
rather than a restart at exon 8. **That was wrong, and he was right.**

del3-7 deletes exons 3, 4, 5, 6 and 7 -- exon 5 among them. An IRES located in exon
5 cannot act on a transcript from which exon 5 has been removed. Wein et al.
(Nat Med 2014, PMID 25108525) concerns 5' mutations that *retain* exons 5-6: exon 2
duplications and truncating mutations in exons 1-2. The paper states initiation
begins in exon 6, and specifically that exon 2 duplication ablates IRES activity
whereas exon 2 deletion does not.

The paper about his son's genotype says what he said. Winnard et al. (Am J Hum Genet
1995, PMID 7825572) studied del3-7 patients: antibodies against the amino-terminus
and against the 5' end of exon 8 detected no dystrophin, while an antibody against
the **3' end of exon 8** did. Their conclusion was initiation at a new start codon in
exon 8.

Supporting evidence: Wang et al. (Hum Mutat 2018, PMID 29907980), Duchenne Registry,
N=765 -- exon-8-skip-amenable males showed prolonged ambulation, del3-7 showed
prolonged ambulation relative to all other exon-8-skippable mutations, and cultured
myotubes from del3-7 patients showed higher endogenous skipping than other
mutations. Separately, a del3-9 patient was reported asymptomatic into his late
twenties apart from mild cardiac change, with the authors proposing the 5' hot spot
as a multiexon-skipping target (Nakamura et al., J Hum Genet 2016, PMID 27009627).

## 2. The arithmetic he asked for

Computed against the frozen transcript (ENST00000357033.9, GRCh38):

    del3-7  = 93 + 78 + 93 + 173 + 119  = 556 bp,  556 mod 3 = 1  -> out of frame
    + exon 2  (62 bp)   = 618 bp, mod 3 = 0        -> frame restored
    + exon 8  (182 bp)  = 738 bp, mod 3 = 0        -> frame restored

Both candidates border the deletion, so both pass M1 (local splice topology). Both
were then **rejected by M2**, because exons 1-8 encode the N-terminal actin-binding
domain and M2 vetoes any lesion touching an indispensable domain.

## 3. The size of the blind spot

M2 rejects 622 of the 1,164 M1-accepted rescue relationships. Partitioned by which
region triggered the veto:

| Veto region | Relationships |
|---|---|
| C-terminal only | 377 |
| **N-terminal (ABD1) only** | **189** |
| Both regions | 56 |

Those 189 span 171 distinct deletion intervals. Critically, **78 retain exon 5 and 93
delete it** -- so a model with one hardcoded initiation site would be wrong for more
than half of them. That observation is what forced the design below.

## 4. What M3 actually encodes

My first two drafts of M3 were wrong, and tracing the resulting protein products is
what exposed it. I had written the rule as "an alternative initiation site rescues
this genotype." But for del3-7 plus a frame-restoring skip, the canonical start in
exon 1 survives and translation proceeds normally -- no restart is required. The
documented initiation events are not the rescue mechanism.

**They are the evidence that an ABD1-truncated dystrophin is functional**, because in
those patients the only protein present is one that began downstream of ABD1. That
reframing is the whole content of M3:

- `canonical_truncated` -- exon 1 start survives, the skip restores frame, and the
  product lacks part of ABD1. Anchored to PMID 27009627.
- `downstream_initiation` -- the canonical start region is disrupted and translation
  begins at a documented downstream site: `exon6_ires` (requires exons 5-6 retained,
  PMID 25108525) or `exon8_start` (PMID 7825572).

M3 relaxes the veto only when it is confined to ABD1 exons, the C-terminal essential
region is untouched, and one evidence class applies. **The C-terminal veto is never
relaxed** -- no analogous mechanism is documented there.

Result: 135 of the 189 N-terminal exclusions are recovered (130 canonical_truncated,
5 downstream_initiation). Total viable relationships rise from 542 to 677 of 1,164.
del3-7 is recovered for both candidate skips, under `canonical_truncated`.

## 5. What it does to the enrichment result

| Exon | M2 rank | M3 rank |
|---|---|---|
| 51 | 4 of 28 | 4 of 33 |
| 53 | 4 of 28 | 4 of 33 |
| 44 | 7 of 28 | 8 of 33 |
| 45 | 14 of 28 | 16 of 33 |

Two unchanged, two worse. An earlier version of this section reported all four
improving (3, 3, 6, 11), which was wrong: those figures came from a local helper
that indexed a sorted list of distinct values, i.e. **dense** ranking, rather than
the repository's `competition_rank`. This is the same dense-vs-competition bug
recorded as failure 3 in v0.1.0, reintroduced in a helper written outside the
module that warns about it. It was caught by adding the v0.2.0 public writing to
`test_docs.py`, which recomputes every quoted rank.

The corrected result is less flattering and more informative. M3 raises exon 44's
count from 35 to 39, but also admits exon 6 above it -- six exons outscored 44
under M2, seven do under M3. Recovering the 5-prime genotypes adds competitors.

So the standing criticism of this model -- that each constraint improves ranks by
shrinking the candidate field -- is partly correct, and this layer demonstrates it.
When the field grows from 28 to 33, the enrichment partly goes with it. Part of
what the earlier layers measured was the exclusion doing the work.

Ranks are identical across four of five sensitivity definitions; only narrowing ABD1
to exons 1-7 changes them (see `m3_sensitivity.csv`).

## 6. The clinical landscape, and a scope finding that matters

Screened 496 registered DMD studies on ClinicalTrials.gov; 85 are exon skipping (56)
or gene transfer (29).

| Target exon | Trials | Status |
|---|---|---|
| 51 | 24 | approved drug |
| 53 | 15 | approved drug |
| 44 | 8 | phase 3 |
| 45 | 4 | approved drug |
| **2** | **1** | investigator-sponsored, completed |

Sarepta Therapeutics leads 26 of the 85. Thirty trials are ongoing, including phase 3
programmes from Dyne (exon 51) and Avidity (exon 44), and phase 1/2 programmes from
Entrada (exons 44 and 45).

**The exon 2 programme does not apply to del3-7.** NCT04240314 (scAAV9.U7.ACCA, phase
1/2, investigator-sponsored, n=3, completed 2025-07-01) targets exon 2
**duplications**. That is deliberate: skipping a duplicated exon 2 creates the
out-of-frame 5' transcript that activates the exon 5 IRES. A del3-7 patient has
already lost exon 5, so the mechanism the trial depends on is absent.

And the gap worth naming: **no registered trial targets del3-7 or exon 8 skipping.**
I verified this rather than assuming it -- zero of 496 study titles mention exon 8
skipping, del3-7, or multiexon skipping. The exon-8-skip-amenable group is identified
in registry literature and proposed as a target, but no interventional trial exists
for it.

## 7. The patent question, unanswered

I could not do a patent search. PatentsView's legacy API is retired, its current
endpoint requires a key I do not hold, and Google Patents, EPO OPS and Lens.org are
outside my network allowlist. The retrievable full texts contain no patent
identifiers and no IP disclosure sections.

Rather than assemble a landscape from recollection, I recorded what is verifiable:
`dmd_named_constructs.csv` lists 14 named clinical-stage constructs with sponsor,
target exon and NCT ID. That shows who holds developed assets; it is not a patent
landscape and should not be read as one. A real search needs a PatentsView key or
Espacenet access.

## 8. Limits

- M3 is a literature-anchored tolerance rule, not a structural prediction. It encodes
  that ABD1-truncated dystrophin can work, on the strength of four papers.
- Two of the three evidence sources are single-patient or small-cohort reports.
- The model still says nothing about how many *patients* carry each genotype. That
  remains the open question, and ClinVar cannot answer it.
- Deletion intervals are weighted uniformly, which no patient population is.

## A necessary note

This is computational research on public data, not clinical advice, and nothing here
speaks to any individual's prognosis or treatment options. Genotype-specific
questions belong with a neuromuscular specialist who has the full clinical picture.

---

Accessed 2026-08-23. Transcript ENST00000357033.9, GRCh38, Ensembl 116.
Trial data: ClinicalTrials.gov API v2.
