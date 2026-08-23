# A reader with a stake in the answer found the bug my reviewers missed

*Second in a series. The first described a model that failed five times. This one is about the sixth failure, which a father found in a comment.*

Three days after I published a piece about a model of Duchenne exon-skipping targets — a model whose whole point was that it had failed five times and I had documented each failure — a reader left a comment.

He asked what the model would say about skipping exon 2 or exon 8. Then he explained why he was asking. There is evidence, he wrote, that the del3–7 mutation does not fully follow the reading-frame rule, because of a potential restart codon at exon 8 that has led patients to produce their own microdystrophin.

Then: *I am a father of a child with DMD — exon deletion 3–7 — hence my interest.*

I ran his question. The arithmetic took a second. His son's deletion removes 556 base pairs, which is not divisible by three, so it breaks the reading frame. Skipping exon 2 brings the total to 618. Skipping exon 8 brings it to 738. Both divisible by three. Both restore the frame. Both border the deletion, so both pass the splicing constraint that had been the centrepiece of my first article.

And then my model rejected both of them.

## The layer that was wrong

The rejection came from what I had called M2: a filter that discards any skip disrupting a domain the protein cannot do without. Dystrophin's N-terminal actin-binding domain is encoded by exons 1 through 8. His son's deletion sits inside it. Both candidate skips sit inside it. M2 vetoed the whole genotype.

I told him this was a real blind spot in my model, which was true. And then I made a mistake that took me two days to notice.

I told him the published mechanism was not a restart at exon 8 but an internal ribosome entry site in exon 5 — citing a 2014 Nature Medicine paper that describes exactly such an IRES driving a functional N-truncated dystrophin. I was gently correcting a parent on the molecular biology of his son's disease.

**The correction was wrong.** del3–7 deletes exons 3, 4, 5, 6 and 7. Exon 5 is inside the deletion. An internal ribosome entry site located in exon 5 cannot operate on a transcript from which exon 5 has been removed.

I had pattern-matched. The words *5-prime*, *N-truncated dystrophin* and *alternative initiation* retrieved the paper I knew, and I did not check whether the mechanism it described could physically apply to the genotype in front of me. When I read that paper properly, its scope is explicit: it concerns 5-prime mutations that **retain** exons 5 and 6. Exon 2 duplications. Truncating mutations in exons 1 and 2. It reports that initiation begins in exon 6, and — a detail I had skated past — that exon 2 *duplication* ablates IRES activity while exon 2 *deletion* does not.

The paper about his son's genotype exists, and says what he said. Winnard and colleagues, *American Journal of Human Genetics*, 1995. They stained muscle from del3–7 patients with three antibodies. Against the amino-terminus: nothing. Against the 5-prime end of exon 8: nothing. Against the 3-prime end of exon 8: **dystrophin**. Their conclusion was initiation at a new start codon in exon 8.

Thirty-one years ago, in a paper I had not read, using an argument from three antibodies that is more elegant than anything in my model.

He was right. I was wrong. He knew his son's genotype better than my literature search did.

## Why the mistake is interesting

Five reviewers read my first article. Several ran the code. Between them they found a ranking-function bug, a stale figure, an over-claimed statistic and a mis-encoded drug status. Not one found this, and they could not have: the model excluded all 5-prime genotypes so uniformly that nothing looked anomalous. The bug was invisible from inside the output.

It took a reader who knew, from his own life, that a genotype the model called unrescuable was one where patients make their own dystrophin.

There is a version of this story where the lesson is "listen to patients," and that is true but too soft. The sharper version: **my model contained a claim about biology that no amount of internal testing could falsify, because the claim was in the filter rather than in the data.** M2 asserted that ABD1 disruption is fatal to function. Nothing downstream could contradict it, because everything it touched had already been discarded. The only way to find that class of error is for someone to arrive with a case the filter should have kept.

## What replaced it

I set out to write a layer encoding "an alternative initiation site can rescue this genotype." I wrote it twice, and it was wrong both times.

Tracing the actual protein products showed why. For del3–7 plus a frame-restoring skip, the canonical start codon in exon 1 survives untouched, and the skip restores the frame — so translation proceeds normally from the usual place. No restart is needed. My rule was demanding a mechanism the situation did not require, and rejecting the genotype for failing to need it.

The documented initiation events are not the rescue. **They are the evidence that an ABD1-truncated dystrophin functions at all** — because in those patients, the only protein present is one that began downstream of ABD1. Winnard's antibodies are not describing a therapy. They are describing a protein that works while missing the domain my filter called indispensable.

So the layer that shipped encodes tolerance, not mechanism, with two evidence classes:

**Canonical truncation.** The exon 1 start survives, the skip restores frame, and the product simply lacks part of ABD1. The anchor here is a del3–9 patient reported asymptomatic into his late twenties apart from mild cardiac change, whose authors proposed the 5-prime hot spot as a multiexon-skipping target.

**Downstream initiation.** The canonical start region is disrupted and translation begins at a documented site — exon 6 via the exon 5 IRES, which requires exons 5 and 6 retained; or the exon 8 start codon, which does not.

The filter relaxes only when the veto is confined to ABD1 exons, the C-terminal region is untouched, and one evidence class applies. The C-terminal veto never relaxes; no analogous mechanism is documented there, and I am not going to invent symmetry the literature does not support.

## What it changed

Of 1,164 rescue relationships that survive the splicing constraint, M2 rejected 622. Partitioned by cause: 377 vetoed on the C-terminal region, 56 on both, and **189 on the N-terminal domain alone** — every 5-prime genotype, excluded by construction, which is the arithmetic form of the mistake.

Those 189 span 171 distinct deletion intervals, and here is the detail that killed my first two drafts: 78 of them retain exon 5, and 93 delete it. A model with one hardcoded initiation site would be wrong for more than half.

The new layer recovers 135 of the 189. Total viable relationships rise from 542 to 677.

Then the part I did not expect, and the part I got wrong the first time I wrote this section. Here is what happens to the four clinically developed exons:

| Exon | Before | After |
|---|---|---|
| 51 | 4th of 28 | 4th of 33 |
| 53 | 4th of 28 | 4th of 33 |
| 44 | 7th of 28 | 8th of 33 |
| 45 | 14th of 28 | 16th of 33 |

Two unchanged, two worse. That is not what I first wrote here.

My initial draft of this section claimed all four improved — 51 and 53 to 3rd, 44 to 6th, 45 to 11th. Those numbers came from a ranking helper I wrote in the moment, which indexed into a sorted list of distinct values. That computes **dense** ranking, where ties do not consume the positions behind them. The correct convention is **competition** ranking, where two exons tied for 3rd mean the next is 5th, not 4th.

This is failure number three from my first article. The same bug, in the same project, four months later, in a function whose docstring in my own repository warns about exactly this. I caught it only because I added the new article to the repository's documentation test suite before publishing, and the suite recomputes every rank I quote.

With the correct convention, the honest result is this. M3 lifts exon 44's rescue count from 35 to 39 — but it also admits exon 6 into the field above it. Six exons scored higher than 44 before; seven do now. Recovering the 5-prime genotypes adds candidates that compete with the clinically developed ones.

Which means the criticism I thought I was answering was closer to right than I was. The standing objection to my whole approach — made forcefully by one reviewer of the first article — is that each constraint improves the ranking by shrinking the candidate field, so the enrichment is partly an artifact of the smaller denominator. I had planned to answer it here by pointing out that this time the field **grows**, from 28 rankable exons to 33, and the ranks improve anyway.

They do not. When the field grows, the enrichment partly goes with it. **Some of what my earlier layers were measuring was the exclusion doing the work.** Removing a filter that was biologically wrong also removes some of the apparent signal that filter was generating.

That is a worse result for my model and a better one for the science. A layer justified entirely by patient evidence — del3–7 patients making their own dystrophin — makes the retrospective enrichment weaker. If I had tuned this model toward a pleasing answer, I would have kept M2 exactly as it was.

Ranks are stable under four of five sensitivity definitions; only narrowing ABD1 to exons 1–7 moves them.

<!-- UPLOAD IMAGE 1 HERE: dmd_m3_alternative_initiation.png -->
*Caption: The domain filter vetoed every 5-prime genotype by construction — 189 of its 622 exclusions were N-terminal-only vetoes. Patient evidence for ABD1 tolerance recovers 135 of them, including the del3–7 genotype that prompted this work.*


## The landscape, and a hard answer

He also asked, implicitly, what anyone is doing about this. So I pulled every registered Duchenne trial: 496 studies, of which 85 are exon skipping or gene transfer.

The distribution is stark. Exon 51: 24 trials. Exon 53: 15. Exon 44: 8. Exon 45: 4. Sarepta Therapeutics alone leads 26 of the 85, and thirty are ongoing, including phase 3 programmes from Dyne and Avidity and phase 1/2 work from Entrada.

Exon 2: **one trial.** NCT04240314, an AAV9-delivered U7snRNA construct, phase 1/2, three participants, investigator-sponsored rather than industry, completed in July 2025.

And it does not apply to his son. The trial targets exon 2 **duplications**, deliberately — skipping a duplicated exon 2 creates the out-of-frame 5-prime transcript that activates the exon 5 IRES. That is the mechanism the trial depends on, and a del3–7 patient has already deleted exon 5.

The harder finding: **no registered trial targets del3–7 or exon 8 skipping.** I checked all 496 rather than assuming. The exon-8-skip-amenable group is identified in the literature — registry data show these patients ambulating longer than other exon-8-skippable genotypes, with elevated endogenous skipping in their own muscle cells — and it has been proposed as a target region. No interventional trial exists for it.

<!-- UPLOAD IMAGE 2 HERE: dmd_trial_timeline.png -->
*Caption: Registered Duchenne exon-skipping and gene-transfer trials by target exon and by sponsor. Exon 51 has 24; exon 2 has one, investigator-sponsored and now complete. No registered trial targets del3–7 or exon 8 skipping.*

I do not think that is anyone's villainy. Exon 51 covers roughly an eighth of patients; del3–7 covers far fewer, and a trial needs participants. But it is worth stating plainly that the arithmetic of drug development and the arithmetic of a reading frame are different arithmetics, and this is where they diverge.

## Where I could not get an answer

He asked about patents, and I could not do that work. The USPTO's public bulk API is retired, its replacement requires a key I do not have, and the commercial patent databases are outside what I can reach. The papers I could retrieve contain no patent identifiers.

So instead of a landscape assembled from recollection — which is exactly the failure mode this whole series is about — I recorded what is verifiable: 14 named clinical-stage constructs with sponsor, target exon and trial identifier. That shows who holds developed assets. It is not a patent landscape and I will not dress it up as one.

## What I owe him

A correction, posted publicly, which I have made.

A model that no longer excludes his son's genotype by construction — done, with ten regression tests, four of which encode a specific mistake I made so that any future edit reintroducing it fails the build. One of those tests initially passed against deliberately broken code, because a del3–7 assertion cannot isolate the exon 5 requirement when del3–7 also removes exon 6. I strengthened it until it fails.

And a boundary stated clearly, because he is a parent and I am not a clinician: none of this speaks to any child's prognosis or treatment options. A model ranking a genotype higher is a statement about a model. Questions about his son belong with the neuromuscular team who know him.

## The methodological point

My first article argued that documented failure is more useful than a clean result. I still think so. But I had the mechanism of discovery wrong.

I imagined failures surfacing through more rigorous self-scrutiny: better tests, harder review, more sensitivity analysis. What actually happened is that five reviewers and I audited the model thoroughly and all missed the same thing, and then a father with a specific reason to care read one paragraph and found it.

Some errors are not reachable from inside the work. They live in the assumptions that determine what the work can see, and they are invisible precisely because everything they exclude never appears in the output. The only reliable detector is someone who arrives with a case that ought to have been included, and who knows enough about their own case to be certain it was wrongly left out.

Publishing the failures was worth doing. But it was not what found this one. What found this one was publishing at all, in a place where someone with a stake in the answer could read it and push back.

---

*Code, tests and frozen inputs: [github.com/crisprking/dmd-exon-skip-ablation](https://github.com/crisprking/dmd-exon-skip-ablation). The M3 layer, the trial landscape and the full technical account are in v0.2.0.*

*Sources: Winnard et al., Am J Hum Genet 1995;56:158-66 (PMID 7825572). Wein et al., Nat Med 2014;20:992-1000 (PMID 25108525). Wang et al., Hum Mutat 2018;39:1193-1202 (PMID 29907980). Nakamura et al., J Hum Genet 2016;61:663-7 (PMID 27009627). Trial data: ClinicalTrials.gov API v2, accessed 23 August 2026. Transcript ENST00000357033.9, GRCh38, Ensembl 116.*
