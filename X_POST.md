# X / Twitter post

## Thread (7 posts)

**1/**
A classic rule in dystrophin genetics: out-of-frame *DMD* deletions usually cause
Duchenne, in-frame deletions more often cause the milder Becker. Exon-skipping drugs
exploit it — remove one additional exon, restore the frame.

I asked how far that arithmetic alone gets you in explaining which exons became drug
targets.

Not very far. 🧵

**2/**
First attempt: score every exon by how many frame-breaking deletions it could repair.

Result looked like a finding — the clinical targets ranked mid-pack, terminal exons
won.

It was a bug. My model let *any* exon be the therapeutic skip.

**3/**
You can't repair a deletion of exon 2 by skipping exon 76. Translation is already
out of frame through 74 intervening exons.

The skip must border the deletion so the spliceosome forms a real junction.

Of 20,414 rescue relationships my model counted, only 1,164 survive
that. **94.3% were impossible.**

**4/**
Fixing it inverted the result.

Exon 51: 38th → **7th** of 39
Exon 53: 34th → **7th**
Exon 44: 31st → **11th**

Adding one more constraint — the restored protein must keep its indispensable
domains — moves 51 and 53 to **4th of 28**.

[FIGURE: dmd_rank_trajectory.png]

**5/**
Important: **this is an ablation, not a prediction.**

I'm not claiming a model that would have found these targets in advance. It uses
domain biology already known, and all four exons sit in the tolerant central rod, so
some enrichment is baked in.

What it measures is how much each constraint accounts for.

**6/**
The failures were the interesting part. Five of them, three my own errors:

· non-local skips (94.3% impossible)
· naive model correlated r>0.98 with pure combinatorics
· my "competition rank" function implemented dense ranking
· whole-gene deletion is "in frame" (11,058 bp, divisible by 3) but makes no protein
· ClinVar record counts are not patient counts — 85 records mapped, 9 usable

**7/**
Unresolved: exon 45 has an approved drug and ranks 14/28 — weakest of
the four.

Hypothesis, recorded before I have the data: its genotypes are rare in theory but
common in patients. Rank by people, not combinatorics, and it should rise.

Code, tests, frozen inputs: [repo link]
Full write-up: [Substack link]

---

## Single-post version

A naive reading-frame model ranks clinically pursued DMD exon-skipping targets near
the bottom. Requiring the skipped exon to actually repair the mutant splice
junction moves exon 51 from 38th → 7th and exon 53 from
34th → 7th of 39. Adding essential-domain preservation
moves both to 4th of 28.

This is an ablation, not a retrospective claim that the model "predicted" the drugs —
it uses domain biology already known.

94.3% of the naive model's rescue relationships turned out to be
biologically impossible. Code + tests: [link]

[FIGURE: dmd_rank_trajectory.png]

---

## Posting notes

- Lead with the trajectory figure, never the ClinVar figure. ClinVar is a negative
  result about a data source and needs the article's context to land.
- The caveat in post 5 is not optional. Without it the thread reads as a claim to
  have predicted approved drugs, which is both false and the fastest route to being
  dismantled in replies.
- Do not say "patients" about the ClinVar numbers. 85 mapped records,
  9 skip-amenable records. The patient count is unknown.
- Ranks and totals in this file are checked against the pipeline by `test_docs.py`.
  Edit the numbers only by re-running it.
