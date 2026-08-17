# From modulo-3 arithmetic to therapeutic targetability in Duchenne muscular dystrophy

A layered model of why particular *DMD* exons became exon-skipping drug targets,
built from public data. **This version corrects a substantive modelling error in
the first draft**; the error and its correction are the scientific content.

## The seed concept

A useful rule in dystrophin genetics is that out-of-frame *DMD* deletions usually
produce Duchenne muscular dystrophy, whereas in-frame deletions more often produce
the milder and highly variable Becker phenotype. The rule has important exceptions —
a registry cohort of 342 Duchenne and 60 Becker patients found reading-frame-rule
exceptions in 13% of deletion cases (PMID 33238405) — but it underlies therapeutic
exon skipping: skipping an additional exon can sometimes restore the reading frame,
deliberately removing *more* sequence so the total returns to a multiple of three.

## M0: the naive null (what the first draft published as a finding)

Take every out-of-frame contiguous deletion of exons [a,b]. Ask which exon
anywhere in the transcript has a length that, added to the deleted total, makes
it divisible by three. Rank exons by how many deletions they "rescue."

Under M0 the four exons with approved or Phase 3 drugs rank near the
**bottom**, and the top hits are terminal exons 1, 2, 75 and 76.

**M0 is wrong, and its ranking is an artifact.** Two independent checks:

1. **94.3% of the skip/deletion pairs it counts are non-local.** Of 20,414
   relationships, only 1,164 survive the requirement that the skipped exon
   border the deletion. Skipping exon 76 does not repair a deletion of exon 2
   seventy-four exons upstream — translation is already out of frame throughout
   the intervening sequence. For exon 51 specifically, 85% of its M0 count
   comes from impossible skips.
2. **Within a frame class, M0 rank is explained by combinatorial position,
   not biology.** Correlating each exon's rescue count against the number of
   deletion intervals that simply *do not contain* it gives r = 0.988 for
   exons with length ≡ 1 (mod 3) and r = 0.991 for ≡ 2 (mod 3). A terminal exon
   can be appended to almost every deletion elsewhere; a central exon lies
   inside most intervals and is therefore ineligible. The model was measuring
   transcript geometry.

M0 is retained in the code and the figure as an explicitly labelled null.

## M1: local splice restoration

Require the skipped exon to be *a-1* or *b+1*, so the spliceosome joins the exon
before the deletion to the exon after it and the mutant junction is genuinely
repaired. Nothing else changes — same transcript, same 1,651 out-of-frame
deletions, same arithmetic.

| Exon | Drug | M0 rank | M1 rank | M2 rank | Domain |
|---|---|---|---|---|---|
| 51 | eteplirsen | 38 / 39 | **7 / 39** | 4 / 28 | central rod |
| 53 | golodirsen, viltolarsen | 34 / 39 | **7 / 39** | 4 / 28 | central rod |
| 44 | delpacibart zotadirsen (Phase 3) | 31 / 39 | **11 / 39** | 7 / 28 | central rod |
| 45 | casimersen | 39 / 39 | **22 / 39** | 14 / 28 | central rod |

Standard competition ranking ("1224": ties share the best position, the next rank
is skipped) among the 39 exons with a non-zero count. Two earlier corrections
apply here. First, the very first draft reported these ranks "of 79"; the other 40
exons have lengths divisible by three, can never restore frame, and are unranked.
Second, an intermediate draft reported *dense* ranks (1223) while calling them
competition ranks, which understated every position — exon 45 appeared as 13/39
rather than 22/39. Both are corrected above. M1 has only 19 distinct count values
across 39 exons, so ties are common and exons 51 and 53 genuinely share rank 7.

**The local-splice constraint sharply elevates three of the four clinically
pursued exons, using sequence alone and no clinical input; exon 45 remains the
major residual at 22 of 39.** Exon 45 remains
the interesting residual. A pre-specified M3 hypothesis is that its amenable deletions
are disproportionately common in patients despite its modest theoretical rescue
breadth — the exon 45-55 region is the major deletion hotspot in *DMD*. That is a
prediction recorded before the patient-frequency layer exists, not a result.

## Validation against the exon-51 literature benchmark

The first draft checked four deletions against exon 51. The published
exon-51-skipping literature
enumerates seven amenable genotypes, and M1 reproduces **all seven**:
del45-50, del47-50, del48-50, del49-50, del50, del52, del52-63. Two of these
(del45-50, del52-63) were absent from the first draft's check.

## What the main figure shows

![DMD targetability ablation across M0, M1 and M2](dmd_rank_trajectory.png)

`dmd_rank_trajectory.png` shows the same four clinically developed target exons
across M0, M1 and M2. The left panel tracks competition rank; the right panel
tracks the number of deletion intervals each model counts as rescuable. Relative
position improves even as counted rescue breadth collapses, which is the point of
the ablation: the constraints remove biologically invalid possibilities rather
than creating new rescue capacity.

M0 and M1 both have 39 rankable exons, so the large M0 to M1 rank improvement
cannot be explained by a shrinking candidate pool. M2 reduces the rankable set to
28 once essential-domain preservation is applied.

`dmd_model2_reality_check.png` is the second figure: the left panel stratifies the
ClinVar records, the right panel shows the conditional bootstrap over the nine
skip-amenable records. It regenerates with `python run_all.py --clinvar`, which
queries live NCBI; the record-level evidence behind the published version is
frozen in `v0.1.0-clinvar-archive/`.

### Domain annotation, and two errors it corrected

Domains are assigned by the residue span each exon touches: ABD1 at residues
1-246, central rod 247-3045, cysteine-rich 3080-3360, C-terminal 3361-3685. The
first draft shaded 55-75% of the protein and labelled it "central rod domain" —
that band is actually the exon 45-55 *deletion hotspot*, while the true rod spans
6.7% to 82.6%. Conflating deletion epidemiology with domain architecture was one
error. The first draft also placed exons 75 and 76 in the
cysteine-rich/dystroglycan-binding region; at 97.7% and 98.8% of the protein they
are in the C-terminal domain, which tolerates partial loss far better than the
cysteine-rich region does.

## Honest limits

- **Uniform deletion weighting.** All 1,651 intervals count equally. Real
  deletions cluster in two hotspots (roughly exons 45-55 and 2-20), so the
  ranking is not a patient-reach estimate.
- **Patient-frequency weighting is a replication target, not a novelty claim.**
  Estimating exon-skipping applicability from mutation databases has been done
  since Aartsma-Rus and colleagues (2009), and again in TREAT-NMD and UMD-DMD
  analyses. Reproducing those rankings is the correct next step; failing to
  reproduce them would mean debugging, not discovery.
- **Transcriptome-wide screening also has precedent** (CRISPR-SKIP and
  subsequent base-editing exon-skipping work included genome-scale targetability
  estimates). The first draft's claim that this "has not been published in this
  form" is withdrawn.
- **In frame ≠ Becker.** The reading-frame rule has real exceptions; registry
  analyses report them in roughly 13% of deletion cases. M1 predicts frame
  restoration, not phenotype.
- **Single-exon skips only.** Multi-exon strategies (e.g. exons 45-55) would
  increase central-rod rescue capacity.
- **No spliceability model.** Splice-site strength and exonic splicing enhancer
  architecture determine whether a skip is achievable at all.
- **Domains by residue position, not sequence annotation.** Boundaries are
  literature values, not mapped from InterPro/Pfam onto exon coordinates.

## Where this goes next, in order

1. **Patient reach (M3).** Replace uniform intervals with observed
   deletion frequencies from a public registry, and check the result against
   published applicability estimates. Prediction: exon 45 rises sharply, because
   its amenable genotypes sit in the major hotspot.
2. **Structural viability of the product (M4).** Build each post-skip CDS,
   translate it, and score whether the junction preserves spectrin-repeat
   architecture. An in-frame deletion can yield a coherent hybrid repeat or a
   broken fractional one, and eDystrophin-style annotation makes this testable.
3. **Naturally occurring skip-equivalent deletions as ground truth.** For each
   proposed product, find humans who already carry approximately that protein
   and read their phenotype. This turns "does frame restore?" into "what
   phenotype does this restored frame produce?"
4. **Ablation.** Report how target rank moves across M0 → M1 → M2 → M3. The
   rank trajectory of exons 44, 45, 51 and 53 is the central result.

## Files

Run the complete core analysis offline with one command:

```
python run_all.py
```

That regenerates every M0-M2 table and the main-text figure from the frozen,
checksummed transcript snapshot, contacting no network. The optional ClinVar stress
test is network-dependent, and refreshing the snapshot re-queries Ensembl:

```
python run_all.py --clinvar       # live NCBI query; ClinVar changes over time
python run_all.py --refresh       # re-fetch Ensembl, rewrite the frozen input
```

The ClinVar outputs committed at v0.1.0 are the exact evidence behind the published
numbers. Re-running `--clinvar` later queries a different corpus and will not
necessarily reproduce them; that is a property of the archive, not a bug.

- `inputs/ENST00000357033_GRCh38.json` — frozen transcript snapshot (exon lengths
  and GRCh38 coordinates), checksummed in `inputs/SHA256SUMS`. Default execution
  reads this and contacts no API.
- `setup_release.py` — fills the author/repository placeholders and runs the
  release gate (checksums, offline pipeline, both suites, CRLF scan). Run
  `--check-only` to audit without editing.
- `publish.sh` — gate, commit, tag `v0.1.0`, push, and print the remaining
  publication steps.
- `kaggle_runner.py` — paste into a Kaggle notebook to clone, verify, run and
  display the figures. Optional token-based push-back is documented but
  commented out.
- `run_all.py` — pipeline: M0/M1/M2 scoring, competition ranking, exon-51 benchmark,
  M2 sensitivity analysis, figure generation
- `dmd_frame_analysis.py` — model definitions: rescue maps, ranking, viability
  precondition, stratification
- `figures.py` — figure code, with tied series labelled jointly
- `model2_ranks.csv` — all 79 exons: counts and both ranking conventions for M0-M2
- `m2_sensitivity.csv` — ranks under five sensitivity settings: four
  domain-preservation specifications plus the no-exclusion M1 control
- `clinvar_record_provenance.csv` — 280 ClinVar records with coordinates, mapping
  status and exclusion reason
- `clinvar_pilot_strata.csv` — genotype-level strata
- `dmd_rank_trajectory.png` — main-text ablation figure
- `dmd_model2_reality_check.png` — ClinVar data-source figure
- `RESEARCH_PLAN.md` — technical notebook: full architecture, corrections,
  sensitivity analysis, next steps

## Provenance of the correction

The adjacency error was identified by external review of the first draft. Both
the 94.3% non-local share and the rank movement were independently recomputed
here before the model was changed; the reported figures are this analysis's own.
Two further errors — the "of 79" rank denominator and the mislabelled central rod
— were found during that recomputation and are corrected above.
