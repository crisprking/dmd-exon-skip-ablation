# Release readiness

An honest assessment of what is publishable now, what is not, and why.

## Status by venue

| Venue | Ready | Blocking work |
|---|---|---|
| GitHub repository | **yes** | 3 placeholder items; see checklist |
| Substack / long-form post | **written** | `SUBSTACK_ARTICLE.md`, 2,739 words; insert two figures and the repo link |
| X / short post | **written** | `X_POST.md`, 7-post thread plus single-post version |
| Preprint (bioRxiv) | not yet | M3 needs registry data; M4 unimplemented |
| Peer-reviewed paper | no | M3 + M4 + external validation |

## What makes it publishable as a repository

- `python run_all.py` regenerates every **core, offline** table and figure from a
  checksummed frozen input, with no network access: `model2_ranks.csv`,
  `m2_sensitivity.csv` and `dmd_rank_trajectory.png`. Verified with all outbound
  sockets denied. `python run_all.py --clinvar` additionally regenerates the
  network-dependent ClinVar analysis (`clinvar_record_provenance.csv`,
  `clinvar_pilot_strata.csv`, `dmd_model2_reality_check.png`), which cannot be
  offline because it queries NCBI E-utilities live.
- `python test_models.py` runs 23 model tests and `python test_docs.py` runs
  41 documentation-consistency tests; 64/64 pass. Three model tests are regressions
  for bugs that changed the scientific conclusion. The documentation tests exist
  because hand-carried numbers drifted five times in this project's history, each
  caught by a reader rather than the repository -- they scan the shipped markdown
  and fail if any rank, denominator, total, or citation year disagrees with freshly
  computed values.
- **Verified from a clean clone.** Copying only source, docs and the frozen input
  into an empty directory, with no CSVs, figures or cache: checksum verifies,
  `python run_all.py` exits 0 with all outbound sockets denied, both test suites
  pass, and every output regenerates. This is the check that matters, because a
  reader gets exactly that directory.
- Every quantitative claim in `README.md` was independently recomputed from the
  pipeline output: CDS length, protein length, 1,651 out-of-frame deletions,
  20,414 and 1,164 rescue relationships, the 94.3% non-local share, the 40
  unrankable exons, both correlation coefficients, and all twelve published ranks.
- One external anchor: all seven canonical exon-51-amenable genotypes from the
  published skipping literature (PMID 20677099) are
  reproduced from coordinates alone.
- One external dependency (matplotlib), verified by AST scan of every module.

## What is NOT publishable, and must be said plainly in any post

1. **This is an ablation of a rule-based model, not a prediction.** M2 uses known
   dystrophin domain biology, and all four clinically developed exons sit in the
   tolerant rod region, so some enrichment is expected by construction. Anyone
   who reads it as "my model predicted the drug targets" has been misled.
2. **No patient-frequency layer exists.** M3 is specified and unbuilt. ClinVar
   record counts cannot substitute: they are variant records aggregated from heterogeneous submissions, not an
   epidemiological sample, and 46 of the 47 records mapping to the whole gene span
   more than twice the DMD footprint.
3. **The 11% skip-amenable figure is about records, not patients.** Say "9 of 85
   mapped ClinVar variant records" every time. The patient number is unknown.
4. **The essential-domain set is a modelling choice.** The result survives four
   alternative domain-preservation specifications, with a fifth no-exclusion M1
   control included in the sensitivity analysis, but it is not measured biology.
5. **No structural modelling.** Junction architecture is M4 and does not exist.
6. **Frame restoration is not phenotype.** Registry analyses report reading-frame
   rule exceptions in roughly 13% of deletion cases.

## Pre-publication checklist

Done:

- [x] MIT licence, `requirements.txt`, `.gitignore`
- [x] Two test suites, 64 passing tests (23 model, 41 documentation)
- [x] Each documentation test verified by negative control: the error it guards
      against was reintroduced into the prose and the test was confirmed to fail,
      naming the offending exon and definition. A test that has only ever seen
      correct text proves nothing.
- [x] Frozen, checksummed input; offline reproduction verified
- [x] Bootstrap resamples the population its axis names. The conditional panel
      draws from the 9 skip-amenable records only, in sorted genotype order so the
      seeded result cannot depend on the order NCBI returns records, and counts
      every exon sharing the top rank rather than splitting tie credit -- so the
      bars sum above 100% and the 32% tie rate is stated.
- [x] Line endings deterministic. Python's csv module defaults to CRLF, which made
      byte-level checksums platform-dependent and left two archived CSVs disagreeing
      with each other. All writers pass `lineterminator='\n'`, `.gitattributes` marks
      the checksummed paths `-text`, and tests fail on any CRLF in a checksummed or
      generated file.
- [x] One-command regeneration of all core analytical outputs
- [x] Obsolete figures and CSVs deleted rather than shipped
- [x] ClinVar evidence frozen for the release in `v0.1.0-clinvar-archive/` with a
      MANIFEST and its own checksums. ClinVar is a living archive: re-running
      `--clinvar` later queries a different corpus, so the software stays able to
      query today's ClinVar while the evidence behind this version is fixed.
- [x] Model naming fixed (M0-M5) and consistent across README and plan
- [x] Every README number recomputed from source

Before pushing, about twenty minutes:

- [ ] Replace the placeholder copyright holder in `LICENSE` with your name
- [ ] Fill the four `TODO` fields in `CITATION.cff` (name, ORCID, affiliation,
      repository URL)
- [ ] Decide repository name and one-sentence description
- [x] Ensembl release recorded in the frozen snapshot. `refresh_frozen()` now
      queries `https://rest.ensembl.org/info/software` and writes `ensembl_release`
      alongside the transcript version, so provenance is release 116 +
      ENST00000357033.9 + GRCh38 + retrieval date, with the checksum regenerated.
- [ ] Re-run the development-status landscape search on the day you publish, and
      update the date printed on the ClinVar figure

Optional, improves credibility:

- [x] GitHub Actions workflow running both suites on push, Python 3.11-3.13,
      including a checksum verification step (`.github/workflows/tests.yml`)
- [ ] Zenodo DOI on first release

## Files that must NOT be in the repository

Only one canonical copy of each module. No `-3`, `-4`, `_final` suffixes: the
tests import `dmd_frame_analysis`, so a numbered copy is both dead weight and a
trap. Historical versions belong in git history. Generated outputs (`*.csv`,
`*.png`, `cache/`) are reproducible from `run_all.py`; committing them is optional
but they must never be edited by hand, since `test_docs.py` and
`test_csv_agrees_with_pipeline` will fail if they drift from the code.

## The public writing is drafted, not just planned

`SUBSTACK_ARTICLE.md` (~2,739 words, ~12 min) and `X_POST.md` are in the repository
and are covered by the documentation test suite: every rank, total and percentage in
them is checked against pipeline output, the ablation caveat is required to appear in
the opening 15% of the article rather than buried, patient-versus-record language is
enforced, an explicit "not medical advice" statement plus a pointer to a clinician is
required, and any sentence claiming the model predicted the drug targets fails the
build unless it is negated in context.

Five negative controls confirm those tests bite: a wrong rank in the article table, the
caveat demoted out of the opening, the disclaimer removed, a prediction claim added to
the thread, and a stale total or impossibility share in the short post each make the
suite fail.

To publish: insert `dmd_rank_trajectory.png` as Figure 1 and
`dmd_model2_reality_check.png` in the ClinVar section, replace the two link
placeholders, and post. Lead with the trajectory figure, never ClinVar.

## Publishing

One command fills the metadata and gates the release:

```
python setup_release.py --name "Your Name" --email you@example.org \
    --affiliation "Your Institution" --orcid 0000-0000-0000-0000 \
    --repo-url https://github.com/USER/dmd-exon-skip-ablation
```

It writes LICENSE, CITATION.cff and the article's code link, then verifies both
checksum sets, runs the pipeline with outbound sockets denied, runs both suites,
scans for CRLF, and refuses to report READY while any placeholder survives --
including the non-TODO ones (a LICENSE year with no holder, the template ORCID).
`./publish.sh <repo-url>` then commits, tags and pushes, and prints the Substack,
X and M3 steps in order.

`kaggle_push.py` is the optional second cell for pushing regenerated outputs
back to GitHub from a notebook. It refuses to push unless the frozen checksums
verify and both suites pass, takes the token from a Kaggle Secret, and asserts
the token is absent from `.git/config` before finishing.

Kaggle is optional. `kaggle_runner.py` clones, verifies and runs the analysis in
a notebook, but the pipeline is ~1.5 s of CPU on 79 integers with one dependency,
so Kaggle buys convenience rather than capability.


### The repository bytes live in the tarball, not the .md artifacts

`dmd-exon-skip-ablation-v0.1.0.tar.gz` is the authoritative source for publishing.
Saving a `.md` file as a standalone artifact rewrites bare image filenames into
internal artifact-reference markers (double-brace `artifact:` syntax) — correct
for in-app rendering, wrong for
GitHub, where such a marker renders as nothing. The README's
`![...](dmd_rank_trajectory.png)` therefore survives only inside the archive.

Extract, verify, then publish:

```
tar xzf dmd-exon-skip-ablation-v0.1.0.tar.gz
cd dmd-exon-skip-ablation
shasum -a 256 -c MANIFEST.sha256      # 30 files, byte-for-byte
python setup_release.py --check-only
```

Do not copy a `.md` file out of the artifact viewer into the repository; take it
from the archive.

## Framing that is defensible

Not: "I found which DMD exon should be targeted."

Instead: *Simple reading-frame arithmetic is insufficient to model therapeutic
exon skipping. Adding biologically motivated constraints one at a time removes
identifiable failure modes and progressively recovers the exons industry actually
pursued — while revealing what sequence arithmetic still cannot explain.*

The five falsifications are the content, and three of them are errors in earlier
versions of this analysis. Reporting them is what makes the ablation credible:
each constraint is in the model because removing it demonstrably fails.
