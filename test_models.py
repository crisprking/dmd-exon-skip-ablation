"""Tests for the DMD targetability models.

Run: python -m pytest test_models.py -q     (or: python test_models.py)

Every test here corresponds to a claim made in README.md or RESEARCH_PLAN.md.
Three of them exist because an earlier version of this code got the answer wrong:
test_competition_rank_skips_after_ties (dense ranking was mislabelled as
competition ranking), test_whole_cds_deletion_is_not_viable (the frame rule was
applied to null alleles), and test_m1_requires_adjacency (non-local skips were
counted as rescues).
"""
import collections
import itertools
import os
import random
import csv
import json
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import dmd_frame_analysis as A
import run_all as R

SNAP, L, COORDS = R.load_frozen()
ESSENTIAL = R.essential_set(L)
M0, M1, M2, INTERVALS = R.all_models(L)


# ------------------------------------------------------------- input integrity
def test_frozen_input_matches_expected_transcript():
    assert SNAP['transcript'] == 'ENST00000357033'
    assert SNAP['assembly'] == 'GRCh38'
    assert len(L) == 79
    assert sum(L.values()) == A.CDS_EXPECTED == 11058
    assert SNAP['translation_length'] == A.AA_EXPECTED == 3685


def test_cds_length_is_divisible_by_three():
    """The reason the frame rule breaks on whole-gene deletions."""
    assert sum(L.values()) % 3 == 0


# --------------------------------------------------------------------- ranking
def test_competition_rank_skips_after_ties():
    """Competition ranking is 1,2,2,4,4 -- not dense 1,2,2,3,3."""
    counts = {f'x{i}': v for i, v in enumerate([53, 52, 52, 51, 51, 50, 49])}
    ranks, n_ranked, n_tiers = A.competition_rank(counts)
    assert [ranks[f'x{i}'] for i in range(7)] == [1, 2, 2, 4, 4, 6, 7]
    assert (n_ranked, n_tiers) == (7, 5)


def test_dense_rank_differs_from_competition_rank():
    counts = {f'x{i}': v for i, v in enumerate([53, 52, 52, 51, 51])}
    assert [A.dense_rank(counts)[f'x{i}'] for i in range(5)] == [1, 2, 2, 3, 3]


def test_zero_count_exons_are_unranked():
    """40 of 79 exons have length divisible by 3 and can never restore frame."""
    ranks, n_ranked, _ = A.competition_rank(M0)
    unrankable = [e for e in L if M0[e] == 0]
    assert len(unrankable) == 40
    assert n_ranked == 39
    assert all(e not in ranks for e in unrankable)


def test_mod3_zero_exons_never_rescue():
    for e in L:
        if L[e] % 3 == 0:
            assert M0[e] == 0 and M1[e] == 0 and M2[e] == 0


# ---------------------------------------------------------------- model layers
def test_m1_requires_adjacency():
    """A distant exon cannot repair the mutant junction."""
    assert sum(M1.values()) < sum(M0.values())
    non_local = (sum(M0.values()) - sum(M1.values())) / sum(M0.values())
    assert 0.94 < non_local < 0.95, non_local


def test_m1_is_a_subset_of_m0_per_exon():
    for e in L:
        assert M1[e] <= M0[e]


def test_m2_excludes_essential_domain_exons():
    assert ESSENTIAL, 'essential set must not be empty'
    for e in ESSENTIAL:
        assert M2[e] == 0


def test_m2_is_a_subset_of_m1_per_exon():
    for e in L:
        assert M2[e] <= M1[e]


def test_m2_applies_the_filter_to_both_sides():
    """A deletion destroying ABD1 is unrescuable however the frame is fixed."""
    ex = sorted(L)
    for a, b in itertools.combinations_with_replacement(ex, 2):
        block = [n for n in ex if a <= n <= b]
        if A.frame(L, block) == 0 or not set(block) & ESSENTIAL:
            continue
        for s in (a - 1, b + 1):
            if s in L and s not in block and A.frame(L, sorted(set(block) | {s})) == 0:
                counts = R.m2_counts(L, ESSENTIAL)
                assert counts[s] == M2[s]
                return                      # one witness is enough
    raise AssertionError('no deletion intersecting an essential domain was found')


def test_published_ranks_are_reproduced():
    """The four ranks quoted in README.md and RESEARCH_PLAN.md."""
    r0, n0, _ = A.competition_rank(M0)
    r1, n1, _ = A.competition_rank(M1)
    r2, n2, _ = A.competition_rank(M2)
    assert (n0, n1, n2) == (39, 39, 28)
    assert (r0[51], r1[51], r2[51]) == (38, 7, 4)
    assert (r0[53], r1[53], r2[53]) == (34, 7, 4)
    assert (r0[44], r1[44], r2[44]) == (31, 11, 7)
    assert (r0[45], r1[45], r2[45]) == (39, 22, 14)


def test_exons_51_and_53_are_genuinely_tied():
    """Any convention separating them asserts an ordering the data lacks."""
    assert M1[51] == M1[53] == 49
    assert M2[51] == M2[53]


# ------------------------------------------------------------ external anchor
def test_all_seven_benchmark_exon51_genotypes_rescue():
    results = A.validate_benchmark(L)
    assert len(results) == 7
    for skip, a, b, ok in results:
        assert ok, f'skip {skip} failed to rescue del{a}-{b}'


# ------------------------------------------------------------------- viability
def test_whole_cds_deletion_is_not_viable():
    """In frame by arithmetic, a null allele in biology."""
    whole = sorted(L)
    assert A.frame(L, whole) == 0
    assert not A.is_viable_product(L, whole)


def test_viability_requires_start_and_stop_exons():
    ex = sorted(L)
    assert not A.is_viable_product(L, [ex[0]])
    assert not A.is_viable_product(L, [ex[-1]])
    assert A.is_viable_product(L, [51])


def test_stratify_partitions_all_records():
    genotypes = {(1, 79): 47, (49, 51): 4, (45, 50): 2, (52, 52): 1}
    strata = A.stratify(L, genotypes, ESSENTIAL)
    assert sum(strata.values()) == sum(genotypes.values())
    assert strata['null_allele'] == 47


# ------------------------------------------------------- coordinate round-trip
def test_exon_to_genomic_round_trip_is_exact():
    for a, b in [(48, 50), (45, 50), (51, 51), (2, 7)]:
        lo = min(COORDS[n][0] for n in range(a, b + 1))
        hi = max(COORDS[n][1] for n in range(a, b + 1))
        hits = sorted(n for n, (s, e) in COORDS.items() if not (e < lo or s > hi))
        assert hits == list(range(a, b + 1)), (a, b, hits)


# -------------------------------------------------------------- domain mapping
def test_span_assignment_catches_boundary_straddling_exons():
    """Exons 8 and 69 cross a domain boundary; endpoint assignment misses them."""
    assert len(R.domains_touched(L, 8)) > 1
    assert len(R.domains_touched(L, 69)) > 1
    assert 8 in ESSENTIAL and 69 in ESSENTIAL


def test_sensitivity_leaves_clinical_target_ranks_stable():
    """The trajectory must not depend on one hand-picked essential-domain mask."""
    rows = R.write_sensitivity(L, path=os.devnull)
    by_def = collections.defaultdict(dict)
    for r in rows:
        by_def[r['definition']][r['exon']] = r['competition_rank']
    for name, ranks in by_def.items():
        if name.startswith('D:'):
            continue                        # D is M1 by construction
        for e in (51, 53, 44):
            assert ranks[e] <= 8, (name, e, ranks[e])


def _archived_genotypes(archive):
    """Genotype -> record count, read from the frozen release archive."""
    genotypes = {}
    with open(os.path.join(archive, 'clinvar_pilot_strata.csv')) as fh:
        for row in csv.DictReader(fh):
            span = row['deletion'].replace('del', '')
            a, b = (span.split('-') + [span])[:2] if '-' in span else (span, span)
            genotypes[(int(a), int(b))] = int(row['n_records'])
    return genotypes


def test_bootstrap_population_is_the_amenable_records_only():
    """The panel asks a conditional question, so it must resample the right set.

    An earlier version built the population from all 85 mapped genotypes and
    filtered for amenability inside each replicate, which resamples a different
    set than the figure claims and conflates two sources of variation: how many
    amenable records you happen to draw, and which ones.
    """
    import clinvar_pilot as C
    archive = os.path.join(HERE, 'v0.1.0-clinvar-archive')
    if not os.path.isdir(archive):
        return
    genotypes = _archived_genotypes(archive)
    essential = R.essential_set(L)
    amenable = sum(c for (a, b), c in genotypes.items()
                   if C.classify(L, essential, a, b)[0] == 'skip_amenable')
    manifest = json.load(open(os.path.join(archive, 'MANIFEST.json')))
    assert amenable == manifest['strata']['skip_amenable'] == 9, (
        f'expected 9 skip-amenable records, classifier gives {amenable}')

    # Assert on the population directly. A "were any replicates empty?" check does
    # not discriminate: resampling all 85 records still yields amenable draws
    # almost every time, so that version of this test passed on the broken code.
    seen = {}
    real_choice = random.choice

    def spy(seq):
        seen['n'] = len(seq)
        seen['items'] = set(seq)
        return real_choice(seq)

    random.choice = spy
    try:
        C.bootstrap_top_rank(genotypes, L, essential, n=5)
    finally:
        random.choice = real_choice
    assert seen.get('n') == amenable, (
        f'bootstrap resamples a population of {seen.get("n")}, but the figure says '
        f'it resamples the {amenable} skip-amenable records')
    for (a, b) in seen['items']:
        assert C.classify(L, essential, a, b)[0] == 'skip_amenable', (
            f'non-amenable genotype del{a}-{b} is in the bootstrap population')


def test_bootstrap_is_invariant_to_input_ordering():
    """Same records + same seed must give the same figure, whatever order NCBI returns.

    Expanding a dict into a population preserves insertion order, so an unsorted
    expansion makes the seeded result depend on API record ordering rather than
    on the data. The population is therefore built in sorted genotype order.
    """
    import clinvar_pilot as C
    archive = os.path.join(HERE, 'v0.1.0-clinvar-archive')
    if not os.path.isdir(archive):
        return
    genotypes = _archived_genotypes(archive)
    essential = R.essential_set(L)
    forward, _, tie_a = C.bootstrap_top_rank(genotypes, L, essential, n=300)
    shuffled = dict(reversed(list(genotypes.items())))
    reverse, _, tie_b = C.bootstrap_top_rank(shuffled, L, essential, n=300)
    assert forward == reverse, (
        'bootstrap result depends on input dict ordering; sort the genotype '
        'population before expanding it')
    assert tie_a == tie_b


def test_bootstrap_counts_shared_top_rank_not_fractional_credit():
    """The axis says "shares top rank", so every co-leader must be counted whole.

    Fractional tie splitting (1/len(leaders)) is a different quantity and would
    make the bars sum to 100, hiding how often no single winner exists.
    """
    import clinvar_pilot as C
    archive = os.path.join(HERE, 'v0.1.0-clinvar-archive')
    if not os.path.isdir(archive):
        return
    genotypes = _archived_genotypes(archive)
    pct, usable, tie = C.bootstrap_top_rank(genotypes, L, R.essential_set(L))
    assert tie > 0, 'expected ties at this sample size; tie rate reported as zero'
    total = sum(pct.values())
    assert total > 100.5, (
        f'bootstrap percentages sum to {total:.1f}, which indicates fractional '
        f'tie credit rather than counting every exon that shares the top rank')
    # and the sum must be consistent with the reported tie rate: with t% of
    # replicates having >= 2 leaders, the total exceeds 100 by at least t.
    assert total >= 100 + tie - 1e-6, (
        f'sum {total:.1f} is inconsistent with a {tie:.1f}% tie rate')


if __name__ == '__main__':
    fns = [(k, v) for k, v in sorted(globals().items()) if k.startswith('test_')]
    failed = 0
    for name, fn in fns:
        try:
            fn()
            print(f'PASS  {name}')
        except AssertionError as exc:
            failed += 1
            print(f'FAIL  {name}: {exc}')
    print(f'\n{len(fns) - failed}/{len(fns)} passed')
    sys.exit(1 if failed else 0)
