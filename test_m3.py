"""Regression tests for the M3 alternative-initiation layer.

Every test here encodes a mistake that was actually made and corrected, so a
future edit that reintroduces it fails the build.
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import alt_initiation as AI
import run_all as R

SNAP, L, COORDS = R.load_frozen()
ESS = R.essential_set(L)
ALL = sorted(L)


def _del(a, b):
    return [n for n in ALL if a <= n <= b]


def test_del3_7_is_out_of_frame():
    """The genotype that prompted this layer. 556 bp, not divisible by 3."""
    assert sum(L[n] for n in _del(3, 7)) == 556
    assert sum(L[n] for n in _del(3, 7)) % 3 == 1


def test_both_candidate_skips_restore_frame():
    base = sum(L[n] for n in _del(3, 7))
    assert (base + L[2]) % 3 == 0 and base + L[2] == 618
    assert (base + L[8]) % 3 == 0 and base + L[8] == 738


def test_del3_7_deletes_exon_5():
    """Why the exon 5 IRES cannot be the del3-7 mechanism.

    An earlier public reply asserted the exon 5 IRES explained del3-7. It cannot:
    exon 5 is inside the deletion. Winnard 1995 (PMID 7825572) reports initiation
    at a start codon in exon 8 for this genotype instead.
    """
    assert 5 in _del(3, 7)
    assert 8 not in _del(3, 7)
    usable = AI.surviving_initiation_sites(_del(3, 7), [])
    assert 'exon6_ires' not in usable, (
        'exon6_ires requires exons 5-6 retained; del3-7 removes both')


def test_exon6_ires_requires_exons_5_and_6():
    """Both exons must be retained, and each half of that is tested separately.

    A del3-7 assertion cannot discriminate here: it removes exon 6 as well, so
    the site is unusable even if the exon 5 requirement were dropped. Deleting
    exon 5 alone is the case that isolates the exon 5 half of the rule.
    """
    assert AI.surviving_initiation_sites([2], []) == ['exon6_ires', 'exon8_start']
    # exon 5 deleted, exon 6 retained -> IRES gone, isolates the exon 5 clause
    assert 'exon6_ires' not in AI.surviving_initiation_sites([5], []), (
        'deleting exon 5 must disable exon6_ires even though exon 6 survives')
    assert AI.INITIATION_SITES['exon6_ires'][1] == (5, 6), (
        'exon6_ires must require BOTH exons 5 and 6; got '
        f'{AI.INITIATION_SITES["exon6_ires"][1]}')
    # exon 6 deleted, exon 5 retained -> also gone
    assert 'exon6_ires' not in AI.surviving_initiation_sites([6], [])


def test_initiation_site_must_be_downstream_of_the_lesion():
    """An upstream restart says nothing about tolerating downstream loss."""
    assert AI.surviving_initiation_sites([12], []) == []
    assert 'exon8_start' not in AI.surviving_initiation_sites([9, 10], [])


def test_m3_never_relaxes_the_c_terminal_veto():
    """No analogous mechanism is documented in the C-terminal region."""
    for a, b in ((63, 68), (64, 67), (65, 66)):
        ok, why = AI.m3_rescues(L, _del(a, b), a - 1, ESS)
        assert not ok, f'M3 wrongly rescued del{a}-{b}: {why}'
        assert 'C-terminal' in why


def test_m3_recovers_del3_7_under_canonical_truncation():
    """Frame is restored and exon 1 survives, so no restart is needed.

    Two earlier drafts of M3 required a surviving restart site and therefore
    rejected del3-7 + skip 8. Tracing the protein product showed the canonical
    start is intact in that case.
    """
    for skip in (2, 8):
        ok, why = AI.m3_rescues(L, _del(3, 7), skip, ESS)
        assert ok, f'del3-7 + skip {skip} should be M3-viable'
        assert why == 'canonical_truncated', why


def test_m3_does_not_touch_genotypes_m2_already_accepted():
    ok, why = AI.m3_rescues(L, _del(48, 50), 51, ESS)
    assert not ok and why == 'not vetoed by M2'


def test_m3_counts_match_recorded_totals():
    """M2 542, M3 677, of 1164 M1-accepted relationships."""
    m1 = m2 = m3 = 0
    for a, b in itertools.combinations_with_replacement(ALL, 2):
        blk = _del(a, b)
        if sum(L[n] for n in blk) % 3 == 0:
            continue
        for skip in (a - 1, b + 1):
            if skip not in L or skip in blk:
                continue
            if (sum(L[n] for n in blk) + L[skip]) % 3 != 0:
                continue
            m1 += 1
            touched = (set(blk) | {skip}) & set(ESS)
            if not touched:
                m2 += 1
                m3 += 1
            elif AI.m3_rescues(L, blk, skip, ESS)[0]:
                m3 += 1
    assert (m1, m2, m3) == (1164, 542, 677), (m1, m2, m3)


def test_m3_expands_the_pool_rather_than_shrinking_it():
    """Guards the claim that M3's enrichment is not a shrinkage artifact."""
    import collections
    c = collections.Counter()
    for a, b in itertools.combinations_with_replacement(ALL, 2):
        blk = _del(a, b)
        if sum(L[n] for n in blk) % 3 == 0:
            continue
        for skip in (a - 1, b + 1):
            if skip not in L or skip in blk:
                continue
            if (sum(L[n] for n in blk) + L[skip]) % 3 != 0:
                continue
            touched = (set(blk) | {skip}) & set(ESS)
            if not touched or AI.m3_rescues(L, blk, skip, ESS)[0]:
                c[skip] += 1
    rankable = len([v for v in c.values() if v > 0])
    assert rankable == 33, rankable
    vals = sorted({v for v in c.values() if v > 0}, reverse=True)
    rank = {e: vals.index(v) + 1 for e, v in c.items() if v > 0}
    assert (rank[51], rank[53], rank[44], rank[45]) == (3, 3, 6, 11)


if __name__ == '__main__':
    fns = [(n, f) for n, f in sorted(globals().items()) if n.startswith('test_')]
    bad = 0
    for n, f in fns:
        try:
            f()
            print(f'PASS {n}')
        except AssertionError as e:
            bad += 1
            print(f'FAIL {n}: {e}')
    print(f'{len(fns) - bad}/{len(fns)} passed')
    sys.exit(1 if bad else 0)
