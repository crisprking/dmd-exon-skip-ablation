#!/usr/bin/env python
"""Regenerate every table and figure in this project from a frozen input.

    python run_all.py              # offline: reads inputs/ENST00000357033_GRCh38.json
    python run_all.py --refresh    # re-fetch from Ensembl, rewrite the frozen input

Default execution contacts no network. The frozen snapshot is checksummed in
inputs/SHA256SUMS; --refresh is the only path that mutates it.

Outputs (all under this directory):
    model2_ranks.csv                  M0/M1/M2 counts and both ranking conventions
    m2_sensitivity.csv                ranks under five essential-domain definitions
    clinvar_record_provenance.csv     one row per ClinVar record (needs --clinvar)
    clinvar_pilot_strata.csv          genotype-level strata (needs --clinvar)
    dmd_rank_trajectory.png           main-text ablation figure
    dmd_model2_reality_check.png      ClinVar data-source figure (needs --clinvar)
"""
import argparse, collections, csv, hashlib, itertools, json, os, sys

# Byte-level checksums are part of this project's integrity model, so CSV line
# endings must not depend on the platform. Python's csv module defaults to CRLF.
LF = '\n'


HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)          # importable however the script is invoked

import dmd_frame_analysis as A
FROZEN = os.path.join(HERE, 'inputs', 'ENST00000357033_GRCh38.json')
SUMS = os.path.join(HERE, 'inputs', 'SHA256SUMS')

DOMAINS = A.DOMAINS
ESSENTIAL_DOMAINS = ('ABD1 (actin-binding)', 'Cysteine-rich')


# ----------------------------------------------------------------- input
def load_frozen(path=FROZEN, verify=True):
    """Read the pinned transcript snapshot and check it against SHA256SUMS."""
    if verify and os.path.exists(SUMS):
        want = open(SUMS).read().split()[0]
        got = hashlib.sha256(open(path, 'rb').read()).hexdigest()
        if want != got:
            raise SystemExit(f'frozen input checksum mismatch\n  expected {want}\n  got      {got}')
    snap = json.load(open(path))
    lengths = {int(k): v for k, v in snap['coding_exon_lengths'].items()}
    coords = {int(k): tuple(v) for k, v in snap['coding_exon_coords_grch38'].items()}
    assert sum(lengths.values()) == A.CDS_EXPECTED, sum(lengths.values())
    assert snap['translation_length'] == A.AA_EXPECTED
    return snap, lengths, coords


def ensembl_release():
    """Annotation release behind the REST endpoint, or None if unreachable.

    Pinning the transcript version (ENST00000357033.9) is not the same as pinning
    the annotation release it came from; both are needed for provenance.
    """
    try:
        info = A.get(f'{A.ENSEMBL}/info/software?content-type=application/json')
        return info.get('release')
    except Exception:
        return None


def refresh_frozen(path=FROZEN):
    """Re-fetch from Ensembl and rewrite the frozen input plus its checksum."""
    tx, lengths = A.coding_exons()
    cs, ce = tx['Translation']['start'], tx['Translation']['end']
    ordered = sorted(tx['Exon'], key=lambda e: e['start'], reverse=(tx['strand'] == -1))
    coords, n = {}, 0
    for e in ordered:
        if max(0, min(e['end'], ce) - max(e['start'], cs) + 1) > 0:
            n += 1
            coords[n] = (e['start'], e['end'])
    snap = {'transcript': tx['id'], 'version': tx.get('version'),
            'assembly': tx.get('assembly_name', 'GRCh38'),
            'ensembl_release': ensembl_release(),
            'retrieved': __import__('datetime').date.today().isoformat(),
            'translation_length': tx['Translation']['length'],
            'cds_start': cs, 'cds_end': ce, 'strand': tx['strand'],
            'coding_exon_lengths': {str(k): v for k, v in sorted(lengths.items())},
            'coding_exon_coords_grch38': {str(k): list(v) for k, v in sorted(coords.items())}}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(snap, fh, indent=1, sort_keys=True)
    digest = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    with open(SUMS, 'w') as fh:
        fh.write(f'{digest}  {os.path.basename(path)}\n')
    print(f'refreshed {path}\n  sha256 {digest}')


# ------------------------------------------------------- residues, domains
def residue_span(lengths, n):
    """(first, last) residue index spanned by exon n, 1-based."""
    before = sum(L for k, L in sorted(lengths.items()) if k < n)
    return before / 3 + 1, (before + lengths[n]) / 3


def domains_touched(lengths, n, boundaries=DOMAINS):
    """Every domain the exon's residue span overlaps.

    Assignment by full span rather than by endpoint: five DMD exons straddle a
    boundary, and endpoint assignment silently picks one side. Exon 8 spans
    ABD1 into the rod; exon 69 spans cysteine-rich into the C-terminus.
    """
    s, e = residue_span(lengths, n)
    return {k for k, (a, b) in boundaries.items() if not (e < a or s > b)}


def essential_set(lengths, domain_names=ESSENTIAL_DOMAINS, boundaries=DOMAINS):
    want = set(domain_names)
    return {n for n in lengths if domains_touched(lengths, n, boundaries) & want}


# ------------------------------------------------------------- M2 scoring
def m2_counts(lengths, essential):
    """M2: essential-domain preservation on BOTH sides.

    A skip is only counted when the skipped exon is outside the essential set AND
    the patient's deletion does not itself intersect it -- restoring frame in a
    transcript already missing the actin-binding domain yields no useful protein.
    """
    ex = sorted(lengths)
    counts = collections.Counter()
    for a, b in itertools.combinations_with_replacement(ex, 2):
        block = [n for n in ex if a <= n <= b]
        if A.frame(lengths, block) == 0 or set(block) & essential:
            continue
        for s in (a - 1, b + 1):
            if s not in lengths or s in block or s in essential:
                continue
            if A.frame(lengths, sorted(set(block) | {s})) == 0:
                counts[s] += 1
    return counts


def all_models(lengths):
    m0, intervals, _ = A.rescue_map(lengths, adjacent_only=False)
    m1, _, _ = A.rescue_map(lengths, adjacent_only=True)
    m2 = m2_counts(lengths, essential_set(lengths))
    return m0, m1, m2, intervals


# ------------------------------------------------------------------ tables
def write_ranks(lengths, m0, m1, m2, path='model2_ranks.csv'):
    r0, n0, _ = A.competition_rank(m0)
    r1, n1, _ = A.competition_rank(m1)
    r2, n2, _ = A.competition_rank(m2)
    d0, d1, d2 = A.dense_rank(m0), A.dense_rank(m1), A.dense_rank(m2)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator=LF)
        w.writerow(['exon', 'domain',
                    'M0_count', 'M0_competition_rank', 'M0_dense_rank',
                    'M1_count', 'M1_competition_rank', 'M1_dense_rank',
                    'M2_count', 'M2_competition_rank', 'M2_dense_rank'])
        for e in sorted(lengths):
            w.writerow([e, ';'.join(sorted(domains_touched(lengths, e))) or 'inter-domain',
                        m0[e], r0.get(e, ''), d0.get(e, ''),
                        m1[e], r1.get(e, ''), d1.get(e, ''),
                        m2[e], r2.get(e, ''), d2.get(e, '')])
    return (r0, n0), (r1, n1), (r2, n2)


def essential_set_endpoint(lengths, domain_names=ESSENTIAL_DOMAINS, boundaries=DOMAINS):
    """Essential set under ENDPOINT assignment, kept for comparison only.

    Assigns each exon to the single domain containing its final residue. This is
    the rejected alternative to domains_touched(): it misses exons that straddle a
    boundary (8 crosses ABD1 into the rod, 69 crosses cysteine-rich into the
    C-terminus), giving 13 excluded exons instead of 15. Retained so the
    endpoint-versus-span comparison is generated rather than hand-carried.
    """
    want = set(domain_names)
    out = set()
    for n in lengths:
        residue = residue_span(lengths, n)[1]
        for name, (lo, hi) in boundaries.items():
            if lo <= residue <= hi and name in want:
                out.add(n)
                break
    return out


def write_sensitivity(lengths, path='m2_sensitivity.csv'):
    """Is the trajectory an artifact of one hand-picked essential-domain mask?

    Five definitions, including the endpoint-assignment variant of A. The
    endpoint/full-span pair is the scientifically interesting one: it shows that
    adding boundary-straddling exons 8 and 69 changes the candidate set (15 vs 13
    excluded, 28 vs 30 rankable) without moving the key target ranks.
    """
    ABD1, ROD, CR, CT = DOMAINS
    variants = {
        'A: ABD1 + CR (full span, adopted)': essential_set(lengths, (ABD1, CR)),
        'A-endpoint: ABD1 + CR (endpoint assignment)':
            essential_set_endpoint(lengths, (ABD1, CR)),
        'B: ABD1 + CR + CT': essential_set(lengths, (ABD1, CR, CT)),
        'C: CR only': essential_set(lengths, (CR,)),
        'D: no exclusion (= M1)': set(),
    }
    rows = []
    for name, ess in variants.items():
        counts = m2_counts(lengths, ess)
        ranks, n_ranked, _ = A.competition_rank(counts)
        for e in (44, 45, 51, 53):
            rows.append({'definition': name, 'n_excluded': len(ess), 'n_rankable': n_ranked,
                         'exon': e, 'count': counts[e], 'competition_rank': ranks.get(e, '')})
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator=LF)
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--refresh', action='store_true', help='re-fetch from Ensembl')
    ap.add_argument('--clinvar', action='store_true', help='also fetch ClinVar and build its figure')
    args = ap.parse_args()

    os.chdir(HERE)
    if args.refresh:
        refresh_frozen()
    snap, L, COORDS = load_frozen()
    print(f"{snap['transcript']}.{snap['version']} {snap['assembly']} "
          f"(frozen {snap['retrieved']}): {len(L)} coding exons, "
          f"{sum(L.values())} bp, {snap['translation_length']} aa")

    m0, m1, m2, intervals = all_models(L)
    (r0, n0), (r1, n1), (r2, n2) = write_ranks(L, m0, m1, m2)
    print(f'out-of-frame contiguous deletions: {len(intervals)}')
    print(f'rescue relationships: M0 {sum(m0.values())}, M1 {sum(m1.values())}, M2 {sum(m2.values())}')
    print(f'\n{"exon":>5s} {"M0":>9s} {"M1":>9s} {"M2":>9s}')
    for e in (51, 53, 44, 45):
        print(f'{e:5d} {r0[e]:5d}/{n0:<3d} {r1[e]:5d}/{n1:<3d} {r2[e]:5d}/{n2:<3d}')

    print('\nExon-51 literature benchmark under M1:')
    for skip, a, b, ok in A.validate_benchmark(L):
        span = f'del{a}' if a == b else f'del{a}-{b}'
        print(f'  skip {skip} rescues {span}: {"PASS" if ok else "FAIL"}')

    rows = write_sensitivity(L)
    print('\nM2 sensitivity (competition rank):')
    for name in dict.fromkeys(r['definition'] for r in rows):
        got = {r['exon']: r['competition_rank'] for r in rows if r['definition'] == name}
        n = next(r['n_rankable'] for r in rows if r['definition'] == name)
        print(f'  {name:26s} of {n:2d}: ' + '  '.join(f'{e}->{got[e]}' for e in (51, 53, 44, 45)))

    import figures
    figures.trajectory(L, m0, m1, m2, 'dmd_rank_trajectory.png', sensitivity_rows=rows)

    # M3 (v0.2.1). These two figures were shipped as static PNGs in v0.2.0, so a
    # model change could not invalidate them. Regenerated here instead.
    import alt_initiation as AI
    import itertools
    ess = essential_set(L)
    m3 = collections.Counter()
    nterm_excluded = nterm_recovered = 0
    exons = sorted(L)
    for a, b in itertools.combinations_with_replacement(exons, 2):
        blk = [n for n in exons if a <= n <= b]
        if sum(L[n] for n in blk) % 3 == 0:
            continue
        for skip in (a - 1, b + 1):
            if skip not in L or skip in blk:
                continue
            if (sum(L[n] for n in blk) + L[skip]) % 3 != 0:
                continue
            touched = (set(blk) | {skip}) & set(ess)
            if not touched:
                m3[skip] += 1
                continue
            if all(n <= AI.ABD1_MAX_EXON for n in touched):
                nterm_excluded += 1
                if AI.m3_rescues(L, blk, skip, ess)[0]:
                    nterm_recovered += 1
                    m3[skip] += 1
    r3, n3, _ = A.competition_rank(m3)
    print('\nM3 (ABD1 tolerance): '
          f'{sum(m3.values())} relationships, {n3} rankable exons')
    print('  ' + '  '.join(f'{e}->{r3[e]}' for e in (51, 53, 44, 45)))
    with open(os.path.join(HERE, 'model3_ranks.csv'), 'w', newline='') as fh:
        # csv's default dialect terminates rows with CRLF, which .gitattributes
        # forbids for checksummed paths. Pin it, as every other writer here does.
        w = csv.writer(fh, lineterminator='\n')
        w.writerow(['exon', 'M3_count', 'M3_competition_rank'])
        for e in sorted(m3):
            w.writerow([e, m3[e], r3[e]])
    figures.m3_alternative_initiation(
        L, ess, sum(m1.values()), sum(m2.values()), sum(m3.values()),
        nterm_excluded, nterm_recovered, 'dmd_m3_alternative_initiation.png')

    trials_csv = os.path.join(HERE, 'dmd_trial_landscape.csv')
    if os.path.exists(trials_csv):
        with open(trials_csv) as fh:
            trial_rows = list(csv.DictReader(fh))
        figures.trial_landscape(trial_rows, 'dmd_trial_timeline.png')
        print(f'wrote dmd_trial_timeline.png from {len(trial_rows)} trial records')
    else:
        print('dmd_trial_landscape.csv absent; skipping trial figure')

    print('\nwrote model2_ranks.csv, model3_ranks.csv, m2_sensitivity.csv, '
          'dmd_rank_trajectory.png, dmd_m3_alternative_initiation.png')
    if args.clinvar:
        import clinvar_pilot
        clinvar_pilot.main(L, COORDS, essential_set(L))
