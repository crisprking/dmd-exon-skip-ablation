"""Consistency tests: documentation must agree with pipeline output.

These exist because hand-carried numbers drifted five separate times in this
project's history -- a rank denominator, an in-frame record count, a fabricated
citation year, a mis-stated starting rank, and a stale "39, 39, 30". Every one was
caught by a reader rather than by the repository. Prose is not self-verifying, so
these tests scan the shipped documents and compare their quantitative claims
against freshly computed values.

Run: python -m pytest test_docs.py -q     (or: python test_docs.py)
"""
import collections
import csv
import hashlib
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import dmd_frame_analysis as A
import run_all as R

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ('README.md', 'RESEARCH_PLAN.md', 'RELEASE_READINESS.md',
         'SUBSTACK_ARTICLE.md', 'X_POST.md',
         # v0.2.0 additions. EXON2_IRES_FOLLOWUP.md shipped in v0.2.0 without
         # being listed here, so 41 documentation tests never read it -- exactly
         # the drift this suite exists to prevent.
         'EXON2_IRES_FOLLOWUP.md', 'SUBSTACK_ARTICLE_2.md', 'X_THREAD_2.md')
DOCS = {n: open(os.path.join(HERE, n)).read()
        for n in NAMES if os.path.exists(os.path.join(HERE, n))}

SNAP, L, COORDS = R.load_frozen()
ESSENTIAL = R.essential_set(L)
M0, M1, M2, INTERVALS = R.all_models(L)
R0, N0, _ = A.competition_rank(M0)
R1, N1, _ = A.competition_rank(M1)
R2, N2, _ = A.competition_rank(M2)

# M3 (v0.2.0). Computed here so the public writing's M3 ranks and totals are
# verified rather than merely present: without this the "of 33" denominator was
# unknown to the rank test and every M3 figure passed unchecked.
import collections as _collections
import itertools as _itertools
import alt_initiation as _AI

_M3 = _collections.Counter()
_EX = sorted(L)
for _a, _b in _itertools.combinations_with_replacement(_EX, 2):
    _blk = [_n for _n in _EX if _a <= _n <= _b]
    if sum(L[_n] for _n in _blk) % 3 == 0:
        continue
    for _sk in (_a - 1, _b + 1):
        if _sk not in L or _sk in _blk:
            continue
        if (sum(L[_n] for _n in _blk) + L[_sk]) % 3 != 0:
            continue
        _touched = (set(_blk) | {_sk}) & set(ESSENTIAL)
        if not _touched or _AI.m3_rescues(L, _blk, _sk, ESSENTIAL)[0]:
            _M3[_sk] += 1
M3 = _M3
R3, N3, _ = A.competition_rank(M3)
FOCUS = (44, 45, 51, 53)

# Documents that quote per-exon ranks. RELEASE_READINESS.md is a process
# document and deliberately carries no rank tables.
RANK_DOCS = ('README.md', 'RESEARCH_PLAN.md')


def test_no_stale_rank_denominator():
    """M2 ranks 28 exons after full-span domain assignment, not 30."""
    for name, text in DOCS.items():
        stale = re.findall(r'/ 30\b|\(30 rankable|39, 39, 30', text)
        assert not stale, f'{name} carries a stale M2 denominator: {stale}'


def test_rank_table_cells_match_pipeline():
    """Any "rank / denominator" cell for a focus exon must be correct."""
    for name in RANK_DOCS:
        text = DOCS.get(name, '')
        for row in re.findall(r'^\|\s*(\d{1,2})\s*\|([^\n]*)$', text, re.M):
            exon = int(row[0])
            if exon not in FOCUS:
                continue
            valid = {(R0[exon], N0), (R1[exon], N1), (R2[exon], N2),
                     (R3[exon], N3)}
            for cell in row[1].split('|'):
                m = re.fullmatch(r'\s*\*{0,2}(\d+) / (\d+)\*{0,2}\s*', cell)
                if not m:
                    continue
                pair = (int(m.group(1)), int(m.group(2)))
                if pair[1] in (N0, N1, N2):
                    assert pair in valid, (
                        f'{name}: exon {exon} cell "{cell.strip()}" contradicts '
                        f'computed ranks {sorted(valid)}')


def test_rank_trajectory_arrows_match_pipeline():
    """Trajectories written as "a -> b -> c" must be correct."""
    for name, text in DOCS.items():
        for exon in FOCUS:
            for found in re.findall(rf'\b{R0[exon]} -> (\d+) -> (\d+)\b', text):
                assert (int(found[0]), int(found[1])) == (R1[exon], R2[exon]), (
                    f'{name}: exon {exon} should read '
                    f'{R0[exon]} -> {R1[exon]} -> {R2[exon]}')


def test_rankable_counts_are_stated():
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    assert f'{N0}, {N1}, {N2}' in plan, (
        f'plan does not state the rankable counts {N0}, {N1}, {N2}')


def test_documented_totals_match_pipeline():
    """Relationship counts, deletion count, transcript metrics."""
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    for value, what in ((len(INTERVALS), 'out-of-frame deletions'),
                        (sum(M0.values()), 'M0 relationships'),
                        (sum(M1.values()), 'M1 relationships'),
                        (sum(L.values()), 'CDS bp'),
                        (SNAP['translation_length'], 'protein aa')):
        assert f'{value:,}' in plan or str(value) in plan, (
            f'{what} ({value:,}) absent from RESEARCH_PLAN.md')


def test_relationship_arithmetic_is_internally_consistent():
    """Any "removes N of M relationships" claim must satisfy N = M - (M2 total).

    The plan said "removes 604 of 1,164" long after the full-span domain rule
    changed the answer to 622, and every existing test passed. 604 was the
    endpoint-assignment figure; the number was not updated with the code.
    """
    removed = sum(M1.values()) - sum(M2.values())
    for name, text in DOCS.items():
        for found in re.findall(r'removes ([\d,]+) of ([\d,]+) M1 relationships', text):
            got_removed, got_total = (int(x.replace(',', '')) for x in found)
            assert got_total == sum(M1.values()), (
                f'{name}: M1 total stated as {got_total:,}, computed '
                f'{sum(M1.values()):,}')
            assert got_removed == removed, (
                f'{name}: states {got_removed} relationships removed, computed '
                f'{removed} (M1 {sum(M1.values()):,} - M2 {sum(M2.values())})')


def test_no_malformed_ordinals():
    """"31th" is not a word. Ordinals are reader-visible and easy to get wrong."""
    for name, text in DOCS.items():
        bad = [m.group() for m in re.finditer(r'\b\d*[123]th\b', text)
               if not re.fullmatch(r'1[123]th', m.group())]
        assert not bad, f'{name} contains malformed ordinals: {sorted(set(bad))}'


def test_non_local_share_matches():
    share = (sum(M0.values()) - sum(M1.values())) / sum(M0.values()) * 100
    token = f'{share:.1f}%'
    assert any(token in t for t in DOCS.values()), f'{token} not stated anywhere'


def test_csv_agrees_with_pipeline():
    path = os.path.join(HERE, 'model2_ranks.csv')
    if not os.path.exists(path):
        return
    rows = {int(r['exon']): r for r in csv.DictReader(open(path))}
    assert len(rows) == len(L)
    for e in FOCUS:
        assert int(rows[e]['M0_competition_rank']) == R0[e]
        assert int(rows[e]['M1_competition_rank']) == R1[e]
        assert int(rows[e]['M2_competition_rank']) == R2[e]
        assert int(rows[e]['M2_count']) == M2[e]


def test_no_unverified_citation_years():
    """Only PMID-anchored or access-dated years may appear.

    A "2024 UMD-DMD analysis" was once fabricated in the plan.
    """
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    for match in re.finditer(r'\b(?:19|20)\d{2}\b', plan):
        window = plan[max(0, match.start() - 220):match.end() + 220]
        assert any(k in window for k in ('PMID', 'accessed', 'frozen', 'GRCh38')), (
            f'year {match.group()} appears with no PMID or access date')


def test_ablation_framing_is_stated():
    """The "not a prediction" caveat must be present, not buried."""
    for name in ('README.md', 'RELEASE_READINESS.md'):
        text = DOCS.get(name, '')
        if not text:
            continue
        assert re.search(r'ablation|not a prediction|expected by construction',
                         text, re.I), f'{name} omits the ablation caveat'


def test_record_language_not_patient_language():
    """9 of 85 are ClinVar records; calling them patients would be an error.

    A quoted misreading that the surrounding text explicitly warns against is
    allowed; an unqualified assertion is not.
    """
    excuses = ('invites the reading', 'which is not shown', 'too easy to misread',
               'not patients', 'withdrawn', 'records, not patients')
    for name, text in DOCS.items():
        for bad in ('85 patients', '9 patients', '11% of patients',
                    '11% of DMD patients', '85 observations'):
            for hit in re.finditer(re.escape(bad), text):
                window = text[max(0, hit.start() - 300):hit.end() + 160]
                assert any(k in window for k in excuses), (
                    f'{name} uses patient language: "{bad}"')


# --------------------------------------------------- regressions for three
# document errors found by external review after the first version of this file
# existed. Each was true of the prose, checkable against the pipeline, and
# invisible to the tests as originally written.

def _skip_side_only_ranks():
    """Ranks under the one-sided (skip-candidate only) domain filter.

    Kept here rather than in run_all because it exists solely as a comparison
    against the adopted both-sides M2 filter.
    """
    import collections
    import itertools
    ex = sorted(L)
    counts = collections.Counter()
    for a, b in itertools.combinations_with_replacement(ex, 2):
        block = [n for n in ex if a <= n <= b]
        if A.frame(L, block) == 0:
            continue
        for s in (a - 1, b + 1):
            if s not in L or s in block or s in ESSENTIAL:
                continue
            if A.frame(L, sorted(set(block) | {s})) == 0:
                counts[s] += 1
    return A.competition_rank(counts)


def test_one_sided_versus_two_sided_prose_matches():
    """Any "Nth versus Mth" comparison of the two filters must be correct.

    The plan once said exon 45 moved to "14th versus 19th" when the computed
    one-sided rank was 18th.
    """
    ranks_so, n_so, _ = _skip_side_only_ranks()
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    found = re.findall(r'(\d+)th\s*\n?versus (\d+)th', plan)
    assert found, 'no one-sided/two-sided comparison found to check'
    for two_sided, one_sided in found:
        assert int(two_sided) == R2[45], (
            f'two-sided rank stated as {two_sided}, computed {R2[45]}')
        assert int(one_sided) == ranks_so[45], (
            f'one-sided rank stated as {one_sided}, computed {ranks_so[45]}')


def test_stated_essential_exon_count_matches_implementation():
    """The operational essential set is 15 exons under full-span assignment.

    The plan once described it as 13, the endpoint-assignment figure, while the
    code excluded 15.
    """
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    assert f'operational set of {len(ESSENTIAL)}' in plan, (
        f'plan does not state the operational essential set size '
        f'({len(ESSENTIAL)} exons)')
    for e in sorted(ESSENTIAL):
        assert re.search(rf'\b{e}\b', plan), f'essential exon {e} not listed in plan'


def test_top_n_claims_hold_over_sensitivity_csv():
    """Any "top N under every definition" claim must survive the actual table.

    The plan once asserted exons 51, 53 and 44 were all top-10 under every
    definition including the no-exclusion control, where exon 44 ranks 11th.
    """
    rows = R.write_sensitivity(L, path=os.devnull)
    by_def = {}
    for r in rows:
        by_def.setdefault(r['definition'], {})[r['exon']] = r['competition_rank']
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    # "top-10 under every definition" and "top 10 under every definition"
    pattern = r'top[- ]?(\d+) under every definition'
    hits = list(re.finditer(pattern, plan))
    assert hits, 'no top-N claim found to check'
    for match in hits:
        n = int(match.group(1))
        # the exons the claim covers are named in the clause leading up to it
        clause = plan[max(0, match.start() - 220):match.start()]
        clause = clause[clause.rfind('.') + 1:] if '.' in clause else clause
        claimed = {int(x) for x in re.findall(r'\b(44|45|51|53)\b', clause)}
        assert claimed, f'could not identify which exons the top-{n} claim covers'
        for exon in sorted(claimed):
            for name, ranks in by_def.items():
                assert ranks[exon] <= n, (
                    f'claim "top-{n} under every definition" covering exon '
                    f'{exon} fails under {name}: rank {ranks[exon]}')


def test_no_unscoped_universal_offline_claim():
    """"Every number regenerates offline" is false: ClinVar needs the network.

    The article said exactly that while presenting ClinVar results in the same
    piece. Any universal reproducibility claim must be scoped to the core M0-M2
    outputs or name the --clinvar exception.
    """
    # Windows must be generous: the claim and the "no network" phrase are often
    # separated by a clause and a line break. An earlier version used {0,60} and
    # silently missed the exact sentence it was written to catch.
    universal = (r'[Ee]very number.{0,140}?(?:no network|offline)',
                 r'all (?:results|numbers).{0,140}?(?:no network|offline)',
                 r'[Ee]verything.{0,140}?(?:no network|offline)',
                 r'[Rr]un everything.{0,80}?no network')
    for name, text in DOCS.items():
        for pattern in universal:
            for hit in re.finditer(pattern, text, re.S):
                # The scope must qualify the CLAIM itself. Looking at a wide
                # trailing window let "Every number ... no network. The ClinVar
                # test is separate." pass, because the following sentence supplied
                # the keyword -- but the claim as written was still false.
                claim = hit.group()
                scoped = re.search(r'\bcore\b|M0-M2|M0 to M2', claim)
                assert scoped, (
                    f'{name} makes an unscoped offline claim: "{claim[:90]}" -- '
                    f'scope it to the core M0-M2 outputs inside the sentence, not '
                    f'in a following caveat')


def test_clinvar_evidence_is_archived_for_the_release():
    """ClinVar is a living archive; the published numbers must be frozen and intact.

    Re-running --clinvar months later queries a different corpus, so the evidence
    behind the write-up ships as files. RELEASE_READINESS.md marks this a completed
    release requirement, so a missing archive is a FAILURE, not a skipped check --
    an earlier version returned early when the directory was absent, which let the
    requirement silently evaporate.

    Verifies four things beyond mere presence: every checksum, and three
    cross-table identities between the manifest, the provenance rows and the
    genotype table.
    """
    archive = os.path.join(HERE, 'v0.1.0-clinvar-archive')
    assert os.path.isdir(archive), (
        'v0.1.0 ClinVar archive missing; RELEASE_READINESS.md lists frozen ClinVar '
        'evidence as a completed release requirement')
    for required in ('clinvar_record_provenance.csv', 'clinvar_pilot_strata.csv',
                     'MANIFEST.json', 'SHA256SUMS'):
        assert os.path.exists(os.path.join(archive, required)), (
            f'release archive is missing {required}')

    # 1. every checksum in the archive's own SHA256SUMS
    for line in open(os.path.join(archive, 'SHA256SUMS')):
        if not line.strip():
            continue
        expected, name = line.split()
        got = hashlib.sha256(open(os.path.join(archive, name), 'rb').read()).hexdigest()
        assert got == expected, f'archive checksum mismatch for {name}'

    manifest = json.load(open(os.path.join(archive, 'MANIFEST.json')))
    prov = list(csv.DictReader(open(os.path.join(archive,
                                                 'clinvar_record_provenance.csv'))))
    geno = list(csv.DictReader(open(os.path.join(archive,
                                                'clinvar_pilot_strata.csv'))))
    counts = collections.Counter(r['stratum'] for r in prov)

    # 2. manifest record count and strata match the provenance table
    assert manifest['records_returned'] == len(prov), (
        f'manifest says {manifest["records_returned"]} records, archive has {len(prov)}')
    assert manifest['strata'] == dict(counts), 'manifest strata disagree with the archive'

    # 3. manifest genotype count matches the genotype table
    assert manifest['genotypes'] == len(geno), (
        f'manifest says {manifest["genotypes"]} genotypes, table has {len(geno)}')

    # 4. mapped-record count reconciles across manifest, genotype table and strata
    mapped_from_geno = sum(int(r['n_records']) for r in geno)
    mapped_from_strata = sum(v for k, v in counts.items() if not k.startswith('excluded'))
    assert manifest['records_mapped_to_contiguous_intervals'] == mapped_from_geno, (
        f'manifest mapped count {manifest["records_mapped_to_contiguous_intervals"]} '
        f'!= genotype table total {mapped_from_geno}')
    assert mapped_from_geno == mapped_from_strata, (
        f'genotype table totals {mapped_from_geno} records but the provenance strata '
        f'give {mapped_from_strata} mapped')

    # 5. stratum totals agree between the two tables
    geno_strata = collections.Counter()
    for r in geno:
        geno_strata[r['stratum']] += int(r['n_records'])
    for stratum, n in geno_strata.items():
        assert counts[stratum] == n, (
            f'stratum "{stratum}": genotype table says {n}, provenance says '
            f'{counts[stratum]}')

    # any stratum count quoted in prose must match the archived evidence
    for name, text in DOCS.items():
        for found in re.findall(r'(\d+)\s+skip-amenable', text):
            assert int(found) == counts['skip_amenable'], (
                f'{name} states {found} skip-amenable records; archive has '
                f'{counts["skip_amenable"]}')


def test_bootstrap_axis_label_matches_the_calculation():
    """The axis must describe the quantity the code computes.

    The bars previously carried fractional tie credit while the axis read
    "Bootstrap probability of top rank", which is a different quantity. The code
    now counts every co-leader whole, so the axis must say "shares top rank" and
    the caption must warn that bars sum above 100.
    """
    src = os.path.join(HERE, 'clinvar_pilot.py')
    if not os.path.exists(src):
        return
    text = open(src).read()
    assert 'shares top rank' in text, (
        'bootstrap axis label does not match the shared-top-rank calculation')
    assert not re.search(r"probability of top rank'", text), (
        'axis still says "probability of top rank" while the code counts shared '
        'top ranks')
    assert not re.search(r'wins\[e\] \+= 1 / len\(leaders\)', text), (
        'fractional tie credit is back; the axis label describes whole counts')
    assert 'sum above 100' in text, (
        'caption does not warn that shared-top-rank bars sum above 100%')
    assert 'skip-amenable records only' in text, (
        'caption does not state that the bootstrap is conditional on the '
        'amenable records')


def test_public_writing_bootstrap_numbers_match_the_computation():
    """Bootstrap percentages in prose must come from the bootstrap, not memory.

    The article quoted 31% and 8% from the fractional-credit implementation; the
    shared-top-rank convention gives different values, and those numbers survived
    the code change until a reader checked.
    """
    import clinvar_pilot as C
    archive = os.path.join(HERE, 'v0.1.0-clinvar-archive')
    if not os.path.isdir(archive):
        return
    genotypes = {}
    with open(os.path.join(archive, 'clinvar_pilot_strata.csv')) as fh:
        for row in csv.DictReader(fh):
            span = row['deletion'].replace('del', '')
            a, b = (span.split('-') + [span])[:2] if '-' in span else (span, span)
            genotypes[(int(a), int(b))] = int(row['n_records'])
    import run_all as _R
    pct, _, tie = C.bootstrap_top_rank(genotypes, L, _R.essential_set(L))
    # Keep the share values and the tie rate in separate pools: a +/-1 tolerance
    # against a merged pool let a stale 31% match the 32% tie rate.
    shares = {round(v) for v in pct.values()}
    tie_rate = round(tie)
    for name in PUBLIC:
        text = DOCS.get(name, '')
        for hit in re.finditer(r'(?:about|roughly|in)\s+(\d{1,2})%\s+of resamples', text):
            value = int(hit.group(1))
            window = text[max(0, hit.start() - 90):hit.end() + 90]
            pool = ({tie_rate} if re.search(r'no single leader|tie', window, re.I)
                    else shares)
            assert any(abs(value - a) <= 1 for a in pool), (
                f'{name} states {value}% of resamples; computed values are '
                f'{sorted(pool)}')
        for hit in re.finditer(r'share[s]? first place in about (\d{1,2})%', text):
            value = int(hit.group(1))
            assert any(abs(value - a) <= 1 for a in shares), (
                f'{name} states a top-rank share of {value}%, not among '
                f'{sorted(shares)}')


def test_public_writing_says_records_not_observations():
    """"Nine observations" invites reading ClinVar records as patient observations."""
    for name in PUBLIC:
        text = DOCS.get(name, '')
        # No excuse window: "observations" is the wrong noun for ClinVar rows
        # wherever it appears. A 200-character window was satisfied by the word
        # "record" occurring in an unrelated neighbouring sentence.
        for hit in re.finditer(r'(?:nine|9)\s+observations', text, re.I):
            raise AssertionError(
                f'{name} says "{hit.group()}"; ClinVar rows are records, not '
                f'patient observations')


def test_no_unqualified_absence_of_evidence_claim():
    """Absence in a dated landscape search is not absence of a programme."""
    for name, text in DOCS.items():
        for pattern in (r'no development programme at all',
                        r'with no drug programme\b',
                        r'has no programme\b'):
            for hit in re.finditer(pattern, text, re.I):
                window = text[max(0, hit.start() - 220):hit.end() + 220]
                qualified = re.search(r'identified|landscape search|I found|'
                                      r'as of|no programme identified', window, re.I)
                assert qualified, (
                    f'{name} asserts a programme does not exist: "{hit.group()}" '
                    f'-- qualify it as not identified in the dated search')


def test_checksummed_files_have_deterministic_line_endings():
    """Byte-level checksums require platform-independent bytes.

    Python's csv module defaults to CRLF terminators, so the archived provenance
    CSV shipped with CRLF while the strata CSV had LF -- the two files disagreed
    with each other, and the recorded SHA-256 values would fail on any platform
    or checkout that translated newlines. Writers now pass lineterminator='\n'
    and .gitattributes marks the checksummed paths -text.
    """
    checksummed = [os.path.join(HERE, 'inputs')]
    archive = os.path.join(HERE, 'v0.1.0-clinvar-archive')
    if os.path.isdir(archive):
        checksummed.append(archive)
    for directory in checksummed:
        for name in sorted(os.listdir(directory)):
            path = os.path.join(directory, name)
            if not os.path.isfile(path):
                continue
            data = open(path, 'rb').read()
            assert b'\r\n' not in data, (
                f'{os.path.relpath(path, HERE)} contains CRLF; checksummed files '
                f'must be LF-only or their SHA-256 is platform-dependent')


def test_generated_csvs_are_lf_only():
    """The same rule for regenerated outputs, so a fresh run matches the archive."""
    for name in ('model2_ranks.csv', 'm2_sensitivity.csv',
                 'clinvar_record_provenance.csv', 'clinvar_pilot_strata.csv'):
        path = os.path.join(HERE, name)
        if not os.path.exists(path):
            continue
        assert b'\r\n' not in open(path, 'rb').read(), (
            f'{name} contains CRLF; pass lineterminator=LF to the csv writer')


def test_gitattributes_protects_checksummed_paths():
    """Git must not translate the line endings of files we checksum byte-for-byte."""
    path = os.path.join(HERE, '.gitattributes')
    assert os.path.exists(path), (
        '.gitattributes missing; checksummed files need -text so git does not '
        'translate their line endings')
    text = open(path).read()
    for required in ('v0.1.0-clinvar-archive/** -text',
                     'inputs/ENST00000357033_GRCh38.json -text'):
        assert required in text, f'.gitattributes does not contain "{required}"'


def test_figure_caption_scope_matches_sensitivity_output():
    """write_sensitivity() emits rows for four exons, so the caption must say so.

    An earlier caption read "Ranks identical under 3 of 5 definitions", which is
    broader than the computation: only exons 44, 45, 51 and 53 are evaluated.
    """
    src = os.path.join(HERE, 'figures.py')
    if not os.path.exists(src):
        return
    text = open(src).read()
    assert 'Ranks of exons {targets}' in text or 'exons {targets}' in text, (
        'figure caption does not scope the sensitivity claim to the exons the '
        'sensitivity table actually contains')
    assert not re.search(r"'Ranks identical under \{n_same\}", text), (
        'figure caption makes an unscoped sensitivity claim')
    # no stale rankable counts in the module, docstrings included
    for stale in ('39, 39, 30', '39, 39, 31'):
        assert stale not in text, f'figures.py contains a stale rankable count: {stale}'


def test_sensitivity_csv_has_every_documented_definition():
    """The plan tabulates five definitions; the CSV must contain five.

    The endpoint-versus-full-span comparison was a hand-carried row in the plan for
    several versions while write_sensitivity() generated only four definitions --
    exactly the drift class these tests exist to prevent, in the one table whose
    purpose is to show the result is not an artifact of a hand-picked mask.
    """
    path = os.path.join(HERE, 'm2_sensitivity.csv')
    if not os.path.exists(path):
        return
    rows = list(csv.DictReader(open(path)))
    generated = list(dict.fromkeys(r['definition'] for r in rows))
    plan = DOCS.get('RESEARCH_PLAN.md', '')
    words = {3: 'Three', 4: 'Four', 5: 'Five', 6: 'Six'}
    for spelled, n in ((v, k) for k, v in words.items()):
        if re.search(rf'{spelled} definitions were tested', plan, re.I):
            assert n == len(generated), (
                f'plan says {spelled.lower()} definitions were tested; '
                f'm2_sensitivity.csv contains {len(generated)}: {generated}')
    # every table row in the plan naming a definition must exist in the CSV
    labels = {g.split(':')[0].strip() for g in generated}
    for row_label in re.findall(r'^\| ([A-D](?:-endpoint)?): [^|]+\|', plan, re.M):
        assert row_label in labels, (
            f'plan tabulates definition "{row_label}" which m2_sensitivity.csv does '
            f'not contain (has {sorted(labels)})')


def test_readme_does_not_state_frame_rule_absolutely():
    """The README is the most-read scientific artifact; it must hedge like the rest."""
    text = DOCS.get('README.md', '')
    if not text:
        return
    opening = text[:1600]
    for pattern in (r'differ not by which gene is hit but by\s*\n?whether',
                    r'comes down to whether', r'abolishes dystrophin \(Duchenne\)'):
        assert not re.search(pattern, opening), (
            f'README states the reading-frame rule absolutely: matched "{pattern}"')
    assert re.search(r'usually|more often', opening), (
        'README opening does not hedge the reading-frame rule')


def test_readme_keeps_exon45_as_prospective_hypothesis():
    """Stating the M3 answer as fact would destroy the prediction's value."""
    text = DOCS.get('README.md', '')
    if not text:
        return
    # Do not use [^.] here: the claim routinely spans a sentence boundary
    # ("Exon 45 remains the residual. Its amenable deletions are common ...").
    for hit in re.finditer(r'[Ee]xon 45.{0,320}?common in patients', text, re.I | re.S):
        window = hit.group()
        assert re.search(r'hypothesis|pre-specified|prediction|expect', window, re.I), (
            'README asserts the exon-45 frequency result as established fact; it '
            'must remain a pre-specified M3 hypothesis')


def test_offline_scope_is_stated_precisely():
    """"Every figure" and "offline" cannot both be true: ClinVar needs network."""
    for name in ('RELEASE_READINESS.md', 'RESEARCH_PLAN.md'):
        text = DOCS.get(name, '')
        if 'offline' not in text:
            continue
        assert re.search(r'core.{0,30}offline|offline.{0,40}core|--clinvar', text), (
            f'{name} claims offline reproduction without scoping out --clinvar')


# ----------------------------------------------------------- public writing
# The article and the short post are the highest-risk documents in the
# repository: they reach the most readers and they are pure prose, so nothing
# else checks them. These tests treat them as first-class artifacts.

PUBLIC = ('SUBSTACK_ARTICLE.md', 'X_POST.md',
          # v0.2.0 public writing. Adding files to NAMES alone does NOT
          # subject them to these checks -- the totals and rank tests
          # iterate PUBLIC, so a document listed only in NAMES is read
          # but never verified.
          'SUBSTACK_ARTICLE_2.md', 'X_THREAD_2.md', 'EXON2_IRES_FOLLOWUP.md')


def test_public_writing_ranks_match_pipeline():
    """Every rank pair in the public writing must be computed, not recalled.

    Collects ALL violations before asserting. An earlier version asserted inside
    the per-exon loop, so the first bad exon aborted the function and masked the
    rest: exon 44 failed and exons 51, 53 and 45 -- wrong in the same document,
    by the same dense-vs-competition mistake -- were never reached. A reviewer
    caught that the reported fix therefore covered only part of the damage.
    """
    problems = []
    for name in PUBLIC:
        text = DOCS.get(name, '')
        if not text:
            continue
        for exon in FOCUS:
            valid = {(R0[exon], N0), (R1[exon], N1), (R2[exon], N2),
                     (R3[exon], N3)}
            for row in re.findall(rf'^\|\s*{exon}\s*\|([^\n]*)$', text, re.M):
                for cell in row.split('|'):
                    # Two table conventions in use: "3 / 33" (article 1) and
                    # "3rd of 33" (article 2). Only the first was matched, so
                    # every rank in the v0.2.0 table went unverified.
                    m = re.fullmatch(
                        r'\s*\*{0,2}(\d+)(?:st|nd|rd|th)?\s*(?:/|of)\s*(\d+)\*{0,2}\s*',
                        cell)
                    if m and int(m.group(2)) in (N0, N1, N2, N3):
                        if (int(m.group(1)), int(m.group(2))) not in valid:
                            problems.append(
                                f'{name}: exon {exon} cell "{cell.strip()}" '
                                f'contradicts {sorted(valid)}')
            for stated in re.findall(
                    rf'exon\s*{exon}[^.\n]{{0,60}}?(\d+)(?:st|nd|rd|th)\b', text):
                if int(stated) not in {r for r, _ in valid}:
                    problems.append(
                        f'{name}: exon {exon} prose rank "{stated}" is not one of '
                        f'{sorted({r for r, _ in valid})}')
    assert not problems, (
        f'{len(problems)} rank claim(s) contradict the pipeline:\n  '
        + '\n  '.join(problems))

def test_public_writing_totals_match_pipeline():
    for name in PUBLIC:
        text = DOCS.get(name, '')
        if not text:
            continue
        share = (sum(M0.values()) - sum(M1.values())) / sum(M0.values()) * 100
        # Genotype-specific arithmetic is legitimate prose and is not a model
        # total: del3-7 (556 bp) with its two frame-restoring skips (618, 738)
        # appears throughout the v0.2.0 writing. Computed here, never hardcoded,
        # so a transcript change invalidates the text rather than the test.
        del37 = sum(L[n] for n in range(3, 8))
        totals = {'out-of-frame deletions': len(INTERVALS),
                  'M0 relationships': sum(M0.values()),
                  'M1 relationships': sum(M1.values()),
                  'M2 relationships': sum(M2.values()),
                  'M2 removed from M1': sum(M1.values()) - sum(M2.values()),
                  'M3 relationships': sum(M3.values()),
                  'M3 recovered from M2': sum(M3.values()) - sum(M2.values()),
                  'CDS length': sum(L.values()),
                  'del3-7 deletion': del37,
                  'del3-7 plus exon 2': del37 + L[2],
                  'del3-7 plus exon 8': del37 + L[8]}
        # Individual coding-exon lengths are also legitimate in prose ("exon 8
        # (182 bp)"). Admit every real one, so a wrong length still fails.
        totals.update({f'exon {n} length': L[n] for n in L})
        # A document need not cite every total, but any number it presents as one
        # of these must be right. Catch near-misses: a comma-grouped 4-5 digit
        # number adjacent to "relationships", "deletions" or "bp".
        for label, value in totals.items():
            # Trailing context alone missed "rise from 542 to 677." -- the
            # second number has no unit after it. Also admit a number that
            # FOLLOWS a total-bearing phrase, which is how prose states a
            # transition.
            pattern = (r'([\d,]{3,7})\s*(?:rescue relationships|relationships|'
                       r'out-of-frame|deletions|bp\b)'
                       r'|(?:relationships|viable|totals?)[^.\n]{0,24}?'
                       r'from\s([\d,]{3,7})\sto\s([\d,]{3,7})')
            for groups in re.findall(pattern, text):
                # "from 542 to 677" populates TWO groups; checking only the
                # first found value let a corrupted left-hand number through.
                for found in (groups if isinstance(groups, tuple) else (groups,)):
                    if not found:
                        continue
                    as_int = int(found.replace(',', ''))
                    assert as_int in totals.values(), (
                        f'{name}: "{found}" is presented as a total but matches '
                        f'none of the computed values {sorted(totals.values())}')
        if re.search(r'\d+\.\d%\s*(?:were|of)?\s*(?:impossible|non-local)', text, re.I):
            assert f'{share:.1f}%' in text, (
                f'{name} states an impossibility share that is not {share:.1f}%')


def test_article_states_ablation_caveat_early():
    """A reader who stops after two paragraphs must still see the caveat.

    It once sat 75% of the way through, which is no use to anyone skimming or
    sharing from the top.
    """
    text = DOCS.get('SUBSTACK_ARTICLE.md', '')
    if not text:
        return
    match = re.search(r'ablation study|ablation, not a prediction', text, re.I)
    assert match, 'article does not state the ablation caveat'
    assert match.start() / len(text) < 0.15, (
        f'ablation caveat appears {match.start() / len(text):.0%} through the '
        f'article; it must be in the opening')


def test_public_writing_makes_no_prediction_claim():
    """The one sentence that would discredit the whole post."""
    forbidden = (r'my model predicted', r'model predicts which drugs',
                 r'predicted the drug targets', r'correctly predicted',
                 r'would have identified these targets')
    for name in PUBLIC:
        text = DOCS.get(name, '')
        for pattern in forbidden:
            for hit in re.finditer(pattern, text, re.I):
                window = text[max(0, hit.start() - 160):hit.end() + 160]
                negated = re.search(r'not claiming|is not|rather than|no[t]? a claim',
                                    window, re.I)
                assert negated, f'{name} claims prediction: "{hit.group()}"'


def test_article_carries_medical_disclaimer():
    text = DOCS.get('SUBSTACK_ARTICLE.md', '')
    if not text:
        return
    assert re.search(r'not medical advice', text, re.I), (
        'article discusses approved drugs without an explicit '
        '"not medical advice" statement')
    assert re.search(r'specialist|clinician|physician', text, re.I), (
        'article does not direct readers to a clinician')


def test_frozen_snapshot_records_annotation_release():
    """Transcript version alone is not provenance; the release must be pinned too.

    ENST00000357033.9 identifies the transcript but not the Ensembl annotation
    release it was retrieved from. The key was absent for several versions.
    """
    assert SNAP.get('ensembl_release'), (
        'frozen snapshot has no ensembl_release; run `python run_all.py --refresh`')
    assert SNAP.get('retrieved'), 'frozen snapshot has no retrieval date'
    release = str(SNAP['ensembl_release'])
    for name in ('README.md', 'RESEARCH_PLAN.md', 'RELEASE_READINESS.md',
                 'SUBSTACK_ARTICLE.md'):
        text = DOCS.get(name, '')
        for found in re.findall(r'Ensembl release (\d+)', text):
            assert found == release, (
                f'{name} states Ensembl release {found}; snapshot says {release}')


def test_x_opening_does_not_state_frame_rule_absolutely():
    """The first post is the most-read sentence in the project.

    An earlier draft opened with "Duchenne vs Becker comes down to whether a
    deletion is divisible by 3" -- an absolute claim the article itself later has
    to undo, and the single highest-risk public sentence in the repository.
    """
    text = DOCS.get('X_POST.md', '')
    if not text:
        return
    opening = text[:900]
    absolute = (r'comes down to whether', r'\bis determined by whether',
                r'depends only on', r'in-frame means\b', r'out-of-frame means\b')
    for pattern in absolute:
        assert not re.search(pattern, opening, re.I), (
            f'X opening states the reading-frame rule absolutely: '
            f'matched "{pattern}"')
    assert re.search(r'usually|more often|tends to|often', opening, re.I), (
        'X opening does not hedge the reading-frame rule at all')


def test_clinvar_public_language_says_records_not_submissions_or_patients():
    """ClinVar aggregates records; "submissions" is imprecise, "patients" is wrong."""
    for name in PUBLIC:
        text = DOCS.get(name, '')
        if 'ClinVar' not in text:
            continue
        assert not re.search(r'ClinVar counts submissions', text, re.I), (
            f'{name}: "ClinVar counts submissions" is imprecise -- ClinVar '
            f'aggregates records across submissions')
        # The disclaimer is required only where a record COUNT is presented.
        # A document that merely notes ClinVar cannot answer a frequency
        # question (EXON2_IRES_FOLLOWUP.md) has nothing to mislead about, and
        # demanding boilerplate there would train the suite to be ignored.
        if not re.search(r'\d[\d,]*\s*(?:ClinVar\s+)?(?:variant\s+)?records?\b'
                         r'|ClinVar[^.]{0,80}?\b\d{2,}\b', text, re.I):
            continue
        assert re.search(r'record counts are not patient counts|'
                         r'variant-classification archive|'
                         r"classifies variants; it doesn't count patients", text, re.I), (
            f'{name} presents ClinVar record counts without stating what they '
            f'are not')


def test_code_does_not_attribute_benchmark_to_fda():
    """The stale attribution also lived in code comments, which no doc test read."""
    for src in ('dmd_frame_analysis.py', 'run_all.py', 'test_models.py'):
        path = os.path.join(HERE, src)
        if not os.path.exists(path):
            continue
        text = open(path).read()
        for pattern in (r'FDA_AMENABLE', r'FDA-labelled', r'FDA label'):
            for hit in re.finditer(pattern, text):
                window = text[max(0, hit.start() - 200):hit.end() + 200]
                assert re.search(r'NOT to an FDA|no regulatory PDF|deprecated alias',
                                 window, re.I), (
                    f'{src} attributes the benchmark to the FDA: "{hit.group()}"')


def test_benchmark_is_not_attributed_to_fda(): 
    """No FDA document enumerating all seven configurations was located.

    The seven-genotype set is well established in the exon-51-skipping
    literature; the eteplirsen indication covers exon-51-amenable mutations but
    does not itself enumerate them. Do not conflate the two.
    """
    for name, text in DOCS.items():
        for hit in re.finditer(r'FDA[^.]{0,90}seven|seven[^.]{0,90}FDA', text, re.I):
            window = text[max(0, hit.start() - 200):hit.end() + 240]
            excused = re.search(r'could not locate|not attributed|did not cite|'
                                r'NOT to an FDA|earlier draft|Earlier\s+drafts|'
                                r'no FDA document', window, re.I)
            assert excused, (
                f'{name} attributes the seven-genotype benchmark to the FDA: '
                f'"{hit.group()[:70]}"')


def test_bootstrap_instability_is_not_overstated_as_absence_of_signal():
    """A resampling result shows rank instability, not that differences are zero.

    The article read "That ordering is noise", which is stronger than the
    experiment supports: a bootstrap over nine records demonstrates that the
    ordering cannot be resolved at this sample size, not that the underlying
    frequencies are equal. The distinction matters because the whole point of M3
    is that a larger, properly ascertained dataset might resolve it.
    """
    overclaims = (r'ordering is noise', r'\bis (?:just|pure|only) noise',
                  r'no (?:real )?signal', r'equally likely',
                  r'differences? (?:are|is) zero')
    for name, text in DOCS.items():
        for pattern in overclaims:
            for hit in re.finditer(pattern, text, re.I):
                window = text[max(0, hit.start() - 260):hit.end() + 260]
                # Naming the fallacy in order to reject it is allowed.
                disclaimed = re.search(r'not\s+that|would be|cannot conclude|'
                                       r'does not (?:mean|show|prove)|rather than',
                                       window, re.I)
                assert disclaimed, (
                    f'{name} says "{hit.group()}" -- the bootstrap shows rank '
                    f'instability at this sample size, not absence of signal')


def test_stated_test_counts_match_the_suites():
    """Any test count in prose must equal what the suites contain.

    Checks the total AND each component separately. An earlier version matched
    only phrases of the form "NN tests", so "20 model tests" fell through the
    pattern entirely and stayed wrong through several revisions while the total
    printed beside it was correct.
    """
    counts = {}
    for suite in ('test_models.py', 'test_docs.py'):
        path = os.path.join(HERE, suite)
        counts[suite] = len(re.findall(r'^def test_', open(path).read(), re.M))
    total = sum(counts.values())
    spelled = {'thirty-four': 34, 'thirty-nine': 39, 'forty': 40, 'forty-two': 42,
               'fifty': 50, 'sixty': 60, 'sixty-three': 63}
    for name, text in DOCS.items():
        for found in re.findall(r'\b(\d{2}) (?:passing )?tests\b', text):
            assert int(found) in (total, *counts.values()), (
                f'{name} states "{found} tests"; suites contain '
                f'{counts["test_models.py"]} model + {counts["test_docs.py"]} '
                f'documentation = {total}')
        for word, value in spelled.items():
            if re.search(rf'\b{word} tests\b', text, re.I):
                assert value == total, (
                    f'{name} spells out "{word} tests"; the real total is {total}')
        # component counts -- the case the pattern above cannot see
        for found in re.findall(r'(\d+)\s+model tests', text):
            assert int(found) == counts['test_models.py'], (
                f'{name} states {found} model tests; test_models.py defines '
                f'{counts["test_models.py"]}')
        for found in re.findall(r'(\d+)\s+documentation(?:-consistency)? tests', text):
            assert int(found) == counts['test_docs.py'], (
                f'{name} states {found} documentation tests; test_docs.py defines '
                f'{counts["test_docs.py"]}')
        for model, docs in re.findall(r'\((\d+) model, (\d+) documentation\)', text):
            assert (int(model), int(docs)) == (counts['test_models.py'],
                                               counts['test_docs.py']), (
                f'{name} states ({model} model, {docs} documentation); suites '
                f'define ({counts["test_models.py"]}, {counts["test_docs.py"]})')
        for a, b in re.findall(r'\b(\d+)/(\d+)\s+(?:tests\s+)?pass', text):
            assert int(a) == int(b) == total, (
                f'{name} states {a}/{b} passing; the total is {total}')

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
