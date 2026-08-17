"""Layered targetability model for DMD single-exon skipping.

Model 0 (naive): any exon in the transcript may be skipped to restore frame.
Model 1 (valid): the skipped exon must border the deletion, so the spliceosome
                 joins exon a-1 directly to exon b+1 and the mutant junction is
                 actually repaired.

Model 0 is retained deliberately as a null model. It is NOT biologically valid:
94% of the skip/deletion pairs it counts are non-local and cannot rescue
anything. Its rankings are dominated by combinatorial position in the transcript
(r > 0.98 with "number of intervals not containing this exon", within a frame
class), which is why it favours terminal exons.

Public data only: Ensembl REST. Transcript pinned below.
"""
import urllib.request, urllib.error, json, time, itertools, collections, csv, hashlib, os

ENSEMBL = 'https://rest.ensembl.org'
TRANSCRIPT = 'ENST00000357033'      # MANE Select for DMD, GRCh38
AA_EXPECTED = 3685                  # dystrophin Dp427m
CDS_EXPECTED = 11058                # 3*3685 + 3 stop

# Experimentally mapped domain boundaries (residue numbers, Dp427m).
DOMAINS = {'ABD1 (actin-binding)': (1, 246),
           'Central rod (R1-R24 + hinges)': (247, 3045),
           'Cysteine-rich': (3080, 3360),
           'C-terminal': (3361, 3685)}


# Seven canonical exon-51-amenable deletion configurations, used as an external
# benchmark. Attributed to the published exon-51-skipping literature (reviewed in
# PMID 20677099), NOT to an FDA document: the eteplirsen indication covers mutations
# amenable to exon 51 skipping, but no regulatory PDF enumerating all seven was
# located, so the constant is not named for one.
EXON51_BENCHMARK = {51: [(45, 50), (47, 50), (48, 50), (49, 50), (50, 50), (52, 52), (52, 63)]}


def _retryable(err):
    """Only retry transient server-side failures; a 404 is a real answer."""
    if isinstance(err, urllib.error.HTTPError):
        return err.code in (429, 500, 502, 503, 504)
    return isinstance(err, (TimeoutError, ConnectionError, urllib.error.URLError))


def get(url, tries=4, cache_dir='cache'):
    """Fetch JSON with disk caching, so results reproduce when Ensembl is down."""
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, hashlib.sha256(url.encode()).hexdigest() + '.json')
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    last = None
    for i in range(tries):
        try:
            rq = urllib.request.Request(url, headers={'Content-Type': 'application/json'})
            with urllib.request.urlopen(rq, timeout=90) as r:
                data = json.loads(r.read().decode())
            with open(path, 'w') as fh:
                json.dump(data, fh)
            return data
        except Exception as e:
            last = e
            if not _retryable(e):
                raise
            time.sleep(3 * (i + 1))
    raise last


def coding_exons(transcript=TRANSCRIPT):
    """CDS-clipped exon lengths keyed by exon number, ordered 5'->3'."""
    tx = get(f'{ENSEMBL}/lookup/id/{transcript}?expand=1')
    cs, ce = tx['Translation']['start'], tx['Translation']['end']
    ordered = sorted(tx['Exon'], key=lambda e: e['start'], reverse=(tx['strand'] == -1))
    lengths = {}
    for n, e in enumerate(ordered, 1):
        L = max(0, min(e['end'], ce) - max(e['start'], cs) + 1)
        if L:
            lengths[n] = L
    assert sum(lengths.values()) == CDS_EXPECTED, sum(lengths.values())
    assert tx['Translation']['length'] == AA_EXPECTED
    return tx, lengths


def frame(lengths, exons):
    """Residual frame shift after removing `exons`; 0 means in frame."""
    return sum(lengths[n] for n in exons) % 3


def rescue_map(lengths, adjacent_only=True, exclude=frozenset()):
    """Which single-exon skip restores frame, for each out-of-frame deletion.

    adjacent_only : require the skipped exon to border the deletion (Model 1).
                    False reproduces the naive Model 0 null.
    exclude       : exons unavailable as skips (e.g. exon 1 carries the start
                    codon, the last coding exon carries the stop).
    """
    ex = sorted(lengths)
    rescued, intervals, pairs = collections.Counter(), set(), []
    for a, b in itertools.combinations_with_replacement(ex, 2):
        block = [n for n in ex if a <= n <= b]
        if frame(lengths, block) == 0:
            continue                                  # already in frame
        intervals.add((a, b))
        cands = [a - 1, b + 1] if adjacent_only else ex
        for s in cands:
            if s not in lengths or s in block or s in exclude:
                continue
            if frame(lengths, sorted(set(block) | {s})) == 0:
                rescued[s] += 1
                pairs.append((a, b, s))
    return rescued, intervals, pairs


def competition_rank(counts):
    """Standard competition ranking ("1224"): rank = 1 + how many score strictly
    higher. Ties share the best position and the NEXT rank is skipped.

    An earlier version of this function computed DENSE ranking ("1223") -- it
    indexed into the sorted list of distinct values, which does not skip ranks
    after a tie. For values 53, 52, 52, 51, 51 dense gives 1, 2, 2, 3, 3 while
    competition gives 1, 2, 2, 4, 4. The difference is not cosmetic here: with
    many ties in the local-skip model it compressed exon 45 from rank 22 to 13.

    Returns (ranks, n_ranked, n_tiers). Report ranks out of n_ranked; n_tiers is
    the number of distinct count values, useful for stating how tied the field
    is. Exons whose length is divisible by 3 can never restore frame and are
    unranked (40 of 79 in DMD).
    """
    positive = {e: v for e, v in counts.items() if v > 0}
    ranks = {e: 1 + sum(other > v for other in positive.values())
             for e, v in positive.items()}
    return ranks, len(ranks), len(set(positive.values()))


def dense_rank(counts):
    """Dense ranking ("1223"), kept only so the two can be compared explicitly."""
    vals = sorted({v for v in counts.values() if v > 0}, reverse=True)
    return {e: vals.index(v) + 1 for e, v in counts.items() if v > 0}


def residue_end(lengths, n):
    return sum(L for k, L in sorted(lengths.items()) if k <= n) / 3


def domain_of(lengths, n):
    p = residue_end(lengths, n)
    for name, (s, e) in DOMAINS.items():
        if s <= p <= e:
            return name
    return 'inter-domain'


def validate_benchmark(lengths):
    """Does Model 1 reproduce every canonical exon-51-amenable deletion?"""
    out = []
    for skip, dels in EXON51_BENCHMARK.items():
        for a, b in dels:
            block = [n for n in sorted(lengths) if a <= n <= b]
            adjacent = skip in (a - 1, b + 1)
            ok = adjacent and frame(lengths, sorted(set(block) | {skip})) == 0
            out.append((skip, a, b, ok))
    return out


# ---------------------------------------------------------------- viability
# The reading-frame rule is UNDEFINED for deletions that remove the start or
# stop codon, or most of the CDS. The whole coding sequence is 11,058 bp, which
# is divisible by three, so naive arithmetic classifies a whole-gene deletion as
# "in frame" when it is a complete null. In the ClinVar pilot, 71% of
# observations the arithmetic called in-frame were actually null alleles.
# Every frequency-weighted analysis must apply this filter FIRST.

def is_viable_product(lengths, deleted):
    """Could a deletion of `deleted` yield a translated, partly functional protein?

    False when the start codon exon, the last coding exon, or more than half the
    CDS is removed. These are null alleles, not Becker-like products, and the
    in-frame/out-of-frame dichotomy does not apply to them.
    """
    ex = sorted(lengths)
    blk = set(deleted)
    if ex[0] in blk or ex[-1] in blk:
        return False
    return sum(lengths[n] for n in blk) / sum(lengths.values()) <= 0.5


def stratify(lengths, genotype_counts, essential):
    """Partition observed deletions into therapeutically distinct strata.

    A frequency-weighted 'reach' score is only meaningful over the
    skip-amenable stratum; reporting it as a fraction of all deletions conflates
    four different clinical situations.
    """
    strata = collections.Counter()
    for (a, b), n in genotype_counts.items():
        block = [x for x in sorted(lengths) if a <= x <= b]
        if not is_viable_product(lengths, block):
            key = 'null_allele'
        elif frame(lengths, block) == 0:
            key = 'already_in_frame'
        else:
            skips = [s for s in (a - 1, b + 1)
                     if s in lengths and s not in block and s not in essential
                     and frame(lengths, sorted(set(block) | {s})) == 0]
            # Both sides must spare essential domains: the SKIP candidate is
            # filtered above, the DELETION itself is checked here.
            deletion_hits_essential = bool(set(block) & essential)
            if skips and not deletion_hits_essential:
                key = 'skip_amenable'
            elif skips:
                key = 'skip_restores_frame_but_deletion_hits_essential_domain'
            else:
                key = 'no_adjacent_skip'
        strata[key] += n
    return strata


# Backwards-compatible alias; prefer validate_benchmark.
validate_fda = validate_benchmark


if __name__ == '__main__':
    tx, L = coding_exons()
    m0, iv, _ = rescue_map(L, adjacent_only=False)
    m1, _, _ = rescue_map(L, adjacent_only=True)
    r0, n0, t0 = competition_rank(m0)
    r1, n1, t1 = competition_rank(m1)
    nonlocal_share = (sum(m0.values()) - sum(m1.values())) / sum(m0.values())

    print(f"{tx['id']}.{tx['version']}  {len(L)} coding exons  "
          f"{sum(L.values())} bp  {tx['Translation']['length']} aa")
    print(f"out-of-frame contiguous deletions: {len(iv)}")
    print(f"rescue relationships: Model 0 {sum(m0.values())}, Model 1 {sum(m1.values())} "
          f"({nonlocal_share*100:.1f}% of Model 0 pairs are non-local and invalid)")
    print("\nExon-51 literature benchmark under Model 1:")
    for skip, a, b, ok in validate_benchmark(L):
        span = f'del{a}' if a == b else f'del{a}-{b}'
        print(f"  skip {skip} rescues {span}: {'PASS' if ok else 'FAIL'}")
    print(f"\nranked exons: {n0} (Model 0, {t0} distinct tiers), "
          f"{n1} (Model 1, {t1} distinct tiers)")
    print(f"{'exon':>5s} {'M0 rank':>10s} {'M1 rank':>10s} {'domain':>32s}")
    for e in (44, 45, 51, 53):
        print(f"{e:5d} {r0[e]:6d}/{n0:<3d} {r1[e]:6d}/{n1:<3d} {domain_of(L,e):>32s}")

    with open('dmd_exon_rescue.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['exon', 'cds_bp', 'mod3', 'residue_end', 'pct_protein', 'domain',
                    'model0_rescued', 'model0_rank', 'model1_rescued', 'model1_rank'])
        for e in sorted(L):
            w.writerow([e, L[e], L[e] % 3, round(residue_end(L, e)),
                        round(residue_end(L, e) / AA_EXPECTED * 100, 1), domain_of(L, e),
                        m0[e], r0.get(e, ''), m1[e], r1.get(e, '')])
