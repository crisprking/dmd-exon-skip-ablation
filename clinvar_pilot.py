"""ClinVar pilot: pipeline stress test, NOT patient-frequency estimation.

ClinVar is an archive of submitted variant classifications, so a count of records
collapsing onto a deletion genotype is not a count of patients. This module
quantifies why: it maps records to exon intervals, stratifies them, bootstraps the
reach ordering to show it is unstable, and writes a record-level provenance table
so every exclusion is auditable.

Requires network access. Run via: python run_all.py --clinvar
"""
import collections, csv, datetime, itertools, json, os, random, time
import urllib.parse, urllib.request

# Byte-level checksums are part of this project's integrity model, so CSV line
# endings must not depend on the platform. Python's csv module defaults to CRLF.
LF = '\n'


import matplotlib
matplotlib.use('Agg')
import matplotlib as mpl
import matplotlib.pyplot as plt

import dmd_frame_analysis as A
import figures

EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
QUERY_B = 'DMD[gene] AND "copy number loss"[Type of variation]'
DMD_SPAN_BP = 2260049          # GRCh38 footprint, used only to flag oversized CNVs

# Development status as of the landscape search date recorded in the figure.
# Absence claims go stale; that is why the date is printed on the figure.
STATUS = {45: 'approved', 51: 'approved', 53: 'approved', 44: 'phase3'}
FILL = {'approved': '#00539f', 'phase3': '#7fa8cc', 'none': '#c2ccd6'}


def _eutils(endpoint, **params):
    params.setdefault('retmode', 'json')
    params['tool'] = 'dmd-frame-analysis'
    url = f'{EUTILS}/{endpoint}?' + urllib.parse.urlencode(params)
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.loads(r.read().decode())
        except Exception as exc:
            last = exc
            time.sleep(2 * (attempt + 1))
    raise last


def fetch_records(query=QUERY_B, retmax=300):
    """Every ClinVar record for the query, with GRCh38 coordinates where present."""
    ids = _eutils('esearch.fcgi', db='clinvar', term=query,
                  retmax=retmax)['esearchresult']['idlist']
    out = []
    for i in range(0, len(ids), 100):
        summary = _eutils('esummary.fcgi', db='clinvar', id=','.join(ids[i:i + 100]))
        for uid, rec in summary['result'].items():
            if uid == 'uids':
                continue
            span = None
            for vset in rec.get('variation_set', []):
                for loc in vset.get('variation_loc', []):
                    if loc.get('assembly_name') == 'GRCh38' and loc.get('start'):
                        span = (int(loc['start']), int(loc['stop']))
                        break
                if span:
                    break
            out.append({'uid': uid, 'accession': rec.get('accession', ''),
                        'title': rec.get('title', '')[:70], 'span': span,
                        'review_status': rec.get('germline_classification', {})
                                            .get('review_status', '')})
        time.sleep(0.34)
    return out


def span_to_exons(coords, start, stop):
    """Coding exons a genomic interval touches. Round-trip tested in run_all."""
    return sorted(n for n, (s, e) in coords.items() if not (e < start or s > stop))


def classify(lengths, essential, a, b):
    """Which therapeutic stratum a contiguous deletion of exons a..b falls into."""
    block = [n for n in sorted(lengths) if a <= n <= b]
    skips = [s for s in (a - 1, b + 1)
             if s in lengths and s not in block and s not in essential
             and A.frame(lengths, sorted(set(block) | {s})) == 0]
    if not A.is_viable_product(lengths, block):
        return 'frame_rule_inapplicable', skips
    if A.frame(lengths, block) == 0:
        return 'in_frame_by_arithmetic', skips
    if skips and not set(block) & essential:
        return 'skip_amenable', skips
    if skips:
        return 'intersects_excluded_domain', skips
    return 'no_adjacent_skip', skips


def bootstrap_top_rank(genotype_counts, lengths, essential, n=2000, seed=11):
    """How often does each exon share the top rank, resampling the amenable records?

    The question this panel asks is conditional: *given* the records that are
    actually relevant to single-exon skipping, can they order the candidates? So
    the population is the skip-amenable records only. An earlier version built the
    population from every mapped genotype and filtered inside each replicate,
    which resamples a different set than the figure claims and conflates two
    sources of variation (how many amenable records you draw, and which ones).

    Two further details matter for honesty and reproducibility:

    * Ties are common at this sample size. Every exon sharing the highest score is
      counted, so the returned percentages can sum above 100. That is the point:
      the reader sees how often an exon belongs to the top *set*, rather than
      fractional credit that hides how often no single winner exists.
    * The population is built in sorted genotype order. Dictionary insertion order
      depends on the order NCBI returns records, so an unsorted expansion makes
      the seeded result depend on API ordering rather than on the data.

    Returns (percentages, usable_replicates, tie_rate).
    """
    amenable = {}
    for (a, b), count in genotype_counts.items():
        stratum, skips = classify(lengths, essential, a, b)
        if stratum == 'skip_amenable':
            amenable[(a, b)] = count
    population = [g for g, c in sorted(amenable.items()) for _ in range(c)]
    if not population:
        return {}, 0, 0.0

    random.seed(seed)
    shares, usable, tied = collections.Counter(), 0, 0
    for _ in range(n):
        sample = [random.choice(population) for _ in population]
        counts = collections.Counter()
        for (a, b) in sample:
            _, skips = classify(lengths, essential, a, b)
            for s in skips:
                counts[s] += 1
        if not counts:
            continue
        usable += 1
        best = max(counts.values())
        leaders = [e for e, v in counts.items() if v == best]
        if len(leaders) > 1:
            tied += 1
        for e in leaders:
            shares[e] += 1
    pct = {e: v / usable * 100 for e, v in shares.items()}
    return pct, usable, tied / usable * 100 if usable else 0.0


def figure(strata, boot, out, landscape_date, tie_rate=None, n_amenable=None):
    figures._style()
    labels = [('Frame-rule-inapplicable\nunder current model', 'frame_rule_inapplicable', '#b03030'),
              ('In-frame by CDS arithmetic\n(no frame-restoring skip\nindicated)', 'in_frame_by_arithmetic', '#c2ccd6'),
              ('Out-of-frame,\nadjacent-skip amenable', 'skip_amenable', '#00539f'),
              ('Out-of-frame, no adjacent\nframe-restoring skip', 'no_adjacent_skip', '#e08a2e'),
              ('Frame-restorable but\nintersects excluded domain', 'intersects_excluded_domain', '#8a6d3b')]
    total = sum(strata.values())
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(8.0, 3.9),
                                   gridspec_kw={'width_ratios': [1.2, 1]})
    ys = list(range(len(labels)))
    axA.barh(ys, [strata.get(k, 0) for _, k, _ in labels],
             color=[c for _, _, c in labels], height=.6)
    axA.set_yticks(ys)
    axA.set_yticklabels([t for t, _, _ in labels], fontsize=6.0)
    axA.invert_yaxis()
    for i, (_, k, _) in enumerate(labels):
        v = strata.get(k, 0)
        axA.annotate(f'{v}  ({v / total * 100:.0f}%)', (v, i), textcoords='offset points',
                     xytext=(4, 0), va='center', fontsize=6.5, color='#333333')
    axA.set_xlabel(f'Mapped ClinVar variant records (n = {total})')
    axA.set_xlim(0, max(strata.values()) * 1.23)
    axA.set_title('Most records fall outside the\nskip-amenable set', fontsize=7.8,
                  loc='left', pad=8)

    order = sorted(boot, key=lambda e: -boot[e])
    bars = axB.bar(range(len(order)), [boot[e] for e in order],
                   color=[FILL[STATUS.get(e, 'none')] for e in order], width=.66, zorder=2)
    for i, e in enumerate(order):
        if e == 45:                      # emphasis is an outline, never a fill colour,
            bars[i].set_edgecolor('#b03030')   # so development status stays readable
            bars[i].set_linewidth(1.6)
        axB.annotate(f'{boot[e]:.0f}', (i, boot[e]), textcoords='offset points',
                     xytext=(0, 3), ha='center', fontsize=6.3)
    axB.set_xticks(range(len(order)))
    axB.set_xticklabels([str(e) for e in order], fontsize=7)
    axB.set_xlabel('Candidate exon')
    axB.set_ylabel('Resamples in which exon shares top rank (%)')
    axB.set_ylim(0, max(boot.values()) * 1.25)
    axB.set_title(f'{strata.get("skip_amenable", 0)} records cannot stably order\n'
                  f'{len(order)} candidate exons', fontsize=7.8, loc='left', pad=8)
    handles = [mpl.patches.Patch(fc=FILL['approved'], label='FDA-approved target (45, 51, 53)'),
               mpl.patches.Patch(fc=FILL['phase3'], label='Phase 3 programme (44)'),
               mpl.patches.Patch(fc=FILL['none'], label='No programme identified in our search'),
               mpl.patches.Patch(fc='none', ec='#b03030', lw=1.6,
                                 label='exon 45, highlighted for discussion')]
    axB.legend(handles=handles, frameon=False, fontsize=5.6, loc='upper right',
               handlelength=1.1, handleheight=.8, labelspacing=.35)
    # Footnote goes in FIGURE coordinates, pre-wrapped. An axes-relative text
    # artist with long lines is measured by tight_layout, which then crushes both
    # panels to make room for it.
    n = n_amenable if n_amenable is not None else strata.get('skip_amenable', 0)
    tie = f' {tie_rate:.0f}% of resamples had no single leader.' if tie_rate else ''
    foot = (f'Right: conditional bootstrap, 2,000 resamples of the {n} '
            f'skip-amenable records only. Every exon sharing the highest score is '
            f'counted, so bars sum above 100%.{tie}\n'
            f'Descriptive stability only; no null of equal probability is implied. '
            f'Development status from a landscape search accessed {landscape_date}.')
    fig.suptitle('ClinVar is useful for pipeline validation, not patient-frequency estimation',
                 fontsize=8.9, x=.01, ha='left', y=1.0)
    fig.tight_layout(rect=[0, .10, 1, .92])
    fig.text(.01, .005, foot, fontsize=5.6, color=figures.GREY, va='bottom')
    fig.savefig(out, dpi=300)
    plt.close(fig)


def main(lengths, coords, essential, landscape_date=None):
    landscape_date = landscape_date or datetime.date.today().isoformat()
    records = fetch_records()
    genotypes, provenance = collections.Counter(), []
    for rec in records:
        row = {'uid': rec['uid'], 'accession': rec['accession'], 'start': '', 'stop': '',
               'exons': '', 'span_vs_gene': '', 'mapping_status': '', 'stratum': '',
               'review_status': rec['review_status'], 'title': rec['title'],
               'retrieved': landscape_date}
        if not rec['span']:
            row.update(mapping_status='no GRCh38 coordinates', stratum='excluded_unmapped')
            provenance.append(row)
            continue
        start, stop = rec['span']
        exons = span_to_exons(coords, start, stop)
        row.update(start=start, stop=stop,
                   span_vs_gene=round((stop - start) / DMD_SPAN_BP, 1))
        if not exons:
            row.update(mapping_status='maps outside coding exons', stratum='excluded_noncoding')
        elif exons != list(range(exons[0], exons[-1] + 1)):
            row.update(mapping_status='non-contiguous exon set', stratum='excluded_noncontiguous')
        else:
            a, b = exons[0], exons[-1]
            stratum, _ = classify(lengths, essential, a, b)
            row.update(exons=f'{a}-{b}', mapping_status='contiguous', stratum=stratum)
            genotypes[(a, b)] += 1
        provenance.append(row)

    with open('clinvar_record_provenance.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(provenance[0]), lineterminator=LF)
        w.writeheader()
        w.writerows(sorted(provenance, key=lambda r: (r['stratum'], r['accession'])))

    strata = collections.Counter()
    with open('clinvar_pilot_strata.csv', 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator=LF)
        w.writerow(['deletion', 'n_records', 'stratum', 'adjacent_skips'])
        for (a, b), n in sorted(genotypes.items(), key=lambda kv: -kv[1]):
            stratum, skips = classify(lengths, essential, a, b)
            strata[stratum] += n
            w.writerow([f'del{a}' if a == b else f'del{a}-{b}', n, stratum,
                        ';'.join(map(str, skips))])

    boot, usable, tie_rate = bootstrap_top_rank(genotypes, lengths, essential)
    n_amenable = sum(c for (a, b), c in genotypes.items()
                     if classify(lengths, essential, a, b)[0] == 'skip_amenable')
    figure(strata, boot, 'dmd_model2_reality_check.png', landscape_date,
           tie_rate=tie_rate, n_amenable=n_amenable)

    oversized = [r for r in provenance if r['exons'] == '1-79'
                 and isinstance(r['span_vs_gene'], float) and r['span_vs_gene'] > 2]
    whole = [r for r in provenance if r['exons'] == '1-79']
    print(f'\nClinVar: {len(records)} records, {sum(strata.values())} mapped to contiguous intervals')
    for k, v in strata.most_common():
        print(f'  {k:34s} {v:4d}  {v / sum(strata.values()) * 100:4.1f}%')
    print(f'records mapping to exons 1-79: {len(whole)}, of which {len(oversized)} '
          f'span >2x the DMD gene (max {max(r["span_vs_gene"] for r in whole):.1f}x)')
    print('bootstrap probability of top rank: ' +
          ', '.join(f'{e} {boot[e]:.1f}%' for e in sorted(boot, key=lambda x: -boot[x])))
    print('wrote clinvar_record_provenance.csv, clinvar_pilot_strata.csv, '
          'dmd_model2_reality_check.png')
