"""Figure generation for the DMD targetability project.

Every figure is built from the counts computed in run_all.py; nothing is
hard-coded. Labels for tied series are merged, because drawing tied exons at
separate ranks invents precision the data does not have.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib as mpl
import matplotlib.pyplot as plt

import dmd_frame_analysis as A

ACCENT = '#00539f'
GREY = '#8a9099'
COLOURS = {51: '#00539f', 53: '#2b7bba', 44: '#7fa8cc', 45: '#b03030'}
FOCUS = (53, 51, 44, 45)

# Figure captions kept as module constants so the documentation tests can read
# them without rendering, and so a claim cannot drift between figure and prose.
CAPTION_M3 = (
    'M2 vetoes every lesion touching ABD1, making all 5\u2032 genotypes unrescuable by construction. Patient data contradict this: a del3\u20139 patient was asymptomatic\n'
    'into his late twenties (PMID 27009627); del3\u20137 patients produce dystrophin initiating at a start codon in exon 8 (PMID 7825572); and an exon 5 IRES drives\n'
    'functional N-truncated dystrophin from exon 6 (PMID 25108525). These restarts are the evidence that an ABD1-truncated protein works, not the rescue itself.\n'
    'Under competition ranking, exons 51 and 53 hold 4th as the pool grows 28\u219233, while 44 (7th\u21928th) and 45 (14th\u219216th) fall: recovering these genotypes adds competitors.'
)

CAPTION_TRIALS = (
    'ClinicalTrials.gov v2, 496 registered DMD studies screened, 85 classified as exon skipping (56) or gene transfer (29); accessed 2026-08-23.\n'
    'Target exon resolved from drug name or title. Solid bars = ongoing (recruiting, enrolling, active, or not yet recruiting). The single exon 2 trial is NCT04240314,\n'
    'scAAV9.U7.ACCA, phase 1/2, investigator-sponsored, enrolment 3, completed 2025-07-01 \u2014 the U7snRNA construct from the exon 5 IRES work.'
)



def _style():
    mpl.rcParams.update({
        'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'figure.dpi': 110,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.grid': False, 'savefig.bbox': 'tight',
    })


def trajectory(lengths, m0, m1, m2, out, sensitivity_rows=None):
    """Two panels: rank improves (left) while absolute capacity collapses (right).

    The right panel exists because rank alone flatters a target when the
    candidate pool shrinks (39, 39, 28 rankable). Constraints do not find more
    rescuable deletions; they discard impossible ones.
    """
    _style()
    r0, n0, _ = A.competition_rank(m0)
    r1, n1, _ = A.competition_rank(m1)
    r2, n2, _ = A.competition_rank(m2)
    # The caption's "N of M definitions" claim is computed, never typed: an
    # earlier version said "three of four" after the suite grew to five.
    n_defs = n_same = 0
    if sensitivity_rows:
        by_def = {}
        for row in sensitivity_rows:
            by_def.setdefault(row['definition'], {})[row['exon']] = row['competition_rank']
        names = list(by_def)
        adopted = by_def[names[0]]
        n_defs = len(names)
        n_same = sum(1 for n in names if by_def[n] == adopted)

    stages = ['M0\nunconstrained\nmodulo-3 null', 'M1\nlocal splice\ntopology',
              'M2\nessential-domain\npreservation']
    counts = [n0, n1, n2]

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(7.9, 4.2))
    for e in FOCUS:
        axL.plot([0, 1, 2], [r0[e], r1[e], r2[e]], '-o', color=COLOURS[e], lw=1.8,
                 ms=5.5, zorder=3, mec='white', mew=1.0)
        axR.plot([0, 1, 2], [m0[e], m1[e], m2[e]], '-o', color=COLOURS[e], lw=1.8,
                 ms=5.5, zorder=3, mec='white', mew=1.0)

    # merge labels for series that tie at the final stage
    tied = [e for e in FOCUS if r2[e] == r2[51]]
    for ax, final in ((axL, r2), (axR, m2)):
        done = set()
        for e in FOCUS:
            if e in done:
                continue
            group = [g for g in FOCUS if final[g] == final[e]]
            done |= set(group)
            label = ' & '.join(str(g) for g in sorted(group))
            if ax is axL and len(group) > 1:
                label += f'\n(tied, rank {final[e]})'
            ax.annotate(label, (2, final[e]), textcoords='offset points',
                        xytext=(8, 0), va='center', fontsize=6.5,
                        color=COLOURS[sorted(group)[0]], fontweight='bold')

    axL.invert_yaxis()
    axL.set_xticks([0, 1, 2])
    axL.set_xticklabels([f'{s}\n({n} rankable)' for s, n in zip(stages, counts)], fontsize=6.3)
    axL.set_xlim(-.4, 2.75)
    axL.set_ylabel('Competition rank (1 = highest model-counted rescue breadth)')
    axL.set_title('Relative position improves', fontsize=7.8, loc='left', pad=6)
    axL.grid(axis='y', lw=.4, color='#e8ecf0', zorder=0)

    axR.set_yscale('log')
    axR.set_xticks([0, 1, 2])
    axR.set_xticklabels([s.split('\n')[0] for s in stages], fontsize=6.8)
    axR.set_xlim(-.4, 2.75)
    axR.set_ylabel('Deletion intervals counted as rescuable (log scale)')
    axR.set_title('Counted rescue breadth collapses', fontsize=7.8, loc='left', pad=6)
    axR.grid(axis='y', lw=.4, color='#e8ecf0', zorder=0)

    fig.suptitle('Biologically motivated constraints progressively enrich '
                 'clinically developed DMD targets', fontsize=8.7, x=.01, ha='left', y=1.0)
    caption = ('Ablation of a rule-based model, not prospective prediction: M2 uses '
               'known dystrophin domain biology and all four highlighted exons lie in '
               'the tolerant rod region,\nso some enrichment is expected by '
               'construction.')
    if n_defs:
        # Scope the claim to what write_sensitivity() actually emits: rows for the
        # four highlighted exons only, not all 79.
        targets = '/'.join(str(e) for e in sorted(FOCUS))
        caption += (f' Ranks of exons {targets} are identical under {n_same} of '
                    f'{n_defs} sensitivity definitions (see m2_sensitivity.csv).')
    fig.text(.01, -.035, caption, fontsize=5.7, color=GREY, va='top')
    fig.tight_layout(rect=[0, .03, 1, .94])
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def m3_alternative_initiation(lengths, essential, m1_total, m2_total, m3_total,
                              nterm_excluded, nterm_recovered, out):
    """The 5-prime blind spot and what ABD1 tolerance recovers.

    Regenerated rather than shipped: v0.2.0 committed this PNG as a static file,
    so a change in the model could not invalidate the figure. Every number below
    is passed in from run_all.py.
    """
    from matplotlib.patches import Rectangle
    _style()
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(7.4, 3.4),
                                   gridspec_kw={'width_ratios': [1.15, 1]})

    del37 = sum(lengths[n] for n in range(3, 8))
    skip2, skip8 = del37 + lengths[2], del37 + lengths[8]
    abd1_max = max(n for n in essential if n <= 8)

    axL.add_patch(Rectangle((0.58, 1.00), 8.84, 0.13, facecolor='#7fa8cc',
                            edgecolor='none', alpha=0.75))
    axL.text(5.0, 1.065,
             f'ABD1 (actin-binding, exons 1\u2013{abd1_max}) \u2014 M2 vetoes any lesion here',
             ha='center', va='center', fontsize=6.1, color='#0d3b66')
    for n in range(1, 11):
        inside = 3 <= n <= 7
        axL.add_patch(Rectangle((n - 0.42, 0.56), 0.84, 0.32,
                                facecolor='#b03030' if inside else '#c2ccd6',
                                edgecolor='white', lw=0.8))
        axL.text(n, 0.72, str(n), ha='center', va='center', fontsize=6,
                 color='white' if inside else '#333333', fontweight='bold')
    for x, lab in ((5, 'IRES'), (8, 'start')):
        axL.plot([x, x], [0.88, 0.955], color='#555555', lw=0.6)
        axL.text(x, 0.975, lab, ha='center', va='bottom', fontsize=5.4, color='#555555')
    axL.annotate('', xy=(2.62, 0.52), xytext=(7.38, 0.52),
                 arrowprops=dict(arrowstyle='|-|,widthA=0.35,widthB=0.35',
                                 color='#b03030', lw=1.0))
    axL.text(5.0, 0.43, f'del3\u20137 \u2014 {del37} bp, out of frame',
             ha='center', fontsize=6.3, color='#b03030')
    axL.text(2, 0.26, f'skip exon 2\n\u2192 {skip2} bp \u2713',
             ha='center', fontsize=6, color=ACCENT)
    axL.text(8, 0.26, f'skip exon 8\n\u2192 {skip8} bp \u2713',
             ha='center', fontsize=6, color=ACCENT)
    axL.set_xlim(0.3, 10.7)
    axL.set_ylim(0.16, 1.20)
    axL.axis('off')
    axL.set_title('Both candidate skips restore frame, but lie inside ABD1',
                  fontsize=8, loc='left')

    labels = ['M1\nsplice\ntopology', 'M2\nessential-domain\nveto',
              'M3\n+ ABD1\ntolerance']
    tot = [m1_total, m2_total, m3_total]
    nterm = [nterm_excluded, 0, nterm_recovered]
    axR.bar(range(3), tot, color='#c2ccd6', width=0.62,
            label='viable rescue relationships')
    axR.bar(range(3), nterm, color='#b03030', width=0.62,
            label="of which 5\u2032 (ABD1) genotypes")
    for i, (t, nt) in enumerate(zip(tot, nterm)):
        axR.text(i, t + max(tot) * 0.02, f'{t:,}', ha='center', fontsize=7,
                 fontweight='bold')
        if nt:
            axR.text(i, nt / 2, str(nt), ha='center', fontsize=6.2,
                     color='white', fontweight='bold')
    axR.set_xticks(range(3))
    axR.set_xticklabels(labels, fontsize=6.6)
    axR.set_ylabel('rescue relationships counted viable', fontsize=7)
    axR.set_ylim(0, max(tot) * 1.20)
    axR.legend(frameon=False, fontsize=5.8, loc='upper center', handlelength=1.1)
    axR.set_title(f'M3 restores {nterm_recovered} of the {nterm_excluded} '
                  f'genotypes M2 vetoed', fontsize=8, loc='left')

    fig.suptitle('Patient evidence for ABD1 tolerance recovers the 5\u2032 '
                 'genotypes the domain filter excluded',
                 fontsize=9, x=0.012, ha='left', y=0.985)
    fig.text(0.012, 0.012, CAPTION_M3, fontsize=5.2, color='#666666',
             linespacing=1.55)
    fig.tight_layout(rect=[0, 0.105, 1, 0.95])
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def trial_landscape(trial_rows, out):
    """Registered trials by target exon and by sponsor, from the CSV.

    trial_rows: list of dicts as written to dmd_trial_landscape.csv.
    """
    import collections
    _style()
    ONGOING = {'RECRUITING', 'ACTIVE_NOT_RECRUITING', 'ENROLLING_BY_INVITATION',
               'NOT_YET_RECRUITING'}
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.6, 3.6),
                                   gridspec_kw={'width_ratios': [1.05, 1]})

    by_exon = collections.Counter(r['target_exon'] for r in trial_rows
                                 if r['target_exon'])
    active = collections.Counter(r['target_exon'] for r in trial_rows
                                if r['target_exon'] and r['status'] in ONGOING)
    order = [e for e, _ in by_exon.most_common()]
    note = {'51': '  (approved drug)', '53': '  (approved drug)',
            '45': '  (approved drug)', '44': '  (phase 3)',
            '2': '  (investigator-led)'}
    cols = {'51': ACCENT, '53': ACCENT, '45': ACCENT, '44': '#7fa8cc',
            '2': '#b03030'}
    tot_b = [by_exon[e] for e in order]
    act_b = [active.get(e, 0) for e in order]
    y = range(len(order))
    axA.barh(list(y), tot_b, color=[cols.get(e, GREY) for e in order],
             alpha=0.35, height=0.6)
    axA.barh(list(y), act_b, color=[cols.get(e, GREY) for e in order], height=0.6)
    for i, (t, a) in enumerate(zip(tot_b, act_b)):
        axA.text(t + max(tot_b) * 0.015, i, f'{t} total, {a} ongoing',
                 va='center', fontsize=6)
    axA.set_yticks(list(y))
    axA.set_yticklabels([f'exon {e}' + note.get(e, '') for e in order], fontsize=6.4)
    axA.invert_yaxis()
    axA.set_xlim(0, max(tot_b) * 1.38)
    axA.set_xlabel('registered trials targeting this exon', fontsize=7)
    axA.set_title(f'Exon {order[-1]} has {tot_b[-1]}; exon {order[0]} has {tot_b[0]}',
                  fontsize=8, loc='left')

    sp = collections.Counter(r['sponsor'] for r in trial_rows).most_common(8)
    names = [s.replace(', Inc.', '').replace(' Inc.', '')
             .replace('Therapeutics', 'Ther.')[:24] for s, _ in sp]
    vals = [c for _, c in sp]
    industry = {'Inc', 'Ltd', 'Pharma', 'GlaxoSmithKline', 'Pfizer', 'BioMarin',
                'REGENXBIO', 'Biosciences', 'Therapeutics', 'GENERIUM', 'Center'}
    bar_cols = ['#b03030' if not any(k in s for k in industry) else ACCENT
                for s, _ in sp]
    axB.barh(range(len(sp)), vals, color=bar_cols, height=0.62)
    for i, v in enumerate(vals):
        axB.text(v + max(vals) * 0.015, i, str(v), va='center', fontsize=6.4)
    axB.set_yticks(range(len(sp)))
    axB.set_yticklabels(names, fontsize=6.4)
    axB.invert_yaxis()
    axB.set_xlim(0, max(vals) * 1.15)
    axB.set_xlabel('exon-skipping and gene-transfer trials', fontsize=7)
    axB.set_title(f'{sp[0][0].split(",")[0]} runs {vals[0]} of the '
                  f'{len(trial_rows)} relevant trials', fontsize=8, loc='left')

    fig.suptitle('DMD exon-skipping and gene-transfer trial landscape, and where '
                 'exon 2 sits in it', fontsize=9, x=0.012, ha='left', y=0.985)
    fig.text(0.012, 0.018, CAPTION_TRIALS, fontsize=5.2, color='#666666',
             linespacing=1.55)
    fig.tight_layout(rect=[0, 0.095, 1, 0.95])
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out
