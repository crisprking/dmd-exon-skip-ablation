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
