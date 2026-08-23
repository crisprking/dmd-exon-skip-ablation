"""M3: ABD1 tolerance in the 5-prime region, anchored to patient evidence.

WHAT M2 GETS WRONG
------------------
M2 vetoes any rescue whose skip or deletion touches an exon encoding an
essential domain. Applied to the N-terminal actin-binding domain (ABD1, exons
1-8), that makes every 5-prime genotype unrescuable by construction -- which
patient data contradict.

TWO EVIDENCE CLASSES, DIFFERENT GENOTYPES
-----------------------------------------
The literature supports ABD1-truncated dystrophin being functional by two
separate routes, and a model must distinguish them:

 canonical_truncated
   The canonical start (exon 1) survives and the skip restores frame, so
   translation proceeds normally but the product lacks part of ABD1. Evidence:
   a del3-9 patient was asymptomatic into his late twenties apart from mild
   cardiac change, and the authors proposed the 5-prime exons 3-7 hot spot as a
   multiexon-skipping target (Nakamura et al., J Hum Genet 2016, PMID 27009627).

 downstream_initiation
   The canonical start region is disrupted and translation begins downstream.
   Two documented sites:
     exon6_ires   initiation within exon 6 via a glucocorticoid-inducible IRES
                  in exon 5, giving a highly functional protein "missing half of
                  the canonical actin-binding domain 1"; requires exons 5-6
                  retained (Wein et al., Nat Med 2014, PMID 25108525).
     exon8_start  initiation at a start codon in exon 8, evidenced in del3-7
                  patients, where dystrophin was undetectable with antibodies to
                  the N-terminus and the 5-prime end of exon 8 but detected with
                  an antibody to the 3-prime end of exon 8 (Winnard et al.,
                  Am J Hum Genet 1995, PMID 7825572). Registry data: del3-7
                  shows prolonged ambulation relative to other exon-8-skippable
                  mutations, with elevated endogenous skipping in patient
                  myotubes (Wang et al., Hum Mutat 2018, PMID 29907980).

THE RULE
--------
An M2 veto is relaxed only when it is confined to ABD1 exons, the C-terminal
essential region is untouched, and at least one evidence class applies. The
C-terminal veto is never relaxed -- no analogous mechanism is documented there.

This is a literature-anchored tolerance rule, not a structural prediction. It
widens what counts as viable in the 5-prime region; whether that improves target
enrichment is measured, not assumed.
"""

INITIATION_SITES = {'exon6_ires': (6, (5, 6)), 'exon8_start': (8, (8,))}
ABD1_MAX_EXON = 8
CANONICAL_START_EXON = 1


def surviving_initiation_sites(deleted, skipped, sites=None):
    """Documented downstream initiation sites still usable after the lesion."""
    sites = INITIATION_SITES if sites is None else sites
    removed = set(deleted) | set(skipped)
    lesion_max = max(removed) if removed else 0
    return [n for n, (init_exon, req) in sorted(sites.items())
            if not (removed & set(req)) and lesion_max < init_exon]


def m3_rescues(L, deleted, skipped, essential, sites=None):
    """Does documented ABD1 tolerance make this M2-vetoed rescue viable?

    Returns (viable, evidence_class).
    """
    touched = (set(deleted) | {skipped}) & set(essential)
    if not touched:
        return False, 'not vetoed by M2'
    if any(n > ABD1_MAX_EXON for n in touched):
        return False, 'veto involves C-terminal essential region'
    removed = set(deleted) | {skipped}
    if CANONICAL_START_EXON not in removed:
        return True, 'canonical_truncated'
    usable = surviving_initiation_sites(deleted, [skipped], sites)
    if usable:
        return True, 'downstream_initiation:' + '+'.join(usable)
    return False, 'canonical start removed and no documented restart survives'
