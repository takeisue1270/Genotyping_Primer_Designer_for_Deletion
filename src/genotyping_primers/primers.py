"""Choosing the pair, and sizing the two bands it produces.

One PCR across the edit separates all three genotypes: the unedited allele
gives the long product, the edited allele a shorter one, and a heterozygote
both bands. The two lengths are the deliverable, so they are measured from the
actual sequences rather than asserted.

Where a primer may sit
----------------------

::

    ... [ search span ][ arm ][   deleted region   ][ arm ][ search span ] ...
          ^ forward                                          reverse ^
                      |<- clearance ->|

The ``arm`` blocks are excluded outright. They are the sequence a repair
template carries, so a primer inside one anneals to the donor as readily as to
the chromosome: leftover transfection reagent would amplify and every clone
would read as edited. Beyond the arm, a primer that sits too close is accepted
but flagged, because the junction is where indels accumulate and a primer site
a few bases from a Cas9 cut can be damaged along with it.
"""

from __future__ import annotations

import dataclasses
import logging
from dataclasses import dataclass

from .config import (
    KOD_ONE_ANNEALING_OFFSET,
    KOD_ONE_FALLBACK_LENGTH_RANGE,
    KOD_ONE_FALLBACK_TM_FLOOR,
    KOD_ONE_LAST_RESORT_GC_RANGE,
    KOD_ONE_LAST_RESORT_LENGTH_RANGE,
    KOD_ONE_LAST_RESORT_MAX_TM_DIFF,
    KOD_ONE_LAST_RESORT_TM_FLOOR,
    KOD_ONE_RELAXED_GC_RANGE,
    MIN_PRODUCT,
    PRIMER_HAIRPIN_MIN_LOOP,
    PRIMER_MAX_DIMER,
    PRIMER_MAX_HAIRPIN_STEM,
    PRIMER_MAX_HOMOPOLYMER,
    DesignConfig,
)
from .models import Deletion, Primer, PrimerPair, SpecificityHits, Target
from .sequtils import (
    ends_with_gc,
    find_all,
    gc_fraction,
    half_gc_fractions,
    is_unambiguous,
    longest_hairpin_stem,
    longest_homopolymer,
    melting_temp_nn,
    reverse_complement,
    self_dimer_3prime,
    three_prime_complementarity,
)
from .specificity import SpecificityChecker

logger = logging.getLogger(__name__)

#: Above this many exact matches to its 3' end, a primer's business end is
#: sitting in a repeat even if its full length is unique.
THREE_PRIME_MAX_HITS = 50

#: Two alternatives whose primers both start within this many bases of an
#: already-listed pair are the same design, not a second opinion.
ALTERNATIVE_MIN_GAP = 15

#: Clearance a primer is ranked towards. Above ``min_clearance`` a primer is
#: acceptable, but a junction indel is more likely to reach a primer 30 bp away
#: than one 150 bp away, so distance is preferred where it is free.
COMFORTABLE_CLEARANCE = 100

#: Products longer than this amplify slowly enough to be worth trading a
#: little primer quality against.
LONG_PRODUCT = 1_500


class PrimerError(RuntimeError):
    """Raised when the sequence cannot accommodate a primer search at all."""


def excluded_zone(target: Target, deletion: Deletion, config: DesignConfig) -> tuple[int, int]:
    """The half-open span no primer may overlap: the deletion plus both arms."""
    lo = max(0, deletion.start - config.homology_arm)
    hi = min(len(target), deletion.end + config.homology_arm)
    return lo, hi


def search_zones(
    target: Target, deletion: Deletion, config: DesignConfig
) -> tuple[tuple[int, int], tuple[int, int]]:
    """The two windows outside the excluded zone, as 0-based half-open spans.

    Both are clamped to the sequence, so a deletion near the end of a supplied
    contig yields a shorter window rather than an error - until there is no
    room at all, which is an error worth raising.
    """
    lo, hi = excluded_zone(target, deletion, config)
    span = config.search_span

    forward = (max(0, lo - span), lo)
    reverse = (hi, min(len(target), hi + span))

    min_len = config.length_range[0]
    if forward[1] - forward[0] < min_len:
        raise PrimerError(
            f"{target.name}: only {forward[1] - forward[0]} bp available upstream of the "
            f"excluded zone ({config.homology_arm} bp arm); at least {min_len} bp are "
            "needed. Supply more flanking sequence, or lower --arm."
        )
    if reverse[1] - reverse[0] < min_len:
        raise PrimerError(
            f"{target.name}: only {reverse[1] - reverse[0]} bp available downstream of the "
            f"excluded zone ({config.homology_arm} bp arm); at least {min_len} bp are "
            "needed. Supply more flanking sequence, or lower --arm."
        )
    return forward, reverse


def _gc_clamp_ok(sequence: str) -> bool:
    """1-3 G/C in the last five bases: enough to seat the 3' end, not enough to stick."""
    tail = sequence[-5:].upper()
    return 1 <= tail.count("G") + tail.count("C") <= 3


# --- The rules a primer must meet --------------------------------------------


@dataclass(frozen=True)
class PrimerCriteria:
    """One step of the ladder: the rules still being enforced.

    ``waives`` names the rules already given up, in the wording the run
    reports, so a design can say what it cost rather than only that it was
    relaxed.
    """

    tier: int
    length_range: tuple[int, int]
    tm_range: tuple[float, float]
    gc_range: tuple[float, float]
    gc_5prime_half: tuple[float, float] | None
    gc_3prime_half: tuple[float, float] | None
    #: Weaker form of the distribution rule: GC must merely not be piled at
    #: the 3' end, rather than sit inside the two bands.
    require_gc_towards_5prime: bool
    require_3prime_gc: bool
    check_structure: bool
    max_tm_diff: float
    waives: tuple[str, ...] = ()

    @property
    def label(self) -> str:
        return ", ".join(self.waives)


def strict_criteria(config: DesignConfig) -> PrimerCriteria:
    """Step 0: every rule the configuration asks for.

    In the default preset this is just the length, Tm and GC windows.
    """
    return PrimerCriteria(
        tier=0,
        length_range=config.length_range,
        tm_range=config.tm_range,
        gc_range=config.gc_range,
        gc_5prime_half=config.gc_5prime_half,
        gc_3prime_half=config.gc_3prime_half,
        require_gc_towards_5prime=config.require_gc_towards_5prime,
        require_3prime_gc=config.require_3prime_gc,
        check_structure=config.check_structure,
        max_tm_diff=config.max_tm_diff,
    )


def relaxation_ladder(config: DesignConfig) -> list[PrimerCriteria]:
    """The steps to try, strictest first.

    Without ``config.relax`` there is one step and nothing is ever relaxed. With
    it, the order is the KOD One manual's list read from the bottom up, so a
    rule is only given up while every rule above it still holds: the 3'-terminal
    base first, then the GC distribution, then the GC content, and last the
    length and Tm the manual puts at the top. Nothing here tightens a value the
    caller set: each step widens a window or drops a requirement, and a window
    that is already wider is kept. Hairpins and dimers are not relaxed.
    """
    strict = strict_criteria(config)
    if not config.relax:
        return [strict]

    rungs = [strict]
    waived: list[str] = []

    def rung(**changes) -> None:
        rungs.append(
            dataclasses.replace(rungs[-1], tier=len(rungs), waives=tuple(waived), **changes)
        )

    # 4. the 3'-terminal G or C.
    if strict.require_3prime_gc:
        waived.append("3'-terminal G/C")
        rung(require_3prime_gc=False)

    # 3. the GC distribution: first as bands, then as a direction only.
    if strict.gc_5prime_half is not None or strict.gc_3prime_half is not None:
        waived.append("GC distribution bands")
        rung(gc_5prime_half=None, gc_3prime_half=None)
        waived[-1] = "GC distribution"
        rung(require_gc_towards_5prime=False)

    # 2. the GC content window.
    gc_lo, gc_hi = strict.gc_range
    relaxed_gc = (
        min(gc_lo, KOD_ONE_RELAXED_GC_RANGE[0]),
        max(gc_hi, KOD_ONE_RELAXED_GC_RANGE[1]),
    )
    if relaxed_gc != strict.gc_range:
        waived.append(f"GC content ({relaxed_gc[0] * 100:.0f}-{relaxed_gc[1] * 100:.0f} %)")
        rung(gc_range=relaxed_gc)

    # 1. length and Tm, the rules the manual puts first: down to the general
    #    protocol's 22-35 mer above 63 C, then to a conventional primer.
    for lengths_floor, tm_floor, gc_window, tm_diff in (
        (KOD_ONE_FALLBACK_LENGTH_RANGE, KOD_ONE_FALLBACK_TM_FLOOR, None, None),
        (
            KOD_ONE_LAST_RESORT_LENGTH_RANGE,
            KOD_ONE_LAST_RESORT_TM_FLOOR,
            KOD_ONE_LAST_RESORT_GC_RANGE,
            KOD_ONE_LAST_RESORT_MAX_TM_DIFF,
        ),
    ):
        previous = rungs[-1]
        lengths = (
            min(previous.length_range[0], lengths_floor[0]),
            max(previous.length_range[1], lengths_floor[1]),
        )
        tm = (min(previous.tm_range[0], tm_floor), previous.tm_range[1])
        changes: dict[str, object] = {}
        if lengths != previous.length_range:
            changes["length_range"] = lengths
        if tm != previous.tm_range:
            changes["tm_range"] = tm
        if gc_window is not None:
            widened = (
                min(previous.gc_range[0], gc_window[0]),
                max(previous.gc_range[1], gc_window[1]),
            )
            if widened != previous.gc_range:
                changes["gc_range"] = widened
        if tm_diff is not None and tm_diff > previous.max_tm_diff:
            changes["max_tm_diff"] = tm_diff
        if not changes:
            continue
        # One entry, rewritten as it loosens: the last step's Tm is the only
        # one worth reporting.
        entry = f"Tm >= {tm[0]:.0f} C, {lengths[0]}-{lengths[1]} mer"
        if waived and waived[-1].startswith("Tm >="):
            waived[-1] = entry
        else:
            waived.append(entry)
        rung(**changes)

    return rungs


def _structure_ok(sequence: str) -> bool:
    """No hairpin and no self-dimer. Never traded away on the ladder.

    A primer that folds back on itself, or extends on another copy of itself,
    consumes the reaction instead of the template; relaxing this to reach a Tm
    would buy a number on paper and no band on the gel.
    """
    if longest_hairpin_stem(sequence, min_loop=PRIMER_HAIRPIN_MIN_LOOP) > PRIMER_MAX_HAIRPIN_STEM:
        return False
    return self_dimer_3prime(sequence) <= PRIMER_MAX_DIMER


def _gc_skew_ok(sequence: str, criteria: PrimerCriteria) -> bool:
    """The GC-distribution rule, in whichever form this step keeps."""
    if (
        criteria.gc_5prime_half is None
        and criteria.gc_3prime_half is None
        and not criteria.require_gc_towards_5prime
    ):
        return True
    gc5, gc3 = half_gc_fractions(sequence)
    if criteria.gc_5prime_half is not None:
        lo, hi = criteria.gc_5prime_half
        if not lo <= gc5 <= hi:
            return False
    if criteria.gc_3prime_half is not None:
        lo, hi = criteria.gc_3prime_half
        if not lo <= gc3 <= hi:
            return False
    if criteria.require_gc_towards_5prime and gc3 > gc5:
        return False
    return True


def _prefers_5prime_gc(config: DesignConfig) -> bool:
    return (
        config.gc_5prime_half is not None
        or config.gc_3prime_half is not None
        or config.require_gc_towards_5prime
    )


def _quality(tm: float, gc: float, config: DesignConfig, sequence: str = "") -> float:
    """Higher is better. Tm proximity dominates; GC near 50 % breaks ties.

    When the configuration cares where the GC sits, a primer leaning to its 5'
    end is preferred even on ladder steps that no longer require it.
    """
    score = -abs(tm - config.tm_target) - 2.0 * abs(gc - 0.5)
    if sequence and _prefers_5prime_gc(config):
        gc5, gc3 = half_gc_fractions(sequence)
        score -= max(0.0, gc3 - gc5)
    return score


def enumerate_candidates(
    sequence: str,
    zone: tuple[int, int],
    strand: int,
    config: DesignConfig,
    criteria: PrimerCriteria | None = None,
) -> list[Primer]:
    """Every acceptable primer in ``zone``, best first.

    ``strand`` is +1 for the forward primer (reads along the sequence) and -1
    for the reverse primer (the reverse complement is what gets ordered).
    ``start``/``end`` are offsets into ``sequence`` either way. With no
    ``criteria`` every rule the configuration asks for is applied.
    """
    criteria = criteria or strict_criteria(config)
    lo, hi = zone
    min_len, max_len = criteria.length_range
    tm_lo, tm_hi = criteria.tm_range
    gc_lo, gc_hi = criteria.gc_range
    rung = criteria.label

    candidates: list[tuple[float, Primer]] = []
    for start in range(lo, hi - min_len + 1):
        for length in range(min_len, max_len + 1):
            end = start + length
            if end > hi:
                break
            window = sequence[start:end].upper()
            if not is_unambiguous(window):
                continue
            ordered = window if strand >= 0 else reverse_complement(window)
            if longest_homopolymer(ordered) >= PRIMER_MAX_HOMOPOLYMER:
                continue
            gc = gc_fraction(ordered)
            if not gc_lo <= gc <= gc_hi:
                continue
            if not _gc_skew_ok(ordered, criteria):
                continue
            if criteria.require_3prime_gc and not ends_with_gc(ordered):
                continue
            if not _gc_clamp_ok(ordered):
                continue
            tm = melting_temp_nn(ordered, primer_nm=config.primer_nm)
            if not tm_lo <= tm <= tm_hi:
                continue
            # Last, because it is the most expensive test by far.
            if criteria.check_structure and not _structure_ok(ordered):
                continue
            candidates.append(
                (
                    _quality(tm, gc, config, ordered),
                    Primer(
                        name="",
                        sequence=ordered,
                        start=start,
                        end=end,
                        strand=1 if strand >= 0 else -1,
                        tm=tm,
                        gc=gc,
                        tier=criteria.tier,
                        relaxed=rung,
                    ),
                )
            )

    candidates.sort(key=lambda item: item[1].start)
    candidates.sort(key=lambda item: item[0], reverse=True)
    return [primer for _, primer in candidates]


def _spread(primers: list[Primer], limit: int, min_gap: int = ALTERNATIVE_MIN_GAP) -> list[Primer]:
    """Trim to ``limit`` candidates that do not all start at the same base.

    Consecutive offsets give near-identical primers, so if the best one fails
    the specificity check its neighbours almost certainly will too. Spacing the
    shortlist out means each request buys an independent answer.
    """
    chosen: list[Primer] = []
    for primer in primers:
        if len(chosen) >= limit:
            break
        if all(abs(primer.start - other.start) >= min_gap for other in chosen):
            chosen.append(primer)
    for primer in primers:  # backfill if the zone was too cramped to space them
        if len(chosen) >= limit:
            break
        if primer not in chosen:
            chosen.append(primer)
    return chosen


#: Share of the shortlist the strictest step that yields anything may fill.
#: The rest is left for looser steps, so the specificity check has an
#: alternative when every strict primer turns out to be promiscuous.
STRICT_SHORTLIST_SHARE = 0.7


def shortlist(
    sequence: str,
    zone: tuple[int, int],
    strand: int,
    config: DesignConfig,
) -> list[Primer]:
    """Candidates to put through the specificity check, strictest step first.

    With a single step (the default preset) this is the ranked list thinned by
    ``_spread``. With a ladder it walks the steps until the budget is full,
    reserving part of it for steps looser than the first that yields anything.
    """
    limit = config.candidates_per_side
    ladder = relaxation_ladder(config)

    if len(ladder) == 1:
        return _spread(enumerate_candidates(sequence, zone, strand, config, ladder[0]), limit)

    chosen: list[Primer] = []
    seen: set[str] = set()
    by_tier: list[list[Primer]] = []
    quota = limit

    for criteria in ladder:
        if len(chosen) >= limit:
            break
        found = [
            primer
            for primer in enumerate_candidates(sequence, zone, strand, config, criteria)
            if primer.sequence not in seen
        ]
        by_tier.append(found)
        if not found:
            continue
        if not chosen:
            quota = max(1, int(round(limit * STRICT_SHORTLIST_SHARE)))
        take = _spread(found, min(quota, limit - len(chosen)))
        chosen.extend(take)
        seen.update(primer.sequence for primer in take)
        quota = limit

    # Backfill if the ladder as a whole was too cramped to space them out.
    for found in by_tier:
        for primer in found:
            if len(chosen) >= limit:
                break
            if primer.sequence in seen:
                continue
            chosen.append(primer)
            seen.add(primer.sequence)

    chosen.sort(
        key=lambda primer: (
            primer.tier,
            -_quality(primer.tm, primer.gc, config, primer.sequence),
        )
    )
    return chosen


def _with_clearance(primers: list[Primer], boundary: int, forward: bool) -> list[Primer]:
    """Record each primer's distance from the excluded zone."""
    return [
        primer.with_clearance(
            boundary - primer.end if forward else primer.start - boundary
        )
        for primer in primers
    ]


def collect_candidates(
    target: Target, deletion: Deletion, config: DesignConfig
) -> tuple[list[Primer], list[Primer]]:
    """The shortlist put forward for the specificity check, both sides."""
    forward_zone, reverse_zone = search_zones(target, deletion, config)
    lo, hi = excluded_zone(target, deletion, config)

    forward = shortlist(target.sequence, forward_zone, 1, config)
    reverse = shortlist(target.sequence, reverse_zone, -1, config)
    return _with_clearance(forward, lo, True), _with_clearance(reverse, hi, False)


def _locate(sequence: str, primer: Primer) -> int | None:
    """Where ``primer`` anneals in ``sequence``, or ``None`` if not exactly once.

    Two sites are as useless as none here: the amplicon length would be
    ambiguous, so the pair is rejected rather than sized from the first hit.
    """
    target = primer.top_strand()
    hits = find_all(sequence.upper(), target)
    return hits[0] if len(hits) == 1 else None


def _primer_warnings(primer: Primer, config: DesignConfig) -> list[str]:
    side = "forward" if primer.strand >= 0 else "reverse"
    warnings: list[str] = []

    if primer.clearance < config.min_clearance:
        if config.homology_arm:
            warnings.append(
                f"the {side} primer anneals {primer.clearance} bp from the "
                f"{config.homology_arm} bp homology arm (under the {config.min_clearance} bp "
                "asked for): it is clear of the repair template, but a junction indel or "
                "resection past the intended cut could still reach it"
            )
        else:
            warnings.append(
                f"the {side} primer anneals {primer.clearance} bp from the deleted region "
                f"(under the {config.min_clearance} bp asked for), and no homology arm was "
                "declared: if a repair template is used, check that this primer does not "
                "overlap it, or re-run with --arm set"
            )

    if primer.tier > 0:
        warnings.append(
            f"the {side} primer was found only after relaxing the KOD One rules "
            f"({primer.relaxed}); its Tm is {primer.tm:.1f} C, so anneal at "
            f"{primer.tm - KOD_ONE_ANNEALING_OFFSET:.0f} C or below"
        )

    hits = primer.specificity
    if hits is None or not hits.checked:
        reason = hits.error if hits and hits.error else "not checked"
        warnings.append(f"the {side} primer's specificity is unknown ({reason})")
    elif not primer.is_specific(config.max_hits):
        warnings.append(f"the {side} primer is not unique - {hits.describe()}")
    elif hits.three_prime is not None and hits.three_prime > THREE_PRIME_MAX_HITS:
        warnings.append(
            f"the {side} primer is unique over its full length, but its 3' "
            f"{hits.three_prime_length} nt occur {hits.three_prime} times in the genome, "
            "which is where mispriming starts"
        )
    return warnings


def rank_pairs(
    target: Target,
    deletion: Deletion,
    edited: str,
    config: DesignConfig,
    candidates: tuple[list[Primer], list[Primer]],
    name: str = "",
) -> tuple[list[PrimerPair], list[str]]:
    """Every workable combination, best first, each carrying its own warnings.

    Nothing is filtered on the strength of a warning. A pair that sits close to
    the junction, or whose specificity could not be established, is ranked
    below a clean one but still offered, because on a cramped locus it may be
    the only thing available - and a warning that is read beats a design that
    silently did not appear.
    """
    forward, reverse = candidates
    notes: list[str] = []
    ladder = relaxation_ladder(config)

    if not forward or not reverse:
        side = "upstream" if not forward else "downstream"
        hint = ""
        if config.polymerase == "kod-one":
            hint = (
                "; every relaxation step was tried" if config.relax
                else "; --no-relax was set, so the KOD One rules were not relaxed"
            )
        notes.append(
            f"no primer passed the Tm/GC filters on the {side} side{hint}; "
            "widen --tm-range or --gc-range, or --span for more sequence to search"
        )
        return [], notes

    label = name or target.name
    scored: list[tuple[float, PrimerPair]] = []
    rejected_dimer = 0

    for fwd in forward:
        for rev in reverse:
            delta = abs(fwd.tm - rev.tm)
            # A looser step may carry a looser Tm match; the pair gets the
            # looser of its two primers' limits.
            allowed_diff = max(ladder[fwd.tier].max_tm_diff, ladder[rev.tier].max_tm_diff)
            if delta > allowed_diff:
                continue
            if three_prime_complementarity(fwd.sequence, rev.sequence) > PRIMER_MAX_DIMER:
                rejected_dimer += 1
                continue

            # Size both products from the sequences themselves. The unedited
            # amplicon is read off the target; the edited one off the edited
            # allele, where both primers must still occur exactly once.
            wt_product = rev.end - fwd.start
            edited_forward = _locate(edited, fwd)
            edited_reverse = _locate(edited, rev)
            if edited_forward is None or edited_reverse is None:
                continue
            ko_product = edited_reverse + rev.length - edited_forward
            if ko_product != wt_product - deletion.net_change:
                # The two routes to the same number disagree, so neither is
                # trustworthy; drop the pair rather than report either.
                continue

            warnings = _primer_warnings(fwd, config) + _primer_warnings(rev, config)
            if ko_product < MIN_PRODUCT:
                warnings.append(
                    f"the edited band is only {ko_product} bp and may run off the gel; "
                    "increase --span to push the primers further out"
                )
            if wt_product > config.max_product_warn:
                warnings.append(
                    f"the unedited band is {wt_product:,} bp, long enough that a failed "
                    "reaction and a deleted allele can look alike; keep a positive control "
                    "on the gel, or lower --span"
                )

            # Ranking, in order of what it costs to get wrong: a primer that is
            # not unique, or that sits inside the clearance the user asked for,
            # is pushed below every clean pair. Among clean pairs, Tm and GC
            # decide, then distance from the junction, then amplicon length.
            #
            # On a ladder, a pair built from stricter steps beats a looser one,
            # but never outweighs the specificity and clearance penalties.
            score = (
                _quality(fwd.tm, fwd.gc, config, fwd.sequence)
                + _quality(rev.tm, rev.gc, config, rev.sequence)
                - delta
                - min(40.0, 15.0 * (fwd.tier + rev.tier))
                - 100.0 * (not fwd.is_specific(config.max_hits))
                - 100.0 * (not rev.is_specific(config.max_hits))
                - 50.0 * (fwd.clearance < config.min_clearance)
                - 50.0 * (rev.clearance < config.min_clearance)
                - 0.01 * max(0, COMFORTABLE_CLEARANCE - fwd.clearance)
                - 0.01 * max(0, COMFORTABLE_CLEARANCE - rev.clearance)
                - 0.001 * max(0, wt_product - LONG_PRODUCT)
            )
            scored.append(
                (
                    score,
                    PrimerPair(
                        forward=fwd,
                        reverse=rev,
                        wt_product=wt_product,
                        ko_product=ko_product,
                        deletion_length=deletion.length,
                        insert_length=deletion.insert_length,
                        warnings=tuple(warnings),
                        score=score,
                    ),
                )
            )

    if not scored:
        detail = (
            f" ({rejected_dimer} combination(s) were dropped for 3'-end dimerisation)"
            if rejected_dimer
            else ""
        )
        notes.append(
            f"no primer combination satisfied the {config.max_tm_diff} C Tm match "
            f"without dimerising{detail}; raise --max-tm-diff or widen --tm-range"
        )
        return [], notes

    scored.sort(key=lambda item: item[0], reverse=True)

    # Alternatives should be independent designs, not the same pair shifted a
    # base or two: at least one of the two primers has to move meaningfully.
    chosen: list[PrimerPair] = []
    for _, pair in scored:
        if any(
            abs(pair.forward.start - other.forward.start) < ALTERNATIVE_MIN_GAP
            and abs(pair.reverse.start - other.reverse.start) < ALTERNATIVE_MIN_GAP
            for other in chosen
        ):
            continue
        chosen.append(pair)
        if len(chosen) > config.alternatives:
            break

    # Name by sequence, not by position in the list. Neighbouring pairs often
    # share one primer, and giving the same oligo two names is how it ends up
    # on the order form twice.
    names: dict[str, str] = {}
    used_by: dict[str, list[int]] = {}
    for index, pair in enumerate(chosen, start=1):
        suffix = "" if index == 1 else str(index)
        renamed: dict[str, Primer] = {}
        for role, tag, primer in (
            ("forward", "F", pair.forward),
            ("reverse", "R", pair.reverse),
        ):
            name = names.get(primer.sequence)
            if name is None:
                name = f"{label}_{tag}{suffix}"
                names[primer.sequence] = name
            used_by.setdefault(name, []).append(index)
            renamed[role] = primer.renamed(name)
        chosen[index - 1] = dataclasses.replace(pair, **renamed)

    for name, pairs_using in used_by.items():
        if len(pairs_using) > 1:
            listed = ", ".join(str(i) for i in pairs_using)
            notes.append(f"{name} is the same oligo in pairs {listed}; order it once.")

    return chosen, notes


def annotate_specificity(
    candidates: tuple[list[Primer], list[Primer]], checker: SpecificityChecker
) -> tuple[list[Primer], list[Primer]]:
    """Run the check once for every candidate and attach the counts."""
    forward, reverse = candidates
    sequences = [primer.sequence for primer in forward + reverse]
    if not sequences:
        return forward, reverse
    logger.info(
        "checking %d primer candidate(s) against %s", len(set(sequences)), checker.source
    )
    hits: dict[str, SpecificityHits] = checker.counts(sequences)
    return (
        [p.with_specificity(hits.get(p.sequence.upper())) for p in forward],
        [p.with_specificity(hits.get(p.sequence.upper())) for p in reverse],
    )


__all__ = [
    "PrimerError",
    "THREE_PRIME_MAX_HITS",
    "annotate_specificity",
    "collect_candidates",
    "enumerate_candidates",
    "excluded_zone",
    "rank_pairs",
    "search_zones",
]
