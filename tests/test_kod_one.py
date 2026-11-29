"""The KOD One preset, and the proof that the default preset did not move."""

from __future__ import annotations

import re

import pytest

from genotyping_primers.cli import main
from genotyping_primers.config import (
    KOD_ONE_LAST_RESORT_TM_FLOOR,
    PRIMER_GC_RANGE,
    PRIMER_LENGTH_RANGE,
    PRIMER_MAX_TM_DIFF,
    PRIMER_TM_RANGE,
    PRIMER_TM_TARGET,
    DesignConfig,
)
from genotyping_primers.design import design, prepare, resolve_span
from genotyping_primers.models import Primer, Target
from genotyping_primers.primers import (
    PrimerCriteria,
    _structure_ok,
    enumerate_candidates,
    relaxation_ladder,
    shortlist,
    strict_criteria,
)
from genotyping_primers.sequtils import (
    ends_with_gc,
    half_gc_fractions,
    longest_hairpin_stem,
    self_dimer_3prime,
)

# --- the default preset is untouched --------------------------------------------


def test_default_values_are_the_generic_ones():
    config = DesignConfig()
    assert config.polymerase == "default"
    assert config.length_range == PRIMER_LENGTH_RANGE == (20, 30)
    assert config.tm_target == PRIMER_TM_TARGET == 60.0
    assert config.tm_range == PRIMER_TM_RANGE == (58.0, 62.0)
    assert config.gc_range == PRIMER_GC_RANGE == (0.40, 0.60)
    assert config.max_tm_diff == PRIMER_MAX_TM_DIFF == 3.0
    assert config.primer_nm == 250.0
    assert config.max_product_warn == 3_000


def test_default_preset_enables_none_of_the_kod_one_rules():
    config = DesignConfig()
    assert config.gc_5prime_half is None
    assert config.gc_3prime_half is None
    assert not config.require_gc_towards_5prime
    assert not config.require_3prime_gc
    assert not config.check_structure
    assert not config.relax


def test_default_preset_has_a_single_step_and_no_relaxation():
    ladder = relaxation_ladder(DesignConfig())
    assert len(ladder) == 1
    assert ladder[0].tier == 0
    assert ladder[0].waives == ()


def test_default_cli_designs_a_tm_60_pair(tmp_path, make_sequence, capsys):
    path = tmp_path / "locus.fa"
    path.write_text(">t\n" + make_sequence(8_000, seed=7) + "\n", encoding="utf-8")
    code = main(["--sequence", str(path), "--delete", "4001-4500", "--specificity", "local"])
    out = capsys.readouterr().out
    assert code == 0
    assert "KOD One" not in out
    tms = [float(t) for t in re.findall(r"Tm (\d+\.\d)", out)]
    assert tms and all(58.0 <= tm <= 62.0 for tm in tms)


# --- the preset itself ----------------------------------------------------------


def test_kod_one_preset_values():
    config = DesignConfig.kod_one()
    assert config.polymerase == "kod-one"
    assert config.length_range == (25, 35)
    assert config.tm_target == 65.0
    assert config.tm_range[0] == 65.0
    assert config.gc_range == (0.45, 0.60)
    assert config.gc_5prime_half == (0.60, 0.70)
    assert config.gc_3prime_half == (0.40, 0.50)
    assert config.require_3prime_gc
    assert config.require_gc_towards_5prime
    assert config.check_structure
    assert config.relax
    assert config.max_tm_diff == 2.0
    assert config.primer_nm == 500.0
    # 5 s/kb: a 40 s extension covers about 8 kb.
    assert config.max_product_warn == 8_000


def test_preset_values_can_be_overridden():
    config = DesignConfig.kod_one(length_range=(28, 32), relax=False)
    assert config.length_range == (28, 32)
    assert not config.relax
    assert config.tm_range[0] == 65.0  # the rest of the preset is kept


def test_unknown_polymerase_is_rejected():
    with pytest.raises(ValueError, match="polymerase"):
        DesignConfig(polymerase="taq")


# --- the relaxation ladder ------------------------------------------------------


def test_ladder_gives_rules_up_from_the_bottom_of_the_manual_list():
    ladder = relaxation_ladder(DesignConfig.kod_one())
    assert [rung.tier for rung in ladder] == list(range(len(ladder)))
    assert len(ladder) == 7

    # Step 1: only the 3'-terminal base goes.
    assert ladder[1].waives == ("3'-terminal G/C",)
    assert not ladder[1].require_3prime_gc
    assert ladder[1].gc_5prime_half is not None

    # Steps 2-3: the GC distribution, first as bands, then as a direction.
    assert ladder[2].waives[-1] == "GC distribution bands"
    assert ladder[2].gc_5prime_half is None and ladder[2].require_gc_towards_5prime
    assert ladder[3].waives[-1] == "GC distribution"
    assert not ladder[3].require_gc_towards_5prime

    # Step 4: the GC window widens, length and Tm still intact.
    assert ladder[4].waives[-1].startswith("GC content")
    assert ladder[4].gc_range == (0.40, 0.65)
    assert ladder[4].length_range == ladder[0].length_range
    assert ladder[4].tm_range == ladder[0].tm_range

    # Steps 5-6: length and Tm go last, to the general protocol and then below it.
    assert ladder[5].tm_range[0] == 63.0
    assert ladder[5].length_range == (22, 35)
    assert ladder[6].tm_range[0] == KOD_ONE_LAST_RESORT_TM_FLOOR == 60.0
    assert ladder[6].length_range == (20, 40)
    assert ladder[6].max_tm_diff == 3.0
    assert ladder[6].waives[-1].startswith("Tm >= 60")


def test_every_step_only_loosens_the_one_before():
    ladder = relaxation_ladder(DesignConfig.kod_one())
    for tighter, looser in zip(ladder, ladder[1:], strict=False):
        assert looser.length_range[0] <= tighter.length_range[0]
        assert looser.length_range[1] >= tighter.length_range[1]
        assert looser.tm_range[0] <= tighter.tm_range[0]
        assert looser.gc_range[0] <= tighter.gc_range[0]
        assert looser.gc_range[1] >= tighter.gc_range[1]
        assert looser.max_tm_diff >= tighter.max_tm_diff
        assert looser.check_structure and tighter.check_structure
        assert len(looser.waives) >= len(tighter.waives)


def test_hairpins_are_rejected_on_every_step():
    assert all(rung.check_structure for rung in relaxation_ladder(DesignConfig.kod_one()))


def test_no_relax_leaves_only_the_strict_step():
    ladder = relaxation_ladder(DesignConfig.kod_one(relax=False))
    assert len(ladder) == 1
    assert ladder[0].waives == ()
    assert ladder[0].check_structure


def test_a_wider_user_window_is_kept_by_the_ladder():
    config = DesignConfig.kod_one(gc_range=(0.30, 0.70), tm_range=(62.0, 72.0))
    ladder = relaxation_ladder(config)
    for rung in ladder:
        assert rung.gc_range[0] <= 0.30 and rung.gc_range[1] >= 0.70
    # No GC-content step is added when the window is already wider.
    assert not any(step.waives and step.waives[-1].startswith("GC content") for step in ladder)


# --- the rules on real candidates -----------------------------------------------


def _forward_zone_candidates(sequence, config, criteria=None):
    return enumerate_candidates(sequence, (0, 3_000), 1, config, criteria)


def test_strict_candidates_meet_every_manual_rule(sequence):
    config = DesignConfig.kod_one()
    found = _forward_zone_candidates(sequence, config)
    assert found, "the fixture sequence should offer some strict KOD One primers"
    for primer in found:
        assert 25 <= primer.length <= 35
        assert primer.tm >= 65.0
        assert 0.45 <= primer.gc <= 0.60
        assert ends_with_gc(primer.sequence)
        gc5, gc3 = half_gc_fractions(primer.sequence)
        assert 0.60 <= gc5 <= 0.70
        assert 0.40 <= gc3 <= 0.50
        assert longest_hairpin_stem(primer.sequence) <= 4
        assert primer.tier == 0
        assert primer.relaxed == ""


def test_default_candidates_are_not_held_to_the_kod_one_rules(sequence):
    found = _forward_zone_candidates(sequence, DesignConfig())
    assert found
    assert all(20 <= primer.length <= 30 for primer in found)
    assert all(58.0 <= primer.tm <= 62.0 for primer in found)
    # Without the 3'-terminal rule, some of them end in A or T.
    assert any(not ends_with_gc(primer.sequence) for primer in found)


def test_relaxed_steps_admit_primers_the_strict_step_refuses(sequence):
    config = DesignConfig.kod_one()
    ladder = relaxation_ladder(config)
    strict = {p.sequence for p in _forward_zone_candidates(sequence, config, ladder[0])}
    loose = {p.sequence for p in _forward_zone_candidates(sequence, config, ladder[1])}
    assert strict <= loose
    assert loose - strict, "dropping the 3'-terminal rule should admit more primers"
    extra = _forward_zone_candidates(sequence, config, ladder[1])
    tagged = [p for p in extra if p.sequence not in strict]
    assert all(p.tier == 1 and p.relaxed == "3'-terminal G/C" for p in tagged)


def test_shortlist_puts_stricter_steps_first_and_tags_them(sequence):
    config = DesignConfig.kod_one()
    chosen = shortlist(sequence, (0, 3_000), 1, config)
    assert chosen
    tiers = [p.tier for p in chosen]
    assert tiers == sorted(tiers)
    assert len({p.sequence for p in chosen}) == len(chosen)


def test_shortlist_for_the_default_preset_is_the_plain_spread(sequence):
    config = DesignConfig()
    chosen = shortlist(sequence, (0, 3_000), 1, config)
    assert 0 < len(chosen) <= config.candidates_per_side
    assert all(p.tier == 0 and p.relaxed == "" for p in chosen)


# --- structure helpers ----------------------------------------------------------


def test_hairpin_stem_is_measured():
    assert longest_hairpin_stem("GCGCGCAAAAGCGCGC") >= 6
    assert longest_hairpin_stem("ACACACACACACACAC") <= 2


def test_a_palindromic_3prime_end_is_a_self_dimer():
    assert self_dimer_3prime("ACGTTGCAGGATCC") == 6  # ...GGATCC pairs with itself
    assert self_dimer_3prime("ACGTTGCAGGATCA") == 0
    assert self_dimer_3prime("A") == 0


def test_structure_check_rejects_folding_and_dimerising_primers():
    assert not _structure_ok("TTTTGCGCGCAAAAGCGCGCAAAAA")  # 6-bp stem
    assert not _structure_ok("ACGTTGCAGTAGCTAGGAATTC"[:-6] + "GGATCC")  # palindromic 3' end
    assert _structure_ok("ACGTTGCAGTAGCTAGGACTGAAC")


# --- end to end -----------------------------------------------------------------


def _run(sequence: str, config: DesignConfig, spec: str = "4001-4500"):
    target = Target(name="synthetic", sequence=sequence, source="fixture")
    start, end = resolve_span(target, spec)
    target, deletion = prepare(target, start, end)
    return design(target, deletion, config)


def test_kod_one_design_returns_a_pair_that_meets_the_manual(sequence):
    result = _run(sequence, DesignConfig.kod_one(specificity="local"))
    assert result.pairs
    best = result.best
    for primer in (best.forward, best.reverse):
        if primer.tier == 0:
            assert primer.tm >= 65.0
            assert 25 <= primer.length <= 35
            assert ends_with_gc(primer.sequence)
    assert abs(best.forward.tm - best.reverse.tm) <= 3.0


def test_kod_one_design_notes_the_annealing_temperature_and_extension(sequence):
    result = _run(sequence, DesignConfig.kod_one(specificity="local"))
    note = next(n for n in result.notes if n.startswith("KOD One conditions"))
    best = result.best
    anneal = min(best.forward.tm, best.reverse.tm) - 5
    assert f"anneal at {anneal:.0f} C" in note
    assert "5 s/kb" in note
    assert "68 C" in note


def test_default_design_carries_no_kod_one_note(sequence):
    result = _run(sequence, DesignConfig(specificity="local"))
    assert not any("KOD One" in note for note in result.notes)


def test_a_relaxed_primer_carries_a_warning_naming_the_rules_given_up(sequence):
    # Forbid every strict primer by demanding an impossible Tm floor on step 0,
    # so the ladder has to fall through to a looser step.
    config = DesignConfig.kod_one(specificity="local", tm_range=(65.0, 72.0))
    result = _run(sequence, config)
    for pair in result.pairs:
        for primer in (pair.forward, pair.reverse):
            if primer.tier > 0:
                assert any("relaxing the KOD One rules" in w for w in pair.warnings)
                assert primer.relaxed in " ".join(pair.warnings)


def test_no_relax_with_an_impossible_rule_reports_it(sequence):
    config = DesignConfig.kod_one(
        specificity="local", relax=False, tm_range=(88.0, 90.0)
    )
    result = _run(sequence, config)
    assert not result.pairs
    assert any("--no-relax" in note for note in result.notes)


FLAG = "long enough that a failed reaction"


def test_the_unedited_band_warning_moves_to_8_kb_for_kod_one(make_sequence):
    sequence = make_sequence(14_000, seed=3)

    # Primers beyond 1,500 bp arms: the unedited band is over 3.5 kb, under 8 kb.
    mid = dict(homology_arm=1_500, search_span=600, specificity="local")
    default = _run(sequence, DesignConfig(**mid), "7001-7500")
    kod = _run(sequence, DesignConfig.kod_one(**mid), "7001-7500")
    assert default.pairs and kod.pairs
    assert all(3_000 < p.wt_product <= 8_000 for p in default.pairs + kod.pairs)
    assert all(any(FLAG in w for w in p.warnings) for p in default.pairs)
    assert not any(FLAG in w for p in kod.pairs for w in p.warnings)

    # Beyond 8 kb the preset warns too.
    wide = dict(homology_arm=4_200, search_span=600, specificity="local")
    long = _run(sequence, DesignConfig.kod_one(**wide), "7001-7500")
    assert long.pairs and all(p.wt_product > 8_000 for p in long.pairs)
    assert all(any(FLAG in w for w in p.warnings) for p in long.pairs)


# --- the command line -----------------------------------------------------------


@pytest.fixture
def locus(tmp_path, make_sequence):
    path = tmp_path / "locus.fa"
    path.write_text(">test_locus\n" + make_sequence(8_000, seed=7) + "\n", encoding="utf-8")
    return path


def test_cli_polymerase_kod_one_runs_and_says_so(locus, capsys):
    code = main(
        [
            "--sequence", str(locus), "--delete", "4001-4500",
            "--specificity", "local", "--polymerase", "kod-one",
        ]
    )
    out = capsys.readouterr().out
    assert code == 0
    assert "KOD One primer rules" in out
    assert "KOD One conditions for pair 1" in out


def test_cli_explicit_values_override_the_preset(locus, capsys):
    code = main(
        [
            "--sequence", str(locus), "--delete", "4001-4500", "--specificity", "local",
            "--polymerase", "kod-one", "--length", "28,32", "--no-relax",
        ]
    )
    out = capsys.readouterr().out
    assert code == 0
    assert "not relaxed" in out


def test_cli_no_relax_needs_kod_one(locus, capsys):
    code = main(
        [
            "--sequence", str(locus), "--delete", "4001-4500",
            "--specificity", "local", "--no-relax",
        ]
    )
    assert code == 1
    assert "--no-relax" in capsys.readouterr().err


def test_strict_criteria_mirror_the_configuration():
    config = DesignConfig.kod_one()
    criteria = strict_criteria(config)
    assert isinstance(criteria, PrimerCriteria)
    assert criteria.length_range == config.length_range
    assert criteria.tm_range == config.tm_range
    assert criteria.max_tm_diff == config.max_tm_diff


def test_primer_fields_default_to_the_unrelaxed_state():
    primer = Primer(name="p", sequence="ACGT", start=0, end=4, strand=1, tm=1.0, gc=0.5)
    assert primer.tier == 0 and primer.relaxed == ""
