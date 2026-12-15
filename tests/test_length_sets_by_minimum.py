"""Exhaustive small cases using the single-sequence solver as an oracle."""

from itertools import combinations_with_replacement
from math import prod

import pytest

from zero_sum_sequences import AdditiveSequenceSpace, FiniteAdditiveGroup


def catalogue(*moduli):
    space = AdditiveSequenceSpace(FiniteAdditiveGroup.cyclic_product(*moduli))
    return space.enumerate_atom_catalogue()


def brute_force(atoms, bound):
    """Minimum number of terms realizing each length set, without symmetry."""

    expected = {k: {} for k in range(bound + 1)}
    for k in expected:
        for factors in combinations_with_replacement(atoms, k):
            sequence = prod(factors, start=atoms.space())
            lengths = frozenset(sequence.length_set(atom_catalogue=atoms))
            layer = expected[min(lengths)]
            layer[lengths] = min(len(sequence), layer.get(lengths, len(sequence)))
    return expected


@pytest.mark.parametrize("moduli, bound", [
    ((2,), 9), ((4,), 5), ((5,), 3), ((2, 2, 2), 3), ((2, 4), 2), ((3, 3), 2),
])
def test_matches_all_products(moduli, bound):
    atoms = catalogue(*moduli)
    expected = brute_force(atoms, bound)
    for symmetry in (False, True):
        layers = atoms.length_sets_by_minimum(bound, symmetry=symmetry)
        assert layers.keys() == expected.keys()
        for k, examples in layers.items():
            assert {L: len(A) for L, A in examples.items()} == expected[k]
            for lengths, sequence in examples.items():
                assert sequence.parent() is atoms.space
                assert sequence.length_set() == lengths


def test_restricted_catalogue_and_subgroup():
    atoms = catalogue(2, 4)
    A = atoms.space((1, 0)) ** 2
    restricted = atoms.restrict(support=[(1, 0), (0, 1), (0, 3)])
    with pytest.raises(ValueError, match="not closed"):
        restricted.length_sets_by_minimum(3, symmetry=True)
    pair = atoms.space((0, 1), (0, 3))
    group = atoms.space.automorphism_group().stabilizer((A, pair), ordered=True)
    layers = restricted.length_sets_by_minimum(3, symmetry=group)
    sizes = {k: {L: len(s) for L, s in row.items()} for k, row in layers.items()}
    assert sizes == brute_force(restricted, 3)


def test_filtered_catalogue_only_uses_its_own_atoms():
    atoms = catalogue(3).filter(lambda a: len(a) == 3)
    # g^3 (-g)^3 also factors into three pairs in the full catalogue.
    assert set(atoms.length_sets_by_minimum(2, symmetry=True)[2]) == {frozenset({2})}


def test_zero_bound_and_empty_catalogue():
    atoms = catalogue(4)
    assert atoms.length_sets_by_minimum(0) == {0: {frozenset({0}): atoms.space()}}
    assert atoms.restrict(support=[]).length_sets_by_minimum(2, symmetry=True) == {
        0: {frozenset({0}): atoms.space()}, 1: {}, 2: {},
    }


def test_fixed_support_under_nontrivial_group():
    atoms = catalogue(4).restrict(support=[(2,)])
    assert atoms.length_sets_by_minimum(3, symmetry=True) == atoms.length_sets_by_minimum(3)


def test_final_layer_releases_completed_sizes():
    from zero_sum_sequences._length_sets import _Search

    atoms = catalogue(2, 2, 4)
    search = _Search(atoms, 2, atoms.space.automorphism_group())
    result = search.run(2)
    assert len(result[2]) == 10
    # Products of two atoms here cover every size from 4 through 12.
    # After processing size 4 only strictly smaller remainders can remain.
    assert max(search.memo) < 4
    for lengths, sequence in result[2].items():
        assert sequence.length_set() == lengths


def test_last_layer_and_intermediate_layer_have_identical_witnesses():
    atoms = catalogue(2, 4)
    short = atoms.length_sets_by_minimum(3, symmetry=True)
    long = atoms.length_sets_by_minimum(4, symmetry=True)
    assert short == {k: long[k] for k in short}


def test_cache_eviction_preserves_results(monkeypatch):
    from zero_sum_sequences import _length_sets

    atoms = catalogue(2, 4)
    expected = atoms.length_sets_by_minimum(2, symmetry=True)
    monkeypatch.setattr(_length_sets, "_MAX_CHOICES", 1)
    monkeypatch.setattr(_length_sets, "_MAX_IMAGES", 1)
    assert atoms.length_sets_by_minimum(2, symmetry=True) == expected


def test_validation():
    atoms = catalogue(3)
    for bad in (True, -1, 2.0, "3"):
        with pytest.raises(ValueError, match="bound"):
            atoms.length_sets_by_minimum(bad)
    with pytest.raises(TypeError, match="symmetry"):
        atoms.length_sets_by_minimum(2, symmetry=1)
