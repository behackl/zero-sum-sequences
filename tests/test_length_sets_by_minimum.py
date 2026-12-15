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
