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


@pytest.mark.parametrize("symmetry", [False, True])
def test_extension_limits_cover_every_product_orbit(symmetry):
    # Comparing just the witnesses could miss a lost product if another
    # product of the same size has the same length set. Record first visits.
    from zero_sum_sequences._length_sets import _Search

    class RecordingSearch(_Search):
        def _candidates(self, batches):
            candidates = super()._candidates(batches)
            for state, rank in candidates.items():
                seen.setdefault(state, rank)
            return candidates

    atoms = catalogue(2, 4)
    group = atoms.space.automorphism_group() if symmetry else None
    search = RecordingSearch(atoms, 3, group)
    seen = {}
    search.run(3)

    # Enumerate independently of prefix limits. Order by length first,
    # then least orbit rank, so first visits give the exact expected limits.
    ranked = [(rank, u) for rank, orbit in enumerate(search.orbits) for u in orbit]
    assert len(ranked) == len(atoms)
    expected = {}
    for k in range(1, 4):
        for factors in combinations_with_replacement(ranked, k):
            state = search.canonical(sum(u for _, u in factors))
            expected.setdefault(state, factors[0][0])
    assert seen == expected


def test_pair_order_skips_extensions_without_changing_witnesses(monkeypatch):
    from zero_sum_sequences import _length_sets

    class CountingSearch(_length_sets._Search):
        extensions = 0

        def _candidates(self, batches):
            self.extensions += sum(
                len(orbit) * len(prefixes)
                for rank, orbit, groups in batches
                for limit, prefixes in groups if rank <= limit
            )
            return super()._candidates(batches)

    atoms = catalogue(2, 4)
    group = atoms.space.automorphism_group()
    greedy = CountingSearch(atoms, 4, group)
    monkeypatch.setattr(_length_sets, "_MAX_PAIR_WORK", 0)
    fallback = CountingSearch(atoms, 4, group)
    assert greedy.run(4) == fallback.run(4)
    assert greedy.extensions < fallback.extensions


def test_leading_zero_filter_matches_full_group_scan():
    from random import Random

    from zero_sum_sequences._length_sets import _Search

    atoms = catalogue(4, 4)
    group = atoms.space.automorphism_group()
    search = _Search(atoms, 4, group)
    shifts = {t: i * search.width for i, t in enumerate(search.terms)}
    images = [tuple(shifts[group.apply_term(g, t)] for t in search.terms) for g in group]
    rng = Random(23)
    # Reuse supports with different multiplicities, including ties on the
    # leading block that must be resolved using the remaining terms.
    for size in range(len(shifts) + 1):
        support = rng.sample(range(len(shifts)), size)
        for bound in (1, 2, 4, 6):
            counts = {i: rng.randint(1, bound) for i in support}
            state = sum(n << (i * search.width) for i, n in counts.items())
            expected = min(sum(n << p[i] for i, n in counts.items()) for p in images)
            assert search.canonical(state) == expected


def test_cache_eviction_preserves_results(monkeypatch):
    from zero_sum_sequences import _length_sets

    atoms = catalogue(2, 4)
    expected = atoms.length_sets_by_minimum(2, symmetry=True)
    monkeypatch.setattr(_length_sets, "_MAX_CHOICES", 1)
    monkeypatch.setattr(_length_sets, "_MAX_IMAGES", 1)
    monkeypatch.setattr(_length_sets, "_MAX_SUPPORTS", 1)
    monkeypatch.setattr(_length_sets, "_ALIAS_LIMIT", 0)
    assert atoms.length_sets_by_minimum(2, symmetry=True) == expected


def test_validation():
    atoms = catalogue(3)
    for bad in (True, -1, 2.0, "3"):
        with pytest.raises(ValueError, match="bound"):
            atoms.length_sets_by_minimum(bad)
    with pytest.raises(TypeError, match="symmetry"):
        atoms.length_sets_by_minimum(2, symmetry=1)
