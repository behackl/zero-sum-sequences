"""Exhaustive length sets by minimum, sharing remainders across products."""

from __future__ import annotations

from collections import defaultdict

from ._parent_ops import _immutable_term
from .automorphisms import _resolve_symmetry

# Auxiliary caches only: dropping entries costs time, never coverage.
_MAX_CHOICES = 2_000_000
_MAX_IMAGES = 2_000_000


def _term_blocks(terms, group):
    """Put the largest term orbit last (most significant packed fields)."""

    orbits = []
    seen = set()
    for term in terms:
        if term not in seen:
            orbit = {_immutable_term(group.apply_term(g, term)) for g in group}
            orbits.append(orbit)
            seen.update(orbit)
    first = max(orbits, key=len)
    return tuple(t for t in terms if t not in first), tuple(sorted(first))


class _PackedAction:
    """Minimize a product under the group, one invariant block at a time.

    For a fixed most significant block, only its minimizing automorphisms
    can minimize the whole product. Cache these choices and, separately,
    the images of the remaining terms. This avoids a group scan for each
    extension. With a transitive action the second block is empty.
    """

    def __init__(self, group, low, high, width):
        self.width = width
        self.low_mask = (1 << (len(low) * width)) - 1
        shifts = {t: i * width for i, t in enumerate(low + high)}
        self.permutations = []
        self.inverses = []
        # Distinct automorphisms often agree on the low block. Store only
        # distinct restrictions and project minimizing indices onto them.
        restrictions = {}
        self.restriction = []
        for g in group:
            perm = tuple(shifts[_immutable_term(group.apply_term(g, t))] for t in low + high)
            self.permutations.append(perm)
            inverse = [0] * len(perm)
            for i, shift in enumerate(perm):
                inverse[shift // width] = i * width
            self.inverses.append(inverse)
            key = perm[:len(low)]
            self.restriction.append(restrictions.setdefault(key, len(restrictions)))
        self.low_permutations = tuple(restrictions)
        self.choices = {}
        self.images = {}

    def _images(self, block, permutations):
        width = self.width
        field = (1 << width) - 1
        counts = [
            (i, n)
            for i in range(len(permutations[0]))
            if (n := (block >> (i * width)) & field)
        ]
        return tuple(sum(n << p[i] for i, n in counts) for p in permutations)

    def _index_orbit(self, high):
        best = min(self._images(high, self.permutations))
        # g maps x to best iff x = g^{-1}(best). Fill the whole orbit
        # in one pass, including ties from the stabilizer of best.
        if len(self.choices) >= _MAX_CHOICES:
            self.choices.clear()
        orbit = self._images(best, self.inverses)
        if not self.low_mask:
            self.choices.update(dict.fromkeys(orbit, (best, ())))
            return
        indices = defaultdict(list)
        for i, x in enumerate(orbit):
            indices[x].append(self.restriction[i])
        for x, choices in indices.items():
            self.choices[x] = best, tuple(choices)

    def canonical(self, state):
        low = state & self.low_mask
        high = state ^ low
        entry = self.choices.get(high)
        if entry is None:
            self._index_orbit(high)
            entry = self.choices[high]
        best, indices = entry
        if not low:
            return best
        images = self.images.get(low)
        if images is None:
            # Bound the auxiliary image table independently of group order.
            if len(self.images) * len(self.low_permutations) >= _MAX_IMAGES:
                self.images.clear()
            images = self.images[low] = self._images(low, self.low_permutations)
        if len(indices) == 1:
            return best | images[indices[0]]
        return best | min(map(images.__getitem__, indices))


class _Search:
    """One fixed packing and length DP for all products through the bound."""

    def __init__(self, catalogue, bound, group):
        self.space = catalogue.space
        # As in FactorizationSolver, a spare bit per field guards subtraction.
        # Here every state uses the same terms and fits bound * max |U|.
        self.width = (bound * len(catalogue[-1])).bit_length() + 1
        self.terms = catalogue.terms
        if group is not None and len(group) > 1:
            low, high = _term_blocks(self.terms, group)
            self.terms = low + high
            self.canonical = _PackedAction(group, low, high, self.width).canonical
        else:
            self.canonical = int
        shifts = {t: i * self.width for i, t in enumerate(self.terms)}
        self.guards = sum(1 << (s + self.width - 1) for s in shifts.values())
        self.atoms = []
        self.by_term = [[] for _ in self.terms]
        for atom in catalogue:
            packed = sum(n << shifts[t] for t, n in atom._items)
            self.atoms.append(packed)
            for term in atom.support:
                self.by_term[shifts[term] // self.width].append(packed)
        self.memo = {0: 1}  # bit j means a factorization of length j

    def _length_bits(self, state):
        cached = self.memo.get(state)
        if cached is not None:
            return cached
        # Every factorization covers the first present term. Removing one
        # such atom reduces the problem to a (possibly shared) remainder.
        first = ((state & -state).bit_length() - 1) // self.width
        guards = self.guards
        raised = state | guards
        bits = 0
        for atom in self.by_term[first]:
            difference = raised - atom
            if difference & guards == guards:
                bits |= self._length_bits(self.canonical(difference ^ guards))
        bits <<= 1
        self.memo[state] = bits
        return bits

    def _unpack(self, state):
        field = (1 << self.width) - 1
        return self.space.from_multiplicities({
            t: (state >> (i * self.width)) & field for i, t in enumerate(self.terms)
        })

    def run(self, bound):
        result = {0: {frozenset({0}): self.space()}}
        frontier = [0]
        canonical = self.canonical
        modulus = (1 << self.width) - 1
        for k in range(1, bound + 1):
            # Any prefix of a shortest factorization is itself shortest.
            # Extending representatives by *all* atoms covers every orbit
            # because the catalogue is closed under the group.
            candidates = {canonical(s + u) for s in frontier for u in self.atoms}
            frontier = []
            witnesses = {}
            for state in candidates:
                bits = self._length_bits(state)
                if bits & -bits != 1 << k:
                    continue
                if k < bound:
                    frontier.append(state)
                # Digit sum modulo base - 1 is exact: even the total number
                # of terms is strictly less than the modulus by construction.
                size = state % modulus
                if bits not in witnesses or (size, state) < witnesses[bits]:
                    witnesses[bits] = size, state
            result[k] = {}
            for bits, (_, state) in sorted(witnesses.items()):
                lengths = frozenset(i for i in range(k, bits.bit_length()) if bits >> i & 1)
                result[k][lengths] = self._unpack(state)
        return result


def length_sets_by_minimum(catalogue, bound, symmetry):
    group = _resolve_symmetry(catalogue.space, symmetry)
    if group is not None:
        catalogue._require_group_closure(group)
    if not catalogue or not bound:
        layers = {k: {} for k in range(bound + 1)}
        layers[0][frozenset({0})] = catalogue.space()
        return layers
    return _Search(catalogue, bound, group).run(bound)
