"""Exhaustive length sets by minimum, sharing remainders across products.

Keep two different gradings: k is the minimum number of factors, while
size counts terms. Extending shortest factorizations builds the layers
by k; grouping by size bounds the lifetime of duplicate and remainder
tables in the last layer. A remainder need not have minimum k - 1, so
the length DP computes all lengths, independently of this pruning.

Products and remainders share one packed multiplicity layout. Orbit
representatives minimize the packed integer, not the public sequence
ordering. Two products have the same representative exactly when they
are in the same orbit. The representative itself is a valid example.
"""

from __future__ import annotations

from collections import defaultdict
from operator import itemgetter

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
        self.high_images = []
        self.high_shifts = tuple(shifts[t] for t in reversed(high))
        # Distinct automorphisms often agree on the low block. Store only
        # distinct restrictions and project minimizing indices onto them.
        restrictions = {}
        self.restriction = []
        for g in group:
            perm = tuple(shifts[_immutable_term(group.apply_term(g, t))] for t in low + high)
            if not low:
                self.permutations.append(perm)
                continue
            # Compare images as tuples, most significant field first. Each
            # output coordinate reads from its preimage under g.
            inverse = {shift: i for i, shift in enumerate(reversed(perm))}
            self.high_images.append(itemgetter(*(inverse[s] for s in self.high_shifts)))
            key = perm[:len(low)]
            self.restriction.append(restrictions.setdefault(key, len(restrictions)))
        self.low_permutations = tuple(restrictions)
        self.choices = {}
        self.images = {}
        # Equal index tuples and low images recur in many cache rows.
        self.index_pool = {}
        self.image_pool = {}

    def _images(self, block, permutations):
        width = self.width
        field = (1 << width) - 1
        counts = [
            (i, n)
            for i in range(len(permutations[0]))
            if (n := (block >> (i * width)) & field)
        ]
        return tuple(sum(n << p[i] for i, n in counts) for p in permutations)

    def _choice(self, high):
        if len(self.choices) >= _MAX_CHOICES:
            self.choices.clear()
            self.index_pool.clear()
        if not self.low_mask:
            # In a transitive action every image shares a single result.
            orbit = self._images(high, self.permutations)
            entry = min(orbit), ()
            self.choices.update(dict.fromkeys(orbit, entry))
            return entry

        # With two blocks every orbit member can have different minimizing
        # automorphisms. Store only the input we actually encountered.
        field = (1 << self.width) - 1
        counts = tuple((high >> shift) & field for shift in self.high_shifts)
        least = counts  # the identity is among the images
        minimizing = set()
        for image, index in zip(self.high_images, self.restriction):
            value = image(counts)
            if value < least:
                least = value
                minimizing.clear()
            if value == least:
                minimizing.add(index)
        best = sum(n << s for n, s in zip(least, self.high_shifts))
        indices = tuple(sorted(minimizing))
        entry = best, self.index_pool.setdefault(indices, indices)
        self.choices[high] = entry
        return entry

    def canonical(self, state):
        low = state & self.low_mask
        high = state ^ low
        entry = self.choices.get(high)
        if entry is None:
            entry = self._choice(high)
        best, indices = entry
        if not low:
            return best
        images = self.images.get(low)
        if images is None:
            # Bound the auxiliary image table independently of group order.
            if len(self.images) * len(self.low_permutations) >= _MAX_IMAGES:
                self.images.clear()
                self.image_pool.clear()
            images = self.images[low] = tuple(
                self.image_pool.setdefault(x, x) for x in self._images(low, self.low_permutations)
            )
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
        # The digit sum modulo base - 1 gives the exact number of terms:
        # even the longest product is strictly shorter than the modulus.
        self.modulus = (1 << self.width) - 1
        self.terms = catalogue.terms
        self.canonical = int
        if group is not None and len(group) > 1:
            low, high = _term_blocks(self.terms, group)
            if len(high) > 1:  # otherwise every term is fixed
                self.terms = low + high
                self.canonical = _PackedAction(group, low, high, self.width).canonical
        shifts = {t: i * self.width for i, t in enumerate(self.terms)}
        self.guards = sum(1 << (s + self.width - 1) for s in shifts.values())
        self.atoms = defaultdict(list)
        self.by_term = [[] for _ in self.terms]
        for atom in catalogue:
            packed = sum(n << shifts[t] for t, n in atom._items)
            self.atoms[len(atom)].append(packed)
            for term in atom.support:
                self.by_term[shifts[term] // self.width].append(packed)
        self.memo = defaultdict(dict)
        self.memo[0][0] = 1  # bit j means a factorization of length j
        self.length_sets = {}  # intern the few distinct bitsets across states

    def _length_bits(self, state):
        # Every factorization covers the first present term. Removing one
        # such atom reduces the problem to a (possibly shared) remainder.
        first = ((state & -state).bit_length() - 1) // self.width
        guards = self.guards
        raised = state | guards
        bits = 0
        for atom in self.by_term[first]:
            difference = raised - atom
            if difference & guards == guards:
                rest = self.canonical(difference ^ guards)
                memo = self.memo[rest % self.modulus]
                known = memo.get(rest)
                if known is None:
                    known = memo[rest] = self._length_bits(rest)
                bits |= known
        bits <<= 1
        return self.length_sets.setdefault(bits, bits)

    def _unpack(self, state):
        field = (1 << self.width) - 1
        return self.space.from_multiplicities({
            t: (state >> (i * self.width)) & field for i, t in enumerate(self.terms)
        })

    def run(self, bound):
        result = {0: {frozenset({0}): self.space()}}
        frontier = {0: [0]}
        canonical = self.canonical
        for k in range(1, bound + 1):
            # Any prefix of a shortest factorization is itself shortest.
            # Extending representatives by *all* atoms covers every orbit
            # because the catalogue is closed under the group.
            batches = defaultdict(list)
            for n, prefixes in frontier.items():
                for m, atoms in self.atoms.items():
                    batches[n + m].append((prefixes, atoms))
            frontier = defaultdict(list)
            witnesses = {}
            # Automorphisms preserve the number of terms, so deduplication
            # is local to a batch. Every proper remainder has fewer terms:
            # in the last layer, descending order lets us retire whole
            # memo tables and never cache new roots.
            for size in sorted(batches, reverse=True):
                candidates = {
                    canonical(s + u)
                    for prefixes, atoms in batches.pop(size)
                    for s in prefixes for u in atoms
                }
                memo = self.memo.pop(size, {}) if k == bound else self.memo[size]
                for state in candidates:
                    bits = memo.get(state)
                    if bits is None:
                        bits = self._length_bits(state)
                        if k < bound:
                            memo[state] = bits
                    if bits & -bits != 1 << k:
                        continue
                    if k < bound:
                        frontier[size].append(state)
                    if bits not in witnesses or (size, state) < witnesses[bits]:
                        witnesses[bits] = size, state
                del candidates, memo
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
