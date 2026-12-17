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
_MAX_SUPPORTS = 32_768
_MAX_PAIR_WORK = 100_000  # orbit-atom pairs in the optional ordering pass
_ALIAS_LIMIT = 8_192  # stop adding aliases when a size table reaches this many keys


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
        self.leading = {}
        self.high_shifts = tuple(shifts[t] for t in reversed(high))
        # Distinct automorphisms often agree on the low block. Store only
        # distinct restrictions and project minimizing indices onto them.
        restrictions = {}
        for g in group:
            perm = tuple(shifts[_immutable_term(group.apply_term(g, t))] for t in low + high)
            if not low:
                self.permutations.append(perm)
                continue
            # Compare images as tuples, most significant field first. Each
            # output coordinate reads from its preimage under g.
            inverse = {shift: i for i, shift in enumerate(reversed(perm))}
            image = itemgetter(*(inverse[s] for s in self.high_shifts))
            key = perm[:len(low)]
            self.high_images.append((image, restrictions.setdefault(key, len(restrictions))))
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

    def _leading_images(self, counts):
        # A minimum must start with as many zero fields as possible.
        # Only this initial run is decided by the support: after it,
        # multiplicities matter, even before the next zero.
        support = tuple(map(bool, counts))
        options = self.leading.get(support)
        if options is None:
            if not any(support):
                return self.high_images
            zeros = [image(support).index(True) for image, _ in self.high_images]
            longest = max(zeros)
            options = [action for action, n in zip(self.high_images, zeros) if n == longest]
            if (
                len(self.leading) >= _MAX_SUPPORTS
                or len(self.leading) * len(self.high_images) >= _MAX_IMAGES
            ):
                self.leading.clear()
            self.leading[support] = options
        return options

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
        least = counts  # The identity gives an upper bound even if filtered out.
        minimizing = set()
        for image, index in self._leading_images(counts):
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


def _greedy_order(orbits, canonical):
    """Prefer orbits covering many new two-atom products per atom tried."""

    # Fix one factor up to symmetry; the other must range over all atoms.
    atoms = [u for orbit in orbits for u in orbit]
    covers = {
        i: {canonical(orbit[0] + u) for u in atoms}
        for i, orbit in enumerate(orbits)
    }
    ordered = []
    while covers:
        i = max(covers, key=lambda j: (len(covers[j]) / len(orbits[j]), -len(orbits[j])))
        ordered.append(orbits[i])
        covered = covers.pop(i)
        for remaining in covers.values():
            remaining.difference_update(covered)
    return ordered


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
        orbits = defaultdict(list)
        self.by_term = [[] for _ in self.terms]
        for atom in catalogue:
            packed = sum(n << shifts[t] for t, n in atom._items)
            orbits[self.canonical(packed)].append(packed)
            for term in atom.support:
                self.by_term[shifts[term] // self.width].append(packed)
        self.orbits = list(orbits.values())
        # Any fixed order works. Only pay for the pair heuristic when
        # extending pairs, and bound its work and storage up front.
        if (
            bound >= 3
            and 1 < len(orbits) < len(catalogue)
            and len(orbits) * len(catalogue) <= _MAX_PAIR_WORK
        ):
            self.orbits = _greedy_order(self.orbits, self.canonical)
        self.ones = self.guards >> (self.width - 1)
        self.pivots = {}
        self.pivot_entries = 0
        self.memo = defaultdict(dict)
        self.memo[0][0] = 1  # bit j means a factorization of length j
        self.length_sets = {}  # intern the few distinct bitsets across states

    def _pivot(self, support):
        # Every factorization covers every present term. Choose the term
        # covered by the fewest atoms supported here, before testing their
        # multiplicities. All products with this support can reuse the list.
        # Expand each set guard bit to a field of ones.
        allowed = (support << 1) - (support >> (self.width - 1))
        rows = (row for i, row in enumerate(self.by_term)
                if support & (1 << ((i + 1) * self.width - 1)))
        atoms = min(([a for a in row if a & allowed == a] for row in rows), key=len)
        if len(self.pivots) >= _MAX_SUPPORTS or self.pivot_entries >= _MAX_IMAGES:
            self.pivots.clear()
            self.pivot_entries = 0
        self.pivots[support] = atoms
        self.pivot_entries += len(atoms)
        return atoms

    def _length_bits(self, state):
        guards = self.guards
        raised = state | guards
        # Subtracting one leaves the guard set exactly in nonzero fields.
        support = (raised - self.ones) & guards
        atoms = self.pivots.get(support)
        if atoms is None:
            atoms = self._pivot(support)
        bits = 0
        for atom in atoms:
            difference = raised - atom
            if difference & guards == guards:
                # An exact repeat needs no group action. Keep aliases in
                # the same size table so they expire with the canonical keys.
                raw = difference ^ guards
                memo = self.memo[raw % self.modulus]
                known = memo.get(raw)
                if known is None:
                    rest = self.canonical(raw)
                    if rest != raw:
                        known = memo.get(rest)
                    if known is None:
                        known = memo[rest] = self._length_bits(rest)
                    if rest != raw and len(memo) < _ALIAS_LIMIT:
                        memo[raw] = known
                bits |= known
        bits <<= 1
        return self.length_sets.setdefault(bits, bits)

    def _unpack(self, state):
        field = (1 << self.width) - 1
        return self.space.from_multiplicities({
            t: (state >> (i * self.width)) & field for i, t in enumerate(self.terms)
        })

    def _batches(self, frontier):
        # Group prefixes of a given size by their rank limit. Each list
        # can be released once its last batch has been consumed.
        groups = {n: sorted(row.items(), reverse=True) for n, row in frontier.items()}
        batches = defaultdict(list)
        for rank, orbit in enumerate(self.orbits):
            m = orbit[0] % self.modulus
            for n, row in groups.items():
                if rank <= row[0][0]:
                    batches[n + m].append((rank, orbit, row))
        return batches

    def _candidates(self, batches):
        # Visit atoms by increasing orbit rank, so the first extension
        # reaching a product gives its least rank. Groups of prefixes
        # are sorted by decreasing limit; stop at the first ineligible one.
        canonical = self.canonical
        candidates = {}
        for rank, orbit, groups in batches:
            for limit, prefixes in groups:
                if rank > limit:
                    break
                for s in prefixes:
                    for u in orbit:
                        candidates.setdefault(canonical(s + u), rank)
        return candidates

    def run(self, bound):
        result = {0: {frozenset({0}): self.space()}}
        frontier = {0: {len(self.orbits): [0]}}
        for k in range(1, bound + 1):
            # The limit is the least orbit rank among all factors in all
            # shortest factorizations. Remove a factor U attaining it.
            # The remaining factorization is shortest and its product has
            # limit >= rank(U), since appending U would otherwise give a
            # shortest factorization with a smaller rank. Thus extending
            # only up to the limit finds every product and its exact limit.
            # Under symmetry U may move, but stays in the same orbit.
            batches = self._batches(frontier)
            frontier = defaultdict(lambda: defaultdict(list))
            witnesses = {}
            # Automorphisms preserve the number of terms, so deduplication
            # is local to a batch. Every proper remainder has fewer terms:
            # in the last layer, descending order lets us retire whole
            # memo tables and never cache new roots.
            for size in sorted(batches, reverse=True):
                candidates = self._candidates(batches.pop(size))
                memo = self.memo.pop(size, {}) if k == bound else self.memo[size]
                for state, limit in candidates.items():
                    bits = memo.get(state)
                    if bits is None:
                        bits = self._length_bits(state)
                        if k < bound:
                            memo[state] = bits
                    if bits & -bits != 1 << k:
                        continue
                    if k < bound:
                        frontier[size][limit].append(state)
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
