# Length sets for a family of sequences

**Goal:** over $G=C_3\oplus C_3$, count the length sets of products $AB$
of two atoms without solving all $68^2$ ordered pairs separately. Then
find the [distinct length sets by minimum](#distinct-length-sets-by-minimum)
when counts are not needed.

## Enumerate the atoms once

```{doctest}
>>> from collections import Counter
>>> from zero_sum_sequences import AdditiveSequenceSpace, FiniteAdditiveGroup
>>> S = AdditiveSequenceSpace(FiniteAdditiveGroup.cyclic_product(3, 3))
>>> atoms = S.enumerate_atom_catalogue()
>>> len(atoms)
68
```

## Iterate over orbit representatives

Automorphisms do not change length sets. Choose $A$ up to automorphism,
then $B$ up to the automorphisms fixing $A$. Each ordered pair belongs
to exactly one of the resulting orbits. Orbit sizes recover the counts.

```{doctest}
>>> group = S.automorphism_group()
>>> cache = S.factorization_cache(atoms)
>>> counts = Counter()
>>> pairs = 0
>>> for first in atoms.orbits():
...     A = first.representative
...     for second in atoms.orbits(group=group.stabilizer(A)):
...         B = second.representative
...         lengths = tuple(sorted(cache.length_set(A * B)))
...         counts[lengths] += len(first.indices) * len(second.indices)
...         pairs += 1
>>> pairs
126
>>> sorted(counts.items())
[((2,), 1800), ((2, 3), 2248), ((2, 3, 4), 552), ((2, 3, 4, 5), 24)]
>>> sum(counts.values()) == len(atoms)**2
True
```

126 pairs cover all 4624 ordered pairs; some of their products coincide,
so the cache solves even fewer. Passing the catalogue to the cache means
atoms are looked up rather than searched for each product.

## Distinct length sets by minimum

If you want one example per length set rather than counts of ordered
pairs, use {py:meth}`~zero_sum_sequences.AtomCatalogue.length_sets_by_minimum`.
The bound is on the **minimum**, not on the other lengths in each set.

```{doctest}
>>> layers = atoms.length_sets_by_minimum(3, symmetry=True)
>>> [len(layers[k]) for k in range(4)]
[1, 1, 4, 5]
>>> {tuple(sorted(L)) for L in layers[2]} == set(counts)
True
>>> A = layers[2][frozenset({2, 3, 4, 5})]
>>> len(A), sorted(A.length_set())
(10, [2, 3, 4, 5])
```

Each example minimizes the number of terms in the sequence. As usual,
the atom $0$ is excluded. To allow it, take the union of layer $k$ with
the translates $j+L$ for all $L$ in layer $k-j$, $1\le j\le k$:
every zero term contributes exactly one factor. For example, to include
zeros at minimum 3:

```{doctest}
>>> with_zeros = {
...     frozenset(n + j for n in L)
...     for j in range(4) for L in layers[3 - j]
... }
>>> with_zeros == set(layers[3])
True
```

### Why the search is exhaustive

Order the atom orbits, treating each atom as its own orbit without
symmetry. For each product $A$, let $r(A)$ be the **least** orbit rank
of any atom appearing in **any** shortest factorization of $A$.
The empty product allows every rank. To extend $B$, the search tries
only atoms of rank at most $r(B)$.

Why is this enough? Take a shortest factorization of $A=BU$ in which
$U$ has rank $r(A)$. The remaining factors form a shortest factorization
of $B$, since shortening it would shorten the original one. Moreover,
$r(B)\ge r(A)$: otherwise appending $U$ to a shortest factorization of
$B$ containing a lower-ranked atom would contradict the choice of $U$.
Thus the search reaches $A$ and finds its exact rank limit as well.
It still computes **all** factorization lengths without rank restrictions.

With symmetry, choose an automorphism $\varphi$ taking $B$ to its stored
representative. The search tries every atom in each eligible orbit,
including $\varphi(U)$, so it reaches $\varphi(A)$ with the same length
set and number of terms. This requires the catalogue to be closed under
the group. For a restricted support, use a subgroup preserving the
catalogue or leave symmetry off.

The argument works for **any fixed order**. When the bound is at least
3 and symmetry reduces the catalogue, the search can choose the order
greedily. Each orbit covers the products of two
atoms (up to symmetry) that can be written with a factor in that orbit.
At each step it picks the orbit covering the most still-uncovered products
per atom in the orbit. This gives many products a low extension limit
without putting too many individual atoms first. If the preliminary
pair search would be too expensive, it keeps catalogue order.

Within a layer the search groups products by number of terms, which
automorphisms preserve. It only has to remove duplicates within each
batch. The final layer runs from the longest sequences to the shortest:
once a batch is finished, no remaining product can have a remainder that
long. This lets the search release cached length sets as it goes. Memory
still depends on the sizes of the batches, the preceding layer and the
shared remainders. See [Scope and performance](../performance.md#enumerating-length-sets-by-minimum)
for the cost of increasing the bound.

## Save individual cache queries

For the ordered-pair calculation above, save the cache to reuse solved
products later. The batch search uses its own temporary tables and does
not populate this cache. A digest ties the file to the catalogue used to
compute the results.

```python
atoms.to_jsonl("atoms.jsonl")
cache.to_jsonl("lengths.jsonl")

atoms = AtomCatalogue.from_jsonl("atoms.jsonl", S)
cache = FactorizationCache.from_jsonl("lengths.jsonl", atoms)
```

## Notes

- For sequences that arrive in no particular order, the cache can use
  symmetry itself, with `symmetry=True`. This pays off only when single
  solves are expensive; see [Scope and performance](../performance.md).
- See also {py:meth}`~zero_sum_sequences.AtomCatalogue.orbits`,
  {py:meth}`~zero_sum_sequences.AutomorphismGroup.stabilizer` and
  {py:class}`~zero_sum_sequences.FactorizationCache`.
