# Scope and performance

The library is for explicit computations in small groups: examples,
counterexamples, and checking conjectures on small cases. Every result is
exact, and every search is exhaustive. This page explains when results are
complete and what is feasible.

## When results are complete

- **Zero-sum constants** are always exact; they need no bounds.
- **Atom catalogues and factorizations** search atoms up to an upper bound
  for the Davenport constant $D(G)$. The bound the space derives itself is
  always sufficient. A bound you supply with `davenport_bound=` is used as
  given; if it is smaller than $D(G)$, atoms can be missed.
- **Catalogues you pass** to factorization queries must contain every atom
  dividing the sequence, as the full catalogue and catalogues of a support
  $G_0$ for sequences over $G_0$ do.
- **Length sets by minimum** use the catalogue both to generate products
  and to factor them. Use a complete catalogue for the desired support.
  Filtering out individual atoms can remove products *and* remove lengths
  from the products that remain. The search does not detect missing atoms.

If the available atoms provably cannot factor a zero-sum sequence,
queries raise an error rather than answer. Missing lengths in a length
set cannot be detected this way.

## What is feasible

The following are single runs on an Apple M4 with Python 3.13.2
(commit `fe67672`). Times vary with system load. To repeat these cases,
run `python -m benchmarks.benchmark_operations --large --repeat 1`
from the repository root with the package installed.

| Computation | Wall time |
|---|---:|
| All atoms of $C_4^2$ (1,106) | 27 ms |
| All atoms of $C_5^2$ (31,028) | 0.94 s |
| All atoms of $C_3^3$ (27,911) | 0.89 s |
| Length sets of 100 products of three atoms over $C_3^3$, with catalogue | 2.0 s |
| $\eta(C_3^3)$ | 2.1 s |
| $\mathsf s(C_4^2)$ | 88 ms |

For larger searches, earlier measurements on the same machine (version
0.3.1) give a sense of scale. Enumerating all atoms of $C_6^2$ took 6 s
and 0.4 GB; for $C_7^2$ it took 4–5 min and 8 GB. Computing
$\mathsf s(C_6^2)$ took about 2.5 min, and computing $\eta$ or
$\mathsf s$ for $C_2^5$ took over 10 min.

A catalogue must fit in memory. A [restricted support](how-to/support.md)
avoids building the full catalogue. For a single factorization query,
the length and multiplicities of the sequence also matter. Searches for
zero-sum constants can grow quickly even with symmetry reduction.

## Enumerating length sets by minimum

{py:meth}`~zero_sum_sequences.AtomCatalogue.length_sets_by_minimum` bounds
the **fewest factors** in a product, not the number of terms or the largest
factorization length. A single run returns every layer through the bound.
Use the [family search](how-to/families.md#distinct-length-sets-by-minimum)
when one shortest example per length set suffices.

These measurements use `symmetry=True` on the same checkout and machine
as above. Each row is a fresh process. Times include constructing the
catalogue and the automorphism group; memory is peak process RSS.

| Group | Minimum bound | Wall time | Peak memory |
|---|---:|---:|---:|
| $C_2\oplus C_6$ | 3 | 0.58 s | 43 MB |
| $C_2\oplus C_6$ | 4 | 34 s | 103 MB |
| $C_4^2$ | 3 | 39 s | 252 MB |
| $C_2^2\oplus C_4$ | 4 | 134 s | 131 MB |

The cost of extending layer $k-1$ is driven by the number of distinct
**products** in that layer, not by the number of distinct length sets.
With $r$ product representatives and $a$ catalogue atoms, there are at
most $ra$ extensions. The [orbit order](how-to/families.md#why-the-search-is-exhaustive)
skips redundant extensions even without symmetry. With `symmetry=True`
the search also identifies automorphic products before solving them.
For each support, it chooses one term covered by the fewest catalogue
atoms on that support and caches the list of those atoms. Every
factorization must use at least one of them.

An exact repeat of a remainder needs no symmetry computation if it is
already in the cache. To make such hits more likely, small cache tables
also store the result under the original remainder, not just its orbit
representative. These extra entries are optional and expire with the
table for that number of terms. All caches are local to the call.

For example, over $C_2\oplus C_6$ (252 atoms, 12 automorphisms), the
search with symmetry has 57,789 product representatives at minimum 3.
Extending all of them by every atom would require 14,562,828 extensions.
Using catalogue order reduces this to 3,907,926. Choosing the order
greedily from products of two atoms reduces it to 1,854,932 before
removing duplicates. These counts measure the work of generating the
fourth layer, not the cost of factoring the remaining products.
See the [benchmark instructions](https://github.com/behackl/zero-sum-sequences/blob/main/benchmarks/README.md#length-sets-by-minimum)
to measure runtime and peak memory on your machine.

## Symmetry

Symmetry saves work when one representative stands for many sequences,
but finding it has a cost of its own. In the earlier measurements with
version 0.3.1 over $C_3^3$ (11,232 automorphisms), a representative took
about 5 ms per sequence, while the length set of a product of two atoms
with a catalogue took 0.2 ms. Hence:

- **For a family of sequences**, iterate over orbit representatives once,
  as in [Length sets for a family](how-to/families.md). Over $C_3^3$, the
  13 104 products $A\cdot(-A)$ of atoms of maximal length come down to
  three solves.
- **For single long sequences**, `symmetry=True` in a
  {py:class}`~zero_sum_sequences.FactorizationCache` pays off: the length
  set of $(AB)^3$ over $C_3^3$ already takes as long as a representative.
- **For many short sequences in no particular order**, leave symmetry
  off. Over $C_3^3$, the 13 104 products above take 2 s without symmetry
  and 1.5–2 min with full canonical forms;
  {py:class}`~zero_sum_sequences.AnchoredCanonicalizer` is a cheaper
  compromise at 3 s.

Zero-sum constants use symmetry by default; it changes the cost, not the
result.

## Reproducing timings

The repository's
[benchmark suite](https://github.com/behackl/zero-sum-sequences/blob/main/benchmarks/README.md)
measures related workloads and records reference timings.
