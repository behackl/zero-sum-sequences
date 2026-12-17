# Getting started

## Installation

The package requires Python 3.12 or newer:

```console
python -m pip install zero-sum-sequences
```

## Groups and sequences

We work over $G=C_2\oplus C_4$, whose elements are coordinate tuples. A
sequence space constructs sequences over $G$; as in the literature, they
are written multiplicatively.

```{doctest}
>>> from zero_sum_sequences import AdditiveSequenceSpace, FiniteAdditiveGroup
>>> G = FiniteAdditiveGroup.cyclic_product(2, 4)
>>> S = AdditiveSequenceSpace(G)
>>> A = S((0, 1))**3 * S((1, 0), (1, 1))
>>> A
(0, 1)^3 · (1, 0) · (1, 1)
>>> len(A), A.sum(), A.is_atom()
(5, (0, 0), True)
```

$A$ is an atom, a minimal zero-sum sequence: its sum is zero, but no
proper nontrivial subsequence sums to zero.

## Factorizations

Every zero-sum sequence factors into atoms, usually in several ways. The
**length** of a factorization is its number of atoms. Take $B=-A$:

```{doctest}
>>> B = -A
>>> B
(0, 3)^3 · (1, 0) · (1, 3)
>>> sorted((A * B).length_set())
[2, 4, 5]
```

So $AB$ factors into two, four or five atoms, but not three. For several
questions about one sequence, keep a solver:

```{doctest}
>>> from zero_sum_sequences import FactorizationSolver
>>> solver = FactorizationSolver(A * B)
>>> solver.factorization_witness(3) is None
True
>>> for atom in solver.factorization_witness(4):
...     print(atom)
(0, 1) · (0, 3)
(0, 1) · (0, 3)
(0, 1) · (1, 0) · (1, 3)
(0, 3) · (1, 0) · (1, 1)
```

## All atoms and their orbits

$G$ has 38 atoms besides the sequence $0$. The longest have length
$D(G)=5$, the Davenport constant.

```{doctest}
>>> atoms = S.enumerate_atom_catalogue()
>>> len(atoms), max(map(len, atoms))
(38, 5)
```

Automorphisms of $G$ act on sequences term by term. The orbit of $A$
consists of the eight atoms of length five, and all 38 atoms fall into
eleven orbits.

```{doctest}
>>> len(A.orbit()), A.is_in_same_orbit(B)
(8, True)
>>> len(atoms.orbits())
11
```

## Which other length sets occur?

We know that $\mathsf L(AB)=\{2,4,5\}$. What other length sets have
minimum 2? Search the complete catalogue through minimum 2 and list
the keys of the last layer:

```{doctest}
>>> layers = atoms.length_sets_by_minimum(2, symmetry=True)
>>> sorted(map(sorted, layers[2]))
[[2], [2, 3], [2, 3, 4], [2, 4], [2, 4, 5]]
>>> example = layers[2][frozenset({2, 4, 5})]
>>> len(example), sorted(example.length_set())
(10, [2, 4, 5])
```

The bound limits the **shortest** factorization, so 5 can still occur.
Each key is a length set. Its value is a sequence with that length set
and as few terms as possible, excluding the term $0$. So our ten-term
product $AB$ is already a shortest example. The
[family search guide](how-to/families.md#distinct-length-sets-by-minimum)
explains how symmetry saves work and how to include zeros.

## Zero-sum constants

The Davenport, eta and Erdős–Ginzburg–Ziv constants are computed exactly:

```{doctest}
>>> from zero_sum_sequences import (
...     davenport_constant, erdos_ginzburg_ziv_constant, eta_constant)
>>> davenport_constant(S)
5
>>> eta_constant(S)
6
>>> erdos_ginzburg_ziv_constant(S)
9
```

{py:func}`~zero_sum_sequences.zero_sum_constant` accepts any finite,
nonempty set of positive subsequence lengths and also reports extremal
sequences up to symmetry by default.

## Next steps

- The [tutorial](tutorial.md) continues these examples interactively in
  the browser, including the factorization graph and atoms on a prescribed
  support.
- The [how-to guides](how-to/index.md) solve common research tasks.
- [Definitions](definitions.md) fixes the notation, and
  [Scope and performance](performance.md) explains when results are
  complete and what is feasible.
- The [API reference](api/index.rst) documents every class and function.

## SageMath

SageMath is optional. If you already use Sage with Python 3.12 or
newer, install the ordinary package into Sage's Python environment:

```console
sage -pip install zero-sum-sequences
```

You can then pass [Sage parents](how-to/groups.md#sagemath-parents) such
as `GF(3)**2` directly to `AdditiveSequenceSpace`.

For a separate Python environment without Sage, the `sage` extra installs
`sagelite` with its GAP runtime. The pinned versions provide wheels for
CPython 3.12–3.14 on Linux (glibc 2.28 or newer, x86-64 or ARM64).
The integration tests run on Linux with Python 3.12.

```console
python -m pip install 'zero-sum-sequences[sage]'
```

## Development

From a checkout, install the locked environment and run the tests:

```console
uv sync --locked
uv run --locked python -m pytest
```

For the Sage integration tests, run
`uv run --locked --extra sage python -m pytest`. To reproduce the timings,
see the [benchmark guide](https://github.com/behackl/zero-sum-sequences/blob/main/benchmarks/README.md).
