# folded-group-walks

Compute exact outcome probabilities for mirrored sequences of independent
random operations on a small finite group. A use case is checking how evenly
a shuffled orientation is distributed after an outbound sequence, a middle
turn, and a fresh randomized return. Python 3.10+, standard library, MIT.
Copy `folded_group_walks.py` into your project.

>>> from fractions import Fraction as F
>>> from folded_group_walks import GroupWalk
>>> turn = GroupWalk([[0, 1, 2], [1, 2, 0], [2, 0, 1]])
>>> step = [F(1, 2), F(1, 2), 0]
>>> turn.folded([step])
(Fraction(1, 2), Fraction(1, 4), Fraction(1, 4))
>>> list(turn.bounds([step, step]))
[Fraction(2, 1), Fraction(1, 2), Fraction(1, 8)]
>>> turn.first_cut([step] * 10, F(1, 5))
(2, Fraction(1, 8))

## Order and independence

For a group of order N, table entry [a][b] means a times b. Group elements
are numbered 0 through N−1 and 0 is the identity. The constructor checks
the full table, including associativity. Optional `reflection` is a
permutation θ with θ² = identity and θ(ab) = θ(b)θ(a); default: inversion.

Each step is a probability row indexed by group element. Rows contain
nonnegative ints or Fractions summing to one, never floats or booleans.
A step acts on the **left**. For rows 1 through k sampled in order, write
X = U_k … U_1. Sample Y independently using the same rows, and Z from the
optional middle row (default: identity). The returned tuple gives the law
of θ(Y) Z X. This does **not** reuse the sampled outbound moves on return.

## Early stopping

`bounds` yields a rational upper bound on the largest relative deviation
|N·probability − 1| of any final outcome, starting with the empty prefix.
It applies for any independent middle row and all extensions by further
mirrored steps. `first_cut` returns the earliest prefix length and bound
meeting a nonnegative rational tolerance, without reading later rows.
None means the test did not succeed, not that the output misses tolerance.

For prefix probabilities p the bound is N Σ p² − 1. Conditional on a fixed
middle action, the probability of a particular outcome is a dot product of
p with a permutation of p. Subtracting 1/N and using Cauchy–Schwarz on
centered rows gives this bound. Averaging over the independent middle
action preserves it. Extending the prefix averages translates of p, so
the squared norm cannot increase. Only one prefix distribution is needed.

Table validation costs O(N³), then O((k+1)N²) arithmetic operations and
O(N²) space including the table. Integer bit lengths can grow with k.
Designed for small groups, not asymptotic mixing or stationarity.

    python3 -B -m doctest README.md
    python3 -B -m unittest -q

The tests include 240 comparisons against exhaustive outcome enumeration
on cyclic groups and the noncommutative group of permutations of three
objects. A 120-step sequence of mixtures of permutations and uniform
resets checks exact high-denominator bounds against a closed form.
