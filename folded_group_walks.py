"""Exact laws for mirrored sequences of independent small-group actions."""

from fractions import Fraction


def _exact(value):
    if type(value) not in (int, Fraction):
        raise TypeError("use int or Fraction, not float or bool")
    return Fraction(value)


class GroupWalk:
    """Multiplication table indexed from zero, with zero the identity.

    Reflection defaults to group inversion. A custom reflection must be
    involutive and reverse the order of each product.
    """

    def __init__(self, table, reflection=None):
        mul = tuple(tuple(row) for row in table)
        n = len(mul)
        ids = tuple(range(n))
        if not n or any(len(row) != n for row in mul):
            raise ValueError("expected a nonempty square table")
        for row in (*mul, *zip(*mul)):
            if any(type(x) is not int for x in row) or tuple(sorted(row)) != ids:
                raise ValueError("expected integer permutations in rows and columns")
        if mul[0] != ids or any(row[0] != i for i, row in enumerate(mul)):
            raise ValueError("identity index must be zero")
        for a in ids:
            for b in ids:
                if any(mul[mul[a][b]][c] != mul[a][mul[b][c]] for c in ids):
                    raise ValueError("table is not associative")
        if reflection is None:
            theta = tuple(row.index(0) for row in mul)
        else:
            theta = tuple(reflection)
        if any(type(t) is not int for t in theta) or tuple(sorted(theta)) != ids:
            raise ValueError("expected a permutation for reflection")
        if any(theta[theta[i]] != i for i in ids):
            raise ValueError("reflection is not involutive")
        if any(theta[mul[a][b]] != mul[theta[b]][theta[a]]
               for a in ids for b in ids):
            raise ValueError("reflection must reverse products")
        self._mul = mul
        self._theta = theta
        self._unit = tuple(Fraction(int(i == 0)) for i in ids)

    def _pmf(self, values):
        p = tuple(map(_exact, values))
        if len(p) != len(self._mul) or any(x < 0 for x in p) or sum(p) != 1:
            raise ValueError("expected one nonnegative weight per element, totaling 1")
        return p

    def _product(self, left, right):
        out = [Fraction(0)] * len(left)
        support = [(j, p) for j, p in enumerate(right) if p]
        for row, a in zip(self._mul, left):
            if a:
                for j, b in support:
                    out[row[j]] += a * b
        return tuple(out)

    def _scan(self, steps):
        p = self._unit
        yield p
        for row in steps:
            p = self._product(self._pmf(row), p)
            yield p

    def folded(self, steps, middle=None):
        """Distribution of reflection(Y) * Z * X with Y an independent copy of X."""
        z = self._unit if middle is None else self._pmf(middle)
        for p in self._scan(steps):
            pass
        return self._product(tuple(p[t] for t in self._theta), self._product(z, p))

    def bounds(self, steps):
        """Yield relative error upper bounds for cuts 0 through len(steps)."""
        for p in self._scan(steps):
            yield len(p) * sum(x*x for x in p) - 1

    def first_cut(self, steps, tolerance):
        """Return (prefix length, bound) or None. Does not read past a hit."""
        limit = _exact(tolerance)
        if limit < 0:
            raise ValueError("tolerance must be nonnegative")
        for k, bound in enumerate(self.bounds(steps)):
            if bound <= limit:
                return k, bound
        return None
