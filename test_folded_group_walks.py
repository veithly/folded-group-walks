import unittest
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
from random import Random

from folded_group_walks import GroupWalk


def cyclic(n):
    return [[(i+j) % n for j in range(n)] for i in range(n)]


def symmetric():
    elems = list(permutations(range(3)))
    return [[elems.index(tuple(a[j] for j in b)) for b in elems] for a in elems]


def normal(row):
    return tuple(F(x, sum(row)) for x in row)


def brute(table, theta, steps, middle):
    # Enumerate all independent outcomes chronologically with integer weights.
    rows = steps + [middle] + steps[::-1]
    k = len(steps)
    weights = [0] * len(table)
    for path in product(*(tuple(i for i, x in enumerate(row) if x) for row in rows)):
        state = 0
        for t, u in enumerate(path):
            state = table[theta[u] if t > k else u][state]
        weights[state] += prod(row[u] for row, u in zip(rows, path))
    return normal(weights)


class Tests(unittest.TestCase):
    def test_empty_and_unit(self):
        walk = GroupWalk(cyclic(3))
        self.assertEqual(walk.folded([]), (1, 0, 0))
        self.assertEqual(walk.folded([], [0, 0, 1]), (0, 0, 1))
        self.assertEqual(walk.first_cut([], 0), None)
        self.assertEqual(walk.first_cut([], 2), (0, 2))
        self.assertEqual(GroupWalk([[0]]).first_cut([], 0), (0, 0))

    def test_independent_not_identical_draws(self):
        walk = GroupWalk(cyclic(2))
        self.assertEqual(walk.folded([[F(1, 4), F(3, 4)]]), (F(5, 8), F(3, 8)))

    def test_exhaustive_outcomes(self):
        rng = Random(12455)
        tables = [cyclic(n) for n in range(1, 5)] + [symmetric()]
        cases = 0
        for table in tables:
            n = len(table)
            inv = [row.index(0) for row in table]
            custom = ([table[1][table[t][1]] for t in inv] if n == 6
                      else list(range(n)))
            for reflection in [None, custom]:
                walk = GroupWalk(table, reflection)
                theta = inv if reflection is None else reflection
                for _ in range(24):
                    def row():
                        return [rng.randrange(4) for _ in range(n-1)] + [rng.randrange(1, 6)]
                    steps, middle = [row(), row()], row()
                    p = walk.folded(map(normal, steps), normal(middle))
                    self.assertEqual(p, brute(table, theta, steps, middle))
                    bounds = list(walk.bounds(map(normal, steps)))
                    self.assertEqual(bounds, sorted(bounds, reverse=True))
                    self.assertLessEqual(max(abs(n*x-1) for x in p), bounds[-1])
                    self.assertTrue(all(isinstance(x, F) for x in p + tuple(bounds)))
                    cases += 1
        self.assertEqual(cases, 240)

    def test_noncommuting_order(self):
        tab = symmetric()
        walk = GroupWalk(tab)
        self.assertNotEqual(tab[1][2], tab[2][1])
        unit = lambda g: [int(i == g) for i in range(6)]
        result = walk.folded([unit(1), unit(2)], unit(1))
        self.assertEqual(result, tuple(unit(tab[1][tab[2][tab[1][tab[2][1]]]])))
        self.assertNotEqual(result, walk.folded([unit(2), unit(1)], unit(1)))

    def test_tight_bounds_on_long_sequences(self):
        # Each action is deterministic with chance q, else a uniform reset.
        # Without a reset the deterministic mirrored word cancels exactly.
        table = symmetric()
        q = F(5, 7)
        walk = GroupWalk(table)
        rows = [[q*int(i == j % 6) + (1-q)/6 for i in range(6)]
                for j in range(120)]
        bounds = list(walk.bounds(rows))
        self.assertEqual(bounds, [5*q**(2*k) for k in range(121)])
        self.assertEqual(walk.first_cut(rows, bounds[99]), (99, bounds[99]))
        self.assertIsNone(walk.first_cut(rows, bounds[-1] / 2))
        out = walk.folded(rows)
        self.assertEqual(max(abs(6*p-1) for p in out), bounds[-1])

    def test_laziness(self):
        def rows():
            yield [F(1, 3)] * 3
            raise AssertionError("read past cutoff")
        self.assertEqual(GroupWalk(cyclic(3)).first_cut(rows(), 0), (1, 0))

    def test_invalid_rows_and_limits(self):
        walk = GroupWalk(cyclic(2))
        for row in [[], [1], [0, 0], [1, 1], [2, -1], [F(1, 4), F(1, 2)]]:
            with self.assertRaises(ValueError):
                walk.folded([row])
            with self.assertRaises(ValueError):
                walk.folded([], row)
        for x in (1.0, True, '1'):
            with self.assertRaises(TypeError):
                walk.folded([[x, 0]])
            with self.assertRaises(TypeError):
                walk.first_cut([], x)
        with self.assertRaises(ValueError):
            walk.first_cut([], -1)

    def test_invalid_structure(self):
        for table in [[], [[]], [[False]], [[0, 1], [0, 1]], [[1, 0], [0, 1]],
                      [[0, 1], [1, 1]], [[0, 1, 2], [1, 0, 2], [2, 2, 0]]]:
            with self.assertRaises(ValueError):
                GroupWalk(table)
        for theta in ([0], [0, 0, 1], [0, True, 2], [2, 0, 1], [2, 1, 0]):
            with self.assertRaises(ValueError):
                GroupWalk(cyclic(3), theta)
        with self.assertRaises(ValueError):
            GroupWalk(symmetric(), range(6))

    def test_nonassociative_latin_square(self):
        loop = [[0, 1, 2, 3, 4], [1, 0, 3, 4, 2], [2, 4, 0, 1, 3],
                [3, 2, 4, 0, 1], [4, 3, 1, 2, 0]]
        with self.assertRaisesRegex(ValueError, "associative"):
            GroupWalk(loop)


if __name__ == "__main__":
    unittest.main()
