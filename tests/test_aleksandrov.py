import unittest
from collections import Counter
from math import comb, gcd

from aleksandrovlab.core import (
    apply_unimodular, area2, boundary_points, census, census_bruteforce,
    collision_groups, count_lines, count_profile, covariogram,
    covariogram_second_difference, det_values, difference_directions,
    greedy_distinguishing_directions, group_by_signature, hull,
    is_symmetric_convex, joint_hull_owners, lattice_points, max_count,
    mean_count_over_directions, min_count, pair_collision_identity,
    primitive_direction, reconstruct, signature, truncated_signature,
)

POLYS2 = census(2)
POLYS3 = census(3)


class TestGeometry(unittest.TestCase):
    def test_hull_square(self):
        self.assertEqual(hull([(1, 1), (-1, -1), (1, -1), (-1, 1), (0, 0)]),
                         [(-1, -1), (1, -1), (1, 1), (-1, 1)])

    def test_lattice_points_square(self):
        S = lattice_points([(1, 1), (-1, -1), (1, -1), (-1, 1)])
        self.assertEqual(len(S), 9)

    def test_is_symmetric_convex(self):
        self.assertTrue(is_symmetric_convex(
            lattice_points([(2, 0), (0, 2), (-2, 0), (0, -2)])))
        # missing an interior lattice point
        S = set(lattice_points([(2, 0), (0, 2), (-2, 0), (0, -2)]))
        S.discard((1, 0)); S.discard((-1, 0))
        self.assertFalse(is_symmetric_convex(S))
        # not symmetric
        self.assertFalse(is_symmetric_convex(
            lattice_points([(2, 0), (0, 2), (-1, 0), (0, -2)])))
        # degenerate segment
        self.assertFalse(is_symmetric_convex({(0, 0), (1, 1), (-1, -1)}))

    def test_pick_theorem_census3(self):
        for verts, S in POLYS3:
            b = boundary_points(S)
            self.assertEqual(area2(verts), 2 * (len(S) - b) + b - 2)


class TestCensus(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(len(POLYS2), 165)
        self.assertEqual(len(POLYS3), 1808)

    def test_bruteforce_crosscheck(self):
        self.assertEqual(census_bruteforce(2), POLYS2)

    def test_all_valid_and_unique(self):
        seen = set()
        for verts, S in POLYS3:
            self.assertTrue(is_symmetric_convex(S))
            self.assertEqual(tuple(hull(S)), verts)
            self.assertNotIn(S, seen)
            seen.add(S)
            self.assertEqual(len(S) % 2, 1)  # origin + antipodal pairs


class TestCounts(unittest.TestCase):
    def test_primitive_direction(self):
        self.assertEqual(primitive_direction(2, 2), (1, 1))
        self.assertEqual(primitive_direction(-2, -2), (1, 1))
        self.assertEqual(primitive_direction(0, -3), (0, 1))
        with self.assertRaises(ValueError):
            primitive_direction(0, 0)

    def test_count_scaling_and_sign(self):
        for _, S in POLYS2[::17]:
            for u in [(1, 0), (1, 1), (2, 1), (3, -2)]:
                self.assertEqual(count_lines(S, u),
                                 count_lines(S, (3 * u[0], 3 * u[1])))
                self.assertEqual(count_lines(S, u),
                                 count_lines(S, (-u[0], -u[1])))

    def test_counts_odd_and_max_is_size(self):
        for _, S in POLYS3[::13]:
            self.assertEqual(max_count(S), len(S))
            for u in difference_directions(S):
                self.assertEqual(count_lines(S, u) % 2, 1)
            # a direction parallel to no difference attains |S|
            u = (1, 1000)
            while primitive_direction(*u) in difference_directions(S):
                u = (u[0] + 1, u[1])
            self.assertEqual(count_lines(S, u), len(S))

    def test_signature_matches_direct_counts(self):
        for _, S in POLYS2:
            size, items = signature(S)
            self.assertEqual(size, len(S))
            for u, c in items:
                self.assertEqual(count_lines(S, u), c)
                self.assertLess(c, size)
            # truncated signature agrees with direct counting
            for bound in (1, 2, 3):
                dirs = []
                for a in range(-bound, bound + 1):
                    for b in range(-bound, bound + 1):
                        if (a, b) == (0, 0) or gcd(abs(a), abs(b)) != 1:
                            continue
                        if a < 0 or (a == 0 and b < 0):
                            continue
                        dirs.append((a, b))
                self.assertEqual(truncated_signature(S, bound),
                                 tuple(count_lines(S, u) for u in dirs))

    def test_pair_collision_identity(self):
        for _, S in POLYS3[::29]:
            self.assertEqual(pair_collision_identity(S), comb(len(S), 2))

    def test_min_count_three_means_width_one(self):
        for _, S in POLYS3:
            for u, c in signature(S)[1]:
                if c == 3:
                    self.assertEqual(det_values(S, u), [-1, 0, 1])

    def test_mean_count_fraction(self):
        _, S = POLYS2[0]
        m = mean_count_over_directions(S, 2)
        self.assertLessEqual(m, len(S))


class TestCollisions(unittest.TestCase):
    def test_census2_two_triples(self):
        coll = collision_groups(POLYS2)
        self.assertEqual(len(coll), 2)
        for sig, members in coll.items():
            self.assertEqual(len(members), 3)
            self.assertEqual(sig[0], 11)               # max count
            self.assertEqual(min(c for _, c in sig[1]), 5)  # min count

    def test_census3_only_5_11_collides(self):
        coll = collision_groups(POLYS3)
        self.assertEqual(sorted(len(v) for v in coll.values()),
                         [2, 2, 2, 2, 3, 3])
        for sig in coll:
            self.assertEqual(sig[0], 11)
            self.assertEqual(min(c for _, c in sig[1]), 5)

    def test_exceptional_profile_and_shape(self):
        for members in collision_groups(POLYS3).values():
            for verts, S in members:
                self.assertEqual(sorted(count_profile(S).items()),
                                 [(5, 3), (7, 3), (9, 6)])
                self.assertEqual(len(verts), 4)       # parallelogram
                self.assertEqual(area2(verts), 16)
                self.assertEqual(boundary_points(S), 4)

    def test_joint_hull_alternating_octagon(self):
        for members in collision_groups(POLYS3).values():
            for i in range(len(members)):
                for j in range(i + 1, len(members)):
                    owners = [lab for _, lab in joint_hull_owners(
                        members[i][1], members[j][1])]
                    self.assertEqual(owners, list("ABABABAB"))

    def test_reconstruct(self):
        groups = group_by_signature(POLYS3)
        unique = next(sig for sig, m in groups.items() if len(m) == 1)
        self.assertEqual(len(reconstruct(unique, POLYS3)), 1)
        triple = next(sig for sig, m in groups.items() if len(m) == 3)
        self.assertEqual(len(reconstruct(triple, POLYS3)), 3)

    def test_truncated_needs_large_directions(self):
        # box bound 3 census: D=3 still ambiguous, D=5 separates fully
        # (up to the true collisions)
        for bound, expected_coll_polys in [(3, 108), (5, 14)]:
            groups = Counter(truncated_signature(S, bound) for _, S in POLYS3)
            self.assertEqual(
                sum(c for c in groups.values() if c > 1), expected_coll_polys)


class TestCovariogramAndUnimodular(unittest.TestCase):
    def test_covariogram_basics(self):
        for _, S in POLYS2[::31]:
            cov = covariogram(S)
            self.assertEqual(cov[(0, 0)], len(S))
            for (dx, dy), val in cov.items():
                self.assertEqual(cov[(-dx, -dy)], val)

    def test_triple_primitive_covariogram_identical(self):
        members = next(iter(collision_groups(POLYS2).values()))
        prims = []
        for _, S in members:
            cov = covariogram(S)
            prims.append({v: val for v, val in cov.items()
                          if gcd(abs(v[0]), abs(v[1])) == 1})
        self.assertEqual(prims[0], prims[1])
        self.assertEqual(prims[1], prims[2])
        # but full covariograms differ (non-primitive shifts)
        full = [covariogram(S) for _, S in members]
        self.assertNotEqual(full[0], full[1])

    def test_second_difference_values(self):
        members = next(iter(collision_groups(POLYS2).values()))
        vals = [covariogram_second_difference(S, (1, 0)) for _, S in members]
        self.assertEqual(vals, [2, 2, 2])

    def test_unimodular_preserves_profile(self):
        for _, S in POLYS2[::23]:
            T = apply_unimodular(S, ((1, 1), (0, 1)))
            self.assertTrue(is_symmetric_convex(T))
            self.assertEqual(count_profile(S), count_profile(T))
            self.assertEqual(min_count(S), min_count(T))
        with self.assertRaises(ValueError):
            apply_unimodular(POLYS2[0][1], ((2, 0), (0, 1)))


class TestGreedy(unittest.TestCase):
    def test_greedy_reaches_collision_floor(self):
        chosen = greedy_distinguishing_directions(POLYS2)
        # ambiguous pairs left = 2 triples * C(3,2) = 6
        self.assertEqual(chosen[-1][1], 6)
        scores = [s for _, s in chosen]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.assertLessEqual(len(chosen), 25)


if __name__ == "__main__":
    unittest.main()
