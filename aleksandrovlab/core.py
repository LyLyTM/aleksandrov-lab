"""Exact census for the Aleksandrov projection problem on lattice polygons.

Model (defined explicitly by this lab; only the abstract of
arXiv:2612.38112 was read, the authors' proof is not reproduced):

* ``P`` is an origin-symmetric convex lattice polygon, represented by
  ``S = P`` intersect ``Z^2``: a finite origin-symmetric set of lattice
  points that is convex-closed (``S`` equals the lattice points of its
  convex hull) and spans a genuine 2D polygon.
* For a nonzero integer vector ``u`` the Aleksandrov count ``c(u)`` is
  the number of lines parallel to ``u`` that contain a lattice point of
  ``P``.  Those lines are ``{x : det(u, x) = k}``, so
  ``c(u) = |{det(u, p) : p in S}|``.  Scaling ``u`` or flipping its sign
  does not change the count, so ``c`` depends only on the primitive
  direction of ``u`` up to sign.

Two elementary facts make the full count function a finite object:

* If the direction of ``u`` is not parallel to any difference ``p - q``
  of points of ``S``, then ``det(u, .)`` is injective on ``S`` and
  ``c(u) = |S|``.  Hence the largest count equals ``|S|`` exactly, and
  only the finitely many primitive directions parallel to a difference
  can give a smaller count.  The *signature* of ``S`` is the dict of
  those exceptional directions and their counts, together with ``|S|``.
* The det-values are symmetric about 0 and contain 0, so every count
  is odd.

The census enumerates all such ``S`` inside the box ``[-B, B]^2`` by
backtracking over antipodal point pairs with convexity-closure
propagation: including pairs ``p`` and ``q`` forces every lattice point
of ``conv{+-p, +-q}`` into ``S``.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, gcd


# ---------------------------------------------------------------- geometry

def hull(points):
    """Convex hull vertices (CCW, no repeated endpoint, collinear
    boundary points removed) by Andrew's monotone chain."""
    pts = sorted(set(points))
    if len(pts) <= 1:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _in_convex(pt, verts):
    """True iff pt lies in conv(verts); verts from hull()."""
    n = len(verts)
    if n == 1:
        return pt == verts[0]
    if n == 2:
        a, b = verts
        return ((b[0] - a[0]) * (pt[1] - a[1]) == (b[1] - a[1]) * (pt[0] - a[0])
                and min(a[0], b[0]) <= pt[0] <= max(a[0], b[0])
                and min(a[1], b[1]) <= pt[1] <= max(a[1], b[1]))
    for i in range(n):
        a = verts[i]
        b = verts[(i + 1) % n]
        if (b[0] - a[0]) * (pt[1] - a[1]) - (b[1] - a[1]) * (pt[0] - a[0]) < 0:
            return False
    return True


def lattice_points(vertices, bound=None):
    """All lattice points of conv(vertices), as a frozenset."""
    verts = hull(vertices)
    if bound is None:
        bound = max(max(abs(x), abs(y)) for x, y in verts)
    return frozenset(
        (x, y)
        for x in range(-bound, bound + 1)
        for y in range(-bound, bound + 1)
        if _in_convex((x, y), verts)
    )


def is_symmetric_convex(S):
    """True iff S is the lattice point set of an origin-symmetric
    convex lattice polygon (2D)."""
    S = frozenset(S)
    if (0, 0) not in S:
        return False
    if any((-x, -y) not in S for x, y in S):
        return False
    verts = hull(S)
    if len(verts) < 3:
        return False
    return lattice_points(verts) == S


def area2(vertices):
    """Twice the Euclidean area (integer) of the polygon."""
    h = hull(vertices)
    return abs(sum(h[i][0] * h[(i + 1) % len(h)][1]
                   - h[(i + 1) % len(h)][0] * h[i][1] for i in range(len(h))))


def boundary_points(S):
    """Number of points of S on the boundary of conv(S)."""
    verts = hull(S)
    total = 0
    for i in range(len(verts)):
        a = verts[i]
        b = verts[(i + 1) % len(verts)]
        total += gcd(abs(b[0] - a[0]), abs(b[1] - a[1]))
    return total


# ------------------------------------------------------------------- census

def census(bound):
    """All origin-symmetric convex lattice polygons with lattice points
    inside [-bound, bound]^2.

    Returns a list of (vertices_tuple, frozenset_of_lattice_points),
    sorted by vertex tuple.  Enumeration is over antipodal pairs with
    convexity-closure propagation (pairs ordered by decreasing radius,
    which prunes far better than increasing radius).
    """
    pairs = []
    for x in range(-bound, bound + 1):
        for y in range(-bound, bound + 1):
            if (x > 0) or (x == 0 and y > 0):
                pairs.append((x, y))
    pairs.sort(key=lambda p: (-(p[0] * p[0] + p[1] * p[1]), p))
    index = {p: i for i, p in enumerate(pairs)}

    def pair_index(pt):
        if pt == (0, 0):
            return -1
        if pt in index:
            return index[pt]
        return index[(-pt[0], -pt[1])]

    n = len(pairs)
    all_pts = [(x, y) for x in range(-bound, bound + 1)
               for y in range(-bound, bound + 1)]
    # forced[i][j]: bitmask of pairs forced in by including pairs i, j.
    forced = [[0] * n for _ in range(n)]
    for i, p in enumerate(pairs):
        for j, q in enumerate(pairs):
            h = hull([p, (-p[0], -p[1]), q, (-q[0], -q[1])])
            mask = 0
            for pt in all_pts:
                if _in_convex(pt, h):
                    k = pair_index(pt)
                    if k >= 0:
                        mask |= 1 << k
            forced[i][j] = mask

    closed = []

    def closure(included, new_i):
        inc = included | (1 << new_i)
        queue = [new_i]
        while queue:
            i = queue.pop()
            need = 0
            tmp = inc
            while tmp:
                lsb = tmp & -tmp
                need |= forced[i][lsb.bit_length() - 1]
                tmp ^= lsb
            new = need & ~inc
            while new:
                lsb = new & -new
                k = lsb.bit_length() - 1
                new ^= lsb
                inc |= 1 << k
                queue.append(k)
        return inc

    def rec(included, excluded):
        rest = ~included & ~excluded & ((1 << n) - 1)
        if not rest:
            closed.append(included)
            return
        i = (rest & -rest).bit_length() - 1
        rec(included, excluded | (1 << i))          # exclude pair i
        inc = closure(included, i)                  # include pair i
        if not inc & excluded:
            rec(inc, excluded)

    rec(0, 0)
    polys = []
    for mask in closed:
        S = {(0, 0)}
        for i, p in enumerate(pairs):
            if mask >> i & 1:
                S.add(p)
                S.add((-p[0], -p[1]))
        verts = hull(S)
        if len(verts) >= 3:
            polys.append((tuple(verts), frozenset(S)))
    polys.sort()
    return polys


def census_bruteforce(bound):
    """Independent subset enumeration, for cross-checking census()."""
    pairs = [(x, y) for x in range(-bound, bound + 1)
             for y in range(-bound, bound + 1)
             if (x > 0) or (x == 0 and y > 0)]
    out = []
    for mask in range(1 << len(pairs)):
        S = {(0, 0)}
        for i, p in enumerate(pairs):
            if mask >> i & 1:
                S.add(p)
                S.add((-p[0], -p[1]))
        if is_symmetric_convex(S):
            out.append((tuple(hull(S)), frozenset(S)))
    out.sort()
    return out


# ------------------------------------------------------------- count function

def primitive_direction(dx, dy):
    """Canonical primitive representative of a direction (up to sign)."""
    if dx == 0 and dy == 0:
        raise ValueError("zero direction")
    g = gcd(abs(dx), abs(dy))
    dx //= g
    dy //= g
    if dx < 0 or (dx == 0 and dy < 0):
        dx, dy = -dx, -dy
    return (dx, dy)


def count_lines(S, u):
    """Aleksandrov count c(u): lines parallel to u through points of S."""
    a, b = u
    return len({a * y - b * x for x, y in S})


def det_values(S, u):
    a, b = u
    return sorted({a * y - b * x for x, y in S})


def difference_directions(S):
    """Primitive directions parallel to some difference of points of S.
    Exactly these directions can have c(u) < |S|."""
    dirs = set()
    pts = list(S)
    for p in pts:
        for q in pts:
            if p != q:
                dirs.add(primitive_direction(p[0] - q[0], p[1] - q[1]))
    return dirs


def signature(S):
    """Full count function as a finite object: (|S|, tuple of
    (direction, count) for directions with count < |S|, sorted).
    Every other primitive direction has count exactly |S|."""
    items = []
    for u in difference_directions(S):
        c = count_lines(S, u)
        if c < len(S):
            items.append((u, c))
    return (len(S), tuple(sorted(items)))


def min_count(S):
    sig = signature(S)
    if not sig[1]:
        return sig[0]
    return min(c for _, c in sig[1])


def max_count(S):
    """Largest Aleksandrov count; equals |S| (see module docstring)."""
    return len(S)


def truncated_signature(S, bound):
    """Counts only for primitive directions with both components in
    [-bound, bound] (canonical representatives), as a tuple."""
    dirs = []
    for a in range(-bound, bound + 1):
        for b in range(-bound, bound + 1):
            if (a, b) == (0, 0) or gcd(abs(a), abs(b)) != 1:
                continue
            if a < 0 or (a == 0 and b < 0):
                continue
            dirs.append((a, b))
    # Directions outside the signature have count exactly |S|.
    sig = dict(signature(S)[1])
    return tuple(sig.get(u, len(S)) for u in dirs)


def group_by_signature(polys):
    groups = defaultdict(list)
    for verts, S in polys:
        groups[signature(S)].append((verts, S))
    return dict(groups)


def collision_groups(polys):
    """Signature classes containing more than one polygon."""
    return {sig: members for sig, members in group_by_signature(polys).items()
            if len(members) > 1}


# --------------------------------------------------------------- covariogram

def covariogram(S, bound=None):
    """Discrete covariogram g(v) = |S cap (S + v)| for all shifts v
    with a nonzero value, as a dict."""
    if bound is None:
        bound = 2 * max(max(abs(x), abs(y)) for x, y in S)
    out = {}
    for dx in range(-bound, bound + 1):
        for dy in range(-bound, bound + 1):
            val = len(S & {(x + dx, y + dy) for x, y in S})
            if val:
                out[(dx, dy)] = val
    return out


def covariogram_second_difference(S, v):
    """g(0) - 2 g(v) + g(2v) for a shift v (missing values are 0)."""
    def g(w):
        return len(S & {(x + w[0], y + w[1]) for x, y in S})
    return g((0, 0)) - 2 * g(v) + g((2 * v[0], 2 * v[1]))


# ------------------------------------------------------------------ analysis

def joint_hull_owners(S, T):
    """Vertices of conv(S union T) with owner labels: 'A' if the vertex
    is a vertex of conv(S), 'B' if of conv(T), 'AB' if both, '-' if
    neither (a non-vertex lattice point of one polygon)."""
    verts_s = set(hull(S))
    verts_t = set(hull(T))
    out = []
    for p in hull(list(S) + list(T)):
        label = ("A" if p in verts_s else "") + ("B" if p in verts_t else "")
        out.append((p, label or "-"))
    return out


def pair_collision_identity(S):
    """Sum over exceptional directions of sum over det-fibers of
    C(fiber_size, 2).  Each pair of points collides in exactly one
    primitive direction, so this must equal C(|S|, 2)."""
    total = 0
    for u in difference_directions(S):
        fibers = Counter(u[0] * y - u[1] * x for x, y in S)
        total += sum(comb(k, 2) for k in fibers.values())
    return total


def apply_unimodular(S, matrix):
    """Image of S under a 2x2 integer matrix ((a, b), (c, d))."""
    (a, b), (c, d) = matrix
    if abs(a * d - b * c) != 1:
        raise ValueError("not unimodular")
    return frozenset((a * x + b * y, c * x + d * y) for x, y in S)


def greedy_distinguishing_directions(polys):
    """Greedily choose primitive directions whose counts separate the
    census polygons, minimising the number of still-ambiguous pairs
    sum C(group_size, 2) at each step.  Returns a list of
    (direction, ambiguous_pairs_after) until no direction helps
    (the remaining ambiguity is the true signature collisions)."""
    # candidate directions: every direction exceptional for some polygon
    cand = set()
    sigs = []
    for _, S in polys:
        sig = dict(signature(S)[1])
        sigs.append((len(S), sig))
        cand.update(sig)
    cand = sorted(cand)
    counts = [{u: sig.get(u, size) for u in cand} for size, sig in sigs]

    def ambiguous(groups):
        return sum(comb(len(g), 2) for g in groups)

    groups = [list(range(len(polys)))]
    chosen = []
    remaining = list(cand)
    while True:
        best = None
        for u in remaining:
            split = []
            for g in groups:
                by = defaultdict(list)
                for i in g:
                    by[counts[i][u]].append(i)
                split.extend(by.values())
            score = ambiguous(split)
            if best is None or score < best[0]:
                best = (score, u, split)
        if best is None or best[0] == ambiguous(groups):
            break
        _, u, groups = best
        remaining.remove(u)
        chosen.append((u, ambiguous(groups)))
    return chosen


def reconstruct(sig, polys):
    """All census polygons with the given full signature."""
    return [(verts, S) for verts, S in polys if signature(S) == sig]


def count_profile(S):
    """Counter of counts over exceptional directions."""
    return Counter(c for _, c in signature(S)[1])


def mean_count_over_directions(S, bound):
    """Mean of c(u) over primitive directions in the box, as Fraction
    (a truncated statistic; the full mean over all directions is |S|
    in the density sense, since exceptional directions are finite)."""
    vals = truncated_signature(S, bound)
    return Fraction(sum(vals), len(vals))
