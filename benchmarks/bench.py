"""Census tables for aleksandrov-lab.  Run: python3 -m benchmarks.bench"""

import time
from collections import Counter, defaultdict
from math import comb, gcd

from aleksandrovlab.core import (
    apply_unimodular, area2, boundary_points, census, count_profile,
    covariogram, covariogram_second_difference, det_values,
    greedy_distinguishing_directions, joint_hull_owners,
    pair_collision_identity, signature,
)


def main():
    t0 = time.time()
    polys = {b: census(b) for b in (2, 3, 4)}
    sigs4 = [signature(S) for _, S in polys[4]]
    groups4 = defaultdict(list)
    for (verts, S), sig in zip(polys[4], sigs4):
        groups4[sig].append((verts, S))
    coll4 = {k: v for k, v in groups4.items() if len(v) > 1}

    print("== 1. Census: polygons / signatures / collision classes ==")
    for b in (2, 3):
        groups = defaultdict(int)
        for _, S in polys[b]:
            groups[signature(S)] += 1
        coll = [c for c in groups.values() if c > 1]
        print(f"B={b}: {len(polys[b])} polygons, {len(groups)} signatures, "
              f"{len(coll)} collision classes (sizes {sorted(coll)})")
    print(f"B=4: {len(polys[4])} polygons, {len(groups4)} signatures, "
          f"{len(coll4)} collision classes "
          f"(sizes {sorted(len(v) for v in coll4.values())})")

    print("\n== 2. Min count (=min over directions) by |S|, B=4 ==")
    table = Counter()
    for (_, S), sig in zip(polys[4], sigs4):
        mn = min(c for _, c in sig[1]) if sig[1] else len(S)
        table[(mn, len(S))] += 1
    for mn in sorted({k[0] for k in table}):
        row = {size: n for (m, size), n in sorted(table.items()) if m == mn}
        print(f"min={mn}: total {sum(row.values())}, |S| range "
              f"{min(row)}..{max(row)}, at |S|=11: {row.get(11, 0)}")

    print("\n== 3. The exceptional triples (min 5, max 11), B=4 ==")
    for sig, members in sorted(coll4.items(), key=lambda kv: kv[1][0][0]):
        print("signature profile",
              sorted(Counter(c for _, c in sig[1]).items()))
        for verts, S in members:
            print(f"  vertices {verts}  area2={area2(verts)} "
                  f"boundary={boundary_points(S)}")

    print("\n== 4. Joint hulls of collision pairs ==")
    owners_counter = Counter()
    for members in coll4.values():
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                owners = "".join(lab for _, lab in joint_hull_owners(
                    members[i][1], members[j][1]))
                owners_counter[owners] += 1
    print(dict(owners_counter))

    print("\n== 5. Truncated signatures (directions in [-D,D]^2), B=4 ==")
    for d in range(1, 8):
        dirs = [(a, b) for a in range(-d, d + 1) for b in range(-d, d + 1)
                if (a, b) != (0, 0) and gcd(abs(a), abs(b)) == 1
                and not (a < 0 or (a == 0 and b < 0))]
        groups = Counter()
        for (_, S), sig in zip(polys[4], sigs4):
            sd = dict(sig[1])
            groups[tuple(sd.get(u, len(S)) for u in dirs)] += 1
        print(f"D={d}: {len(dirs)} directions, {len(groups)} groups, "
              f"{sum(c for c in groups.values() if c > 1)} polygons in "
              f"collision groups, max group {max(groups.values())}")

    print("\n== 6. Greedy distinguishing directions, B=3 census ==")
    chosen = greedy_distinguishing_directions(polys[3])
    print(f"ambiguous pairs start {comb(len(polys[3]), 2)}")
    for u, score in chosen:
        print(f"  add direction {u}: ambiguous pairs -> {score}")

    print("\n== 7. Covariogram of an exceptional triple ==")
    members = next(iter(coll4.values()))
    prims = []
    for verts, S in members:
        cov = covariogram(S)
        prims.append({v: val for v, val in cov.items()
                      if gcd(abs(v[0]), abs(v[1])) == 1})
        print(f"{verts}: |cov support|={len(cov)}, "
              f"primitive support={len(prims[-1])}")
    print("primitive covariograms identical:",
          prims[0] == prims[1] == prims[2])
    print("full covariograms identical:",
          covariogram(members[0][1]) == covariogram(members[1][1]))
    for v in [(1, 0), (0, 1), (1, 1), (1, -1)]:
        print(f"second difference at {v}:",
              [covariogram_second_difference(S, v) for _, S in members])

    print("\n== 8. Identities checked on the whole B=3 census ==")
    odd_ok = pick_ok = pair_ok = width1_ok = True
    for verts, S in polys[3]:
        sig = signature(S)
        odd_ok &= all(c % 2 == 1 for _, c in sig[1])
        b = boundary_points(S)
        pick_ok &= area2(verts) == 2 * (len(S) - b) + b - 2
        pair_ok &= pair_collision_identity(S) == comb(len(S), 2)
        width1_ok &= all(det_values(S, u) == [-1, 0, 1]
                         for u, c in sig[1] if c == 3)
    print(f"all counts odd: {odd_ok}; Pick: {pick_ok}; "
          f"pair-collision identity: {pair_ok}; "
          f"count 3 => det values {{-1,0,1}}: {width1_ok}")

    print("\n== 9. Shape statistics, B=4 ==")
    print("vertex counts:", sorted(Counter(len(v) for v, _ in polys[4]).items()))
    mindirs = Counter()
    for (_, S), sig in zip(polys[4], sigs4):
        mn = min(c for _, c in sig[1]) if sig[1] else len(S)
        mindirs[sum(1 for _, c in sig[1] if c == mn)] += 1
    print("number of min-achieving directions:", sorted(mindirs.items()))
    exc = [len(sig[1]) for sig in sigs4]
    print(f"exceptional directions per polygon: min {min(exc)}, "
          f"max {max(exc)}")

    print("\n== 10. Unimodular orbit of an exceptional polygon ==")
    gens = [((1, 1), (0, 1)), ((1, -1), (0, 1)), ((1, 0), (1, 1)),
            ((1, 0), (-1, 1)), ((0, 1), (1, 0)), ((-1, 0), (0, 1))]
    members_all = [S for v in coll4.values() for _, S in v]
    seen = {members_all[0]}
    frontier = [members_all[0]]
    for step in range(1, 7):
        new = []
        for S in frontier:
            for m in gens:
                T = apply_unimodular(S, m)
                if T not in seen and all(abs(x) <= 6 and abs(y) <= 6
                                         for x, y in T):
                    seen.add(T)
                    new.append(T)
        frontier = new
        reached = sum(1 for S in members_all if S in seen)
        print(f"step {step}: orbit inside box 6 has {len(seen)} polygons, "
              f"{reached}/18 collision members reached")
    print("count profiles of collision members:",
          Counter(tuple(sorted(count_profile(S).items()))
                  for S in members_all))

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
