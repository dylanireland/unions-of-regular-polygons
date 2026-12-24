"""Second program for the paper "Perimeter and area of unions of regular polygons: two conjectures of Kiss and Vidnyanszky".

It shares no code with verify.py and works in another way, with ordinary floating point numbers: from every side of every polygon
it takes away the parts inside the other polygons. The lengths of what is left add up to the perimeter of the union, and the
lengths times the distances from the origin add up to twice its area. This works for all unions, also for those with holes.

1. Theorem 1.3 and Proposition 4.1: shifted (k,n)-setups with coprime k and n, 3 <= n <= 10 and 2 <= k <= 25.
2. Theorem 1.4: the second differences of the area for polygons with a common center and random rotations, and the number of
   negative eigenvalues.
3. Lemma 5.1: the inequality for integrals, for random functions.
4. Lemma 7.1 and Theorem 1.5: random pairs of polygons, and random unions without points inside three polygons (end of Section 7).
5. Table 1, and the unions in examples.json.

Python 3, no packages, less than a minute. The last line is CONFIRMED, or the program stops with an error.
"""
import json
import math
import os
import random

PI = math.pi


def lines(n, x, y, angle):
    """The n-gon with side 1, the center (x, y) and a corner in the direction angle, as a list of (normal, distance)."""
    inradius = 0.5 / math.tan(PI / n)
    result = []
    for s in range(n):
        d = angle + (2 * s + 1) * PI / n
        c, e = math.cos(d), math.sin(d)
        result.append((c, e, inradius + c * x + e * y))
    return result


def exposed(polygons):
    """For every side of every polygon the total length that is not covered by other polygons: a list of (length, distance)."""
    result = []
    for i, polygon in enumerate(polygons):
        n = len(polygon)
        for s in range(n):
            c, e, h = polygon[s]
            before, after = polygon[s - 1], polygon[(s + 1) % n]
            # the side is the set of points h (c, e) + z (-e, c) with low <= z <= high
            ends = []
            for a, b, g in (before, after):
                ends.append((g - h * (a * c + b * e)) / (b * c - a * e))
            low, high = min(ends), max(ends)
            covered = []
            for j, other in enumerate(polygons):
                if j == i:
                    continue
                left, right = low, high
                for a, b, g in other:
                    room, slope = g - h * (a * c + b * e), b * c - a * e
                    if abs(slope) < 1e-13:
                        if room < 0:
                            left, right = 1.0, 0.0
                    elif slope > 0:
                        right = min(right, room / slope)
                    else:
                        left = max(left, room / slope)
                    if left >= right:
                        break
                if left < right:
                    covered.append((left, right))
            covered.sort()
            free, place = 0.0, low
            for left, right in covered:
                if left > place:
                    free += left - place
                place = max(place, right)
            free += max(0.0, high - place)
            result.append((free, h))
    return result


def perimeter_and_area(polygons):
    parts = exposed(polygons)
    return math.fsum(p[0] for p in parts), math.fsum(p[0] * p[1] for p in parts) / 2


def one(n):
    return 4 * math.tan(PI / n)


def setups():
    tested = 0
    for n in range(3, 11):
        for k in range(2, 26):
            if math.gcd(k, n) > 1:
                continue
            # the polygon with the marked corner in the direction 2 pi m / k, for m = 0, ..., k - 1
            distance = 0.1 / k ** 2
            directions = [2 * PI * m / k for m in range(k)]
            p, a = perimeter_and_area([lines(n, 0.0, 0.0, d) for d in directions])
            q, b = perimeter_and_area([lines(n, distance * math.cos(d), distance * math.sin(d), d) for d in directions])
            assert abs(p / a - one(n)) < 1e-11
            assert abs(q - p) < 1e-11
            assert (q / b > one(n)) == (k % n == 1), (n, k)
            f = 2 * PI * (k - 1) / (k * n)
            if k % n == 1:
                change = -0.5 * k * n * math.tan(f / 2)
            else:
                w = pow(n, -1, k)
                change = k * n * math.sin(PI * w / k) * math.sin(f + PI * w / k) / math.sin(f)
                assert change > 0
            assert abs((b - a) / distance ** 2 - change) < 1e-4 * abs(change), (n, k)
            tested += 1
    print("Theorem 1.3 and Proposition 4.1: %d shifted setups" % tested)


def eigenvalues(matrix):
    """Eigenvalues of a real symmetric matrix by Jacobi rotations."""
    m = [row[:] for row in matrix]
    size = len(m)
    for _ in range(60):
        if sum(m[i][j] ** 2 for i in range(size) for j in range(i)) < 1e-24:
            break
        for p in range(size):
            for q in range(p + 1, size):
                if abs(m[p][q]) < 1e-300:
                    continue
                theta = 0.5 * math.atan2(2 * m[p][q], m[q][q] - m[p][p])
                c, s = math.cos(theta), math.sin(theta)
                for i in range(size):
                    m[i][p], m[i][q] = c * m[i][p] - s * m[i][q], s * m[i][p] + c * m[i][q]
                for i in range(size):
                    m[p][i], m[q][i] = c * m[p][i] - s * m[q][i], s * m[p][i] + c * m[q][i]
    return sorted(m[i][i] for i in range(size))


def stars():
    rnd = random.Random(11)
    tested = 0
    for n in range(3, 9):
        for k in range(2, 7):
            for _ in range(2):
                weights = [rnd.uniform(0.6, 1.4) for _ in range(k)]
                total = sum(weights)
                angles = [2 * PI / n * sum(weights[:j]) / total for j in range(k)]
                h = 2e-4

                def area(shift):
                    polygons = [lines(n, shift.get(2 * j, 0.0), shift.get(2 * j + 1, 0.0), angles[j]) for j in range(k)]
                    return perimeter_and_area(polygons)[1]
                start = area({})
                single = [area({a: h}) for a in range(2 * k)]
                matrix = [[0.0] * (2 * k) for _ in range(2 * k)]
                for a in range(2 * k):
                    matrix[a][a] = 2 * (single[a] - start) / h ** 2
                    for b in range(a):
                        matrix[a][b] = matrix[b][a] = (area({a: h, b: h}) - single[a] - single[b] + start) / h ** 2
                values = eigenvalues(matrix)
                negative = sum(v < -1e-4 for v in values)
                assert negative == 2 * (math.ceil(2 * (k - 1) / n) - 1), (n, k, values)
                assert (negative == 0) == (k <= n // 2 + 1)
                tested += 1
    print("Theorem 1.4: second differences of the area for %d stars" % tested)


def integrals():
    rnd = random.Random(12)
    for _ in range(300):
        phi = rnd.uniform(0.05, PI - 0.05)
        a, b = complex(rnd.gauss(0, 1), rnd.gauss(0, 1)), complex(rnd.gauss(0, 1), rnd.gauss(0, 1))
        waves = [complex(rnd.gauss(0, 1), rnd.gauss(0, 1)) * rnd.choice([0, 0.1, 1]) for _ in range(4)]
        steps, total = 400, 0.0
        for i in range(steps + 1):
            x = phi * i / steps
            u = (a * math.sin(phi - x) + b * math.sin(x)) / math.sin(phi)
            v = (-a * math.cos(phi - x) + b * math.cos(x)) / math.sin(phi)
            for m, w in enumerate(waves, 1):
                u += w * math.sin(m * PI * x / phi)
                v += w * m * PI / phi * math.cos(m * PI * x / phi)
            total += (abs(v) ** 2 - abs(u) ** 2) * (1 if i in (0, steps) else 4 if i % 2 else 2)
        total *= phi / steps / 3
        bound = (abs(a) ** 2 + abs(b) ** 2) / math.tan(phi) - 2 * (a.conjugate() * b).real / math.sin(phi)
        size = 1 + abs(total) + abs(bound)
        assert total > bound - 1e-6 * size
        if not any(waves):
            assert abs(total - bound) < 1e-6 * size
    print("Lemma 5.1: 300 random functions")


def common_part(polygons):
    """Corners of the intersection of polygons that are given by lines, or an empty list."""
    corners = [(-9.0, -9.0), (9.0, -9.0), (9.0, 9.0), (-9.0, 9.0)]
    for polygon in polygons:
        for a, b, g in polygon:
            new = []
            for (x, y), (u, v) in zip(corners, corners[1:] + corners[:1]):
                s, t = a * x + b * y - g, a * u + b * v - g
                if s <= 0:
                    new.append((x, y))
                if s * t < 0:
                    new.append((x + (u - x) * s / (s - t), y + (v - y) * s / (s - t)))
            corners = new
            if not corners:
                return []
    return corners


def pairs_and_double_covers():
    rnd = random.Random(13)
    pairs = 0
    for _ in range(6000):
        n = rnd.randint(3, 9)
        size = rnd.choice([0.02, 0.2, 1.0])
        two = [lines(n, 0.0, 0.0, 0.0), lines(n, rnd.gauss(0, size), rnd.gauss(0, size), rnd.uniform(0, 2 * PI / n))]
        p, a = perimeter_and_area(two)
        assert p / a <= one(n) * (1 + 1e-10)
        corners = common_part(two)
        if len(corners) > 2:
            ring = list(zip(corners, corners[1:] + corners[:1]))
            around = sum(math.hypot(u - x, v - y) for (x, y), (u, v) in ring)
            inside = sum(x * v - y * u for (x, y), (u, v) in ring) / 2
            assert around >= one(n) * inside * (1 - 1e-10)
            pairs += 1
    unions = 0
    while unions < 400:
        n, q = rnd.randint(3, 7), rnd.randint(3, 6)
        width = 0.5 / math.tan(PI / n) * rnd.uniform(1.5, 3.0) * math.sqrt(q)
        many = [lines(n, rnd.uniform(0, width), rnd.uniform(0, width), rnd.uniform(0, 2 * PI)) for _ in range(q)]
        if any(common_part([many[i], many[j], many[m]]) for i in range(q) for j in range(i) for m in range(j)):
            continue
        p, a = perimeter_and_area(many)
        assert p / a <= one(n) * (1 + 1e-10)
        unions += 1
    print("Lemma 7.1 and Theorem 1.5: %d pairs of overlapping polygons, %d unions without triple points" % (pairs, unions))


def examples():
    table = [(3, 0.042, 6.97796), (4, 0.048, 4.03281), (5, 0.041, 2.91268), (6, 0.039, 2.31525), (7, 0.034, 1.92786),
             (8, 0.033, 1.65863)]
    for n, d, printed in table:
        k = n // 2 + 2
        union = [lines(n, d * math.cos(2 * PI * j / k), -d * math.sin(2 * PI * j / k), 2 * PI * j / (k * n)) for j in range(k)]
        p, a = perimeter_and_area(union)
        assert abs(p / a - printed) < 5.1e-6 and printed > one(n)
    print("Table 1: all %d unions" % len(table))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples.json"), encoding="ascii") as file:
        for item in json.load(file):
            n, ratio = item["n"], item["ratio"]
            p, a = perimeter_and_area([lines(n, *polygon) for polygon in item["polygons"]])
            assert abs(p / a - ratio) < 1e-6 and ratio > one(n)
            print("examples.json: %d polygons, n = %d, ratio %.6f, one polygon has %.6f" % (len(item["polygons"]), n, p / a, one(n)))


if __name__ == "__main__":
    setups()
    stars()
    integrals()
    pairs_and_double_covers()
    examples()
    print("CONFIRMED")
