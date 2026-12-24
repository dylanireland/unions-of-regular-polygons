"""Checks for the paper "Perimeter and area of unions of regular polygons: two conjectures of Kiss and Vidnyanszky".

All numbers are decimal numbers with 50 digits. The program builds the polygons from the definitions, walks once around the
boundary of their union, and adds up its length and its area. No formula of the paper is used for that. Then it compares:

1. Theorem 1.3: all shifted (k,n)-setups with coprime k and n, 3 <= n <= 8 and 2 <= k <= 13.
2. Proposition 3.1: polygons with a common center, random rotations and random small translations.
3. Theorem 1.4 and Remark 5.3: the signs of the quadratic form, and unions that have a larger ratio than one polygon.
4. Table 1: the examples with floor(n/2) + 2 polygons.

Python 3, no packages, less than a minute. The last line is CONFIRMED, or the program stops with an error.
"""
import random
from decimal import Decimal, getcontext
from math import gcd

getcontext().prec = 50
TINY = Decimal(10) ** -44
ZERO, ONE = Decimal(0), Decimal(1)


# ----- numbers and points -----

def arctan_of_inverse(m):
    power = total = ONE / m
    k = 1
    while abs(power) > Decimal(10) ** -55:
        power = -power / (m * m)
        k += 2
        total += power / k
    return total


PI = 4 * (4 * arctan_of_inverse(5) - arctan_of_inverse(239))


def sin(x):
    x = x % (2 * PI)
    if x > PI:
        x -= 2 * PI
    term = total = x
    k = 1
    while abs(term) > Decimal(10) ** -55:
        term = -term * x * x / ((k + 1) * (k + 2))
        total += term
        k += 2
    return total


def cos(x):
    return sin(x + PI / 2)


def tan(x):
    return sin(x) / cos(x)


def polar(length, angle):
    return (length * cos(angle), length * sin(angle))


def plus(p, q):
    return (p[0] + q[0], p[1] + q[1])


def minus(p, q):
    return (p[0] - q[0], p[1] - q[1])


def cross(p, q):
    return p[0] * q[1] - p[1] * q[0]


# ----- polygons and unions -----

def regular_polygon(n, rotation):
    """Corners of the regular n-gon with side 1 and center 0 that has a corner in the direction of the given angle."""
    radius = 1 / (2 * sin(PI / n))
    corners = [polar(radius, rotation + 2 * PI * a / n) for a in range(n)]
    side = minus(corners[1], corners[0])
    assert abs(side[0] ** 2 + side[1] ** 2 - 1) < TINY
    return corners


def moved(polygon, vector):
    return [plus(corner, vector) for corner in polygon]


def boundary(polygons):
    """Walks counterclockwise around the union of convex polygons that contain a common inner point.

    Returns the corners of the boundary and, for the edge that starts at each corner, the number of its polygon."""
    i, a = max(((i, a) for i, p in enumerate(polygons) for a in range(len(p))), key=lambda s: polygons[s[0]][s[1]][0])
    start = (i, a)
    point = polygons[i][a]
    corners, owners = [], []
    while True:
        goal = polygons[i][(a + 1) % len(polygons[i])]
        step = minus(goal, point)
        first = None                       # the first place on the way where we would enter another polygon
        for j, other in enumerate(polygons):
            if j == i:
                continue
            for b, begin in enumerate(other):
                side = minus(other[(b + 1) % len(other)], begin)
                det = cross(step, side)
                if det < 0:                # this side of the other polygon leads out of our polygon, so we enter there
                    way = cross(minus(begin, point), side) / det
                    if ZERO < way < ONE and ZERO <= cross(minus(begin, point), step) / det <= ONE:
                        if first is None or way < first[0]:
                            first = (way, j, b)
        corners.append(point)
        owners.append(i)
        if first is None:
            a = (a + 1) % len(polygons[i])
            point = goal
            if (i, a) == start:
                return corners, owners
        else:
            point = plus(point, (first[0] * step[0], first[0] * step[1]))
            i, a = first[1], first[2]
        assert len(corners) < 10000


def measure(polygons):
    """Perimeter and area of the union, and the polygons met on the way around it."""
    corners, owners = boundary(polygons)
    pairs = list(zip(corners, corners[1:] + corners[:1]))
    perimeter = sum(((q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2).sqrt() for p, q in pairs)
    return perimeter, sum(cross(p, q) for p, q in pairs) / 2, owners


def same_round_trip(a, b):
    return len(a) == len(b) and any(a[s:] + a[:s] == b for s in range(len(a)))


# ----- the statements of the paper -----

def form(n, gaps, vectors):
    """Q(t) of Proposition 3.1. gaps[j] is the angle from a corner of polygon j to the next corner, of polygon j + 1."""
    k, turn, total = len(gaps), 2 * PI / n, ZERO
    for j in range(k):
        phi = turn - gaps[j]
        (x, y), (u, v) = vectors[j], vectors[(j + 1) % k]
        real = (x * u + y * v) * cos(phi) - (x * v - y * u) * sin(phi)      # Re(conj(t_j) t_{j+1} e^{i phi})
        total += ((x * x + y * y + u * u + v * v) * cos(phi) - 2 * real) / sin(phi)
    return n * total / 4


def negative_directions(n, gaps):
    """Number of negative eigenvalues of Q as a real form in 2k variables, by elimination (law of inertia)."""
    k = len(gaps)
    units = [[(ONE if m == 2 * j else ZERO, ONE if m == 2 * j + 1 else ZERO) for j in range(k)] for m in range(2 * k)]
    value = [form(n, gaps, u) for u in units]
    matrix = [[(form(n, gaps, [plus(p, q) for p, q in zip(u, v)]) - value[a] - value[b]) / 2 for b, v in enumerate(units)]
              for a, u in enumerate(units)]
    negative, left = 0, list(range(2 * k))
    while left:
        p = max(left, key=lambda m: abs(matrix[m][m]))
        if abs(matrix[p][p]) < Decimal(10) ** -30:
            assert all(abs(matrix[a][b]) < Decimal(10) ** -30 for a in left for b in left)
            break
        left.remove(p)
        negative += matrix[p][p] < 0
        for a in left:
            factor = matrix[a][p] / matrix[p][p]
            for b in left:
                matrix[a][b] -= factor * matrix[p][b]
    return negative


def shifted_setups():
    count = larger_count = 0
    for n in range(3, 9):
        one = 4 * tan(PI / n)
        for k in range(2, 14):
            if gcd(k, n) > 1:
                continue
            corners = regular_polygon(k * n, ZERO)
            scale = sin(PI / (k * n)) / sin(PI / n)                 # now the n-gons get the side 1
            corners = [(scale * x, scale * y) for x, y in corners]
            basic = [corners[i::k] for i in range(k)]               # k regular n-gons, together a regular kn-gon
            marked = {(n * m) % (k * n) % k: corners[(n * m) % (k * n)] for m in range(k)}
            assert len(marked) == k                                 # the regular k-gon takes one corner from each n-gon
            epsilon = Decimal(10) ** -9
            shifted = [moved(p, (epsilon * marked[i][0], epsilon * marked[i][1])) for i, p in enumerate(basic)]
            perimeter, area, trip = measure(basic)
            assert abs(perimeter / area - one) < TINY
            new_perimeter, new_area, new_trip = measure(shifted)
            assert same_round_trip(trip, new_trip)
            assert abs(new_perimeter - perimeter) < TINY
            assert (new_perimeter / new_area > one) == (k % n == 1)
            f = 2 * PI * (k - 1) / (k * n)
            w = next(w for w in range(1, k) if n * w % k == 1)
            square = (epsilon / (2 * sin(PI / n))) ** 2
            change = n * k * square * sin(PI * w / k) * sin(f + PI * w / k) / sin(f)
            assert abs(new_area - area - change) < TINY
            if k % n == 1:
                assert abs(change + n * k * square * tan(f / 2) / 2) < TINY
                larger_count += 1
            count += 1
    print("Theorem 1.3: %d shifted setups, the ratio is larger than that of one polygon for %d, always k = 1 mod n"
          % (count, larger_count))


def random_star(rnd, n, k):
    """k regular n-gons with center 0 and random rotations: the gaps between neighboring corners, and the polygons."""
    weights = [rnd.randint(30, 100) for _ in range(k)]
    gaps = [2 * PI * w / (n * sum(weights)) for w in weights]
    rotations = [sum(gaps[:j], ZERO) for j in range(k)]
    return gaps, [regular_polygon(n, b) for b in rotations]


def formula():
    rnd = random.Random(20261224)
    count = 0
    for n in range(3, 9):
        for k in range(2, 8):
            gaps, star = random_star(rnd, n, k)
            perimeter, area, trip = measure(star)
            assert abs(perimeter / area - 4 * tan(PI / n)) < TINY
            size = Decimal(10) ** -9
            vectors = [(size * rnd.randint(-999, 999) / 999, size * rnd.randint(-999, 999) / 999) for _ in range(k)]
            new_perimeter, new_area, new_trip = measure([moved(p, t) for p, t in zip(star, vectors)])
            assert same_round_trip(trip, new_trip)
            assert abs(new_perimeter - perimeter) < TINY
            assert abs(new_area - area - form(n, gaps, vectors)) < TINY
            count += 1
    print("Proposition 3.1: %d stars with random rotations and translations" % count)


def signs():
    rnd = random.Random(4)
    count = found = 0
    for n in range(3, 11):
        for k in range(2, 10):
            gaps, star = random_star(rnd, n, k)
            expected = 2 * (-(-2 * (k - 1) // n) - 1)               # 2 (ceiling(2 (k - 1) / n) - 1)
            assert negative_directions(n, gaps) == expected
            assert (expected > 0) == (k >= n // 2 + 2)
            count += 1
            if k == n // 2 + 2:
                length, theta, vectors = 2 * PI * (k - 1) / n, ZERO, []
                for q in gaps:
                    vectors.append(polar(Decimal(10) ** -9, -2 * PI * theta / length))
                    theta += 2 * PI / n - q
                perimeter, area, _ = measure([moved(p, t) for p, t in zip(star, vectors)])
                assert perimeter / area > 4 * tan(PI / n) + Decimal(10) ** -25
                found += 1
    print("Theorem 1.4: signs of the form for %d stars, larger ratio for %d stars with floor(n/2) + 2 polygons" % (count, found))


TABLE = {3: ("0.042", "6.97796"), 4: ("0.048", "4.03281"), 5: ("0.041", "2.91268"), 6: ("0.039", "2.31525"),
         7: ("0.034", "1.92786"), 8: ("0.033", "1.65863")}


def table():
    print("Table 1:  n  k  one polygon  distance     union")
    for n, (distance, printed) in TABLE.items():
        k = n // 2 + 2
        star = [regular_polygon(n, 2 * PI * i / (k * n)) for i in range(k)]
        _, _, trip = measure(star)
        example = [moved(p, polar(Decimal(distance), -2 * PI * i / k)) for i, p in enumerate(star)]
        perimeter, area, new_trip = measure(example)
        ratio, one = perimeter / area, 4 * tan(PI / n)
        print("        %3d %2d   %.7f     %s  %.7f%s" % (n, k, one, distance, ratio, "" if same_round_trip(trip, new_trip) else "  other pattern"))
        assert ratio > one
        assert abs(ratio - Decimal(printed)) <= Decimal(10) ** -(len(printed.split(".")[1])) / 2, printed


if __name__ == "__main__":
    shifted_setups()
    formula()
    signs()
    table()
    print("CONFIRMED")
