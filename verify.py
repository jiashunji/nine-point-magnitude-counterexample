"""Exact verification for Nine Points with Nonmonotone Magnitude.

Run python verify.py with Python 3.10 or later. No dependencies are needed.
Polynomial coefficients are stored in increasing order of degree.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, log1p


def distance(i, j):
    """Vertices 0,...,6 are cube vertices. Vertices 7 and 8 replace 111."""
    if i == j:
        return 0
    if min(i, j) >= 7:
        return 4
    if max(i, j) < 7:
        return 2 * (i ^ j).bit_count()
    return 1 + 2 * (7 ^ min(i, j)).bit_count()


IDS = range(9)
D = [[distance(i, j) for j in IDS] for i in IDS]
Q = F(49, 50)


def verify_metric():
    # Weighted squared Euclidean distances certify negative type:
    # c^T D c = -2 ||sum_i c_i p_i||^2 for sum_i c_i = 0.
    points = [tuple((i >> k) & 1 for k in range(3)) + (0,) for i in range(7)]
    points += [(1, 1, 1, 1), (1, 1, 1, -1)]
    weights = (2, 2, 2, 1)
    for i in IDS:
        for j in IDS:
            assert D[i][j] == D[j][i] and (D[i][j] == 0) == (i == j)
            assert D[i][j] == sum(
                a * (u - v) ** 2 for a, u, v in zip(weights, points[i], points[j])
            )
    slacks = [D[i][j] + D[i][k] - D[j][k]
              for i in IDS for j, k in combinations(IDS, 2) if i not in (j, k)]
    assert len(slacks) == 252 and min(slacks) >= 0


def derivative_terms(s):
    """For d + eta off the diagonal, q^eta = s and M'(t) = A + eta C."""
    Z = [[F(1) if i == j else s * Q ** D[i][j] for j in IDS] for i in IDS]
    # Gauss-Jordan elimination on [Z | 1].
    R = [row + [F(1)] for row in Z]
    for i in IDS:
        pivot = R[i][i]
        assert pivot > 0
        R[i] = [a / pivot for a in R[i]]
        for j in IDS:
            if j != i:
                c = R[j][i]
                R[j] = [a - c * b for a, b in zip(R[j], R[i])]
    w = [row[-1] for row in R]
    assert all(sum(Z[i][j] * w[j] for j in IDS) == 1 for i in IDS)
    A = sum(w[i] * D[i][j] * Z[i][j] * w[j] for i in IDS for j in IDS)
    C = sum(w[i] * Z[i][j] * w[j] for i in IDS for j in IDS if i != j)
    return A, C


def determinant(rows):
    """Integer determinant polynomial. An entry d denotes q^d, None denotes 0."""
    # For each row prefix, accumulate terms by the set of used columns.
    table = {0: [1]}
    for row in rows:
        updated = {}
        for mask, poly in table.items():
            for j, d in enumerate(row):
                if d is None or mask & (1 << j):
                    continue
                # Appending column j adds one inversion per earlier column > j.
                sign = (-1) ** (mask >> (j + 1)).bit_count()
                target = updated.setdefault(mask | (1 << j), [])
                target.extend([0] * (len(poly) + d - len(target)))
                for k, a in enumerate(poly):
                    if a:
                        target[k + d] += sign * a
        table = updated
    return table[(1 << len(rows)) - 1]


def polynomials(subset):
    """M = N/B, M'(t) = V/B^2, W(x) = (1+x)^m V(1/(1+x))."""
    rows = [[D[i][j] for j in subset] for i in subset]
    B = determinant(rows)
    bordered = [row + [0] for row in rows] + [[0] * len(rows) + [None]]
    N = [-a for a in determinant(bordered)]
    V = [0] * (len(N) + len(B) - 1)
    for i, a in enumerate(N):
        for j, b in enumerate(B):
            V[i + j] += (j - i) * a * b
    while len(V) > 1 and V[-1] == 0:
        V.pop()
    m = len(V) - 1
    W = [sum(V[i] * comb(m - i, k) for i in range(m - k + 1))
         for k in range(m + 1)]
    return B, N, V, W


def evaluate(poly, q):
    result = 0
    for c in reversed(poly):
        result = result * q + c
    return result


def at_one(poly):
    """Expand in powers of 1-q = t + O(t^2)."""
    return [(-1) ** k * sum(poly[i] * comb(i, k) for i in range(k, len(poly)))
            for k in range(len(poly))]


def magnitude_terms(x):
    """Four increasing terms giving M = base - loss + numerator/denominator."""
    q = 1 / (1 + x)
    v = (1 - q**2)**3
    delta = (1 - q**4)**3
    base = 8 / (1 + q**2)**3
    loss = ((1 - q**2) / (1 + q**2))**3
    return base, loss, (x + v)**2, delta + (1 / q - q)**2 / 2


def verify_full(value):
    B, N, V, W = polynomials(IDS)
    b, n = at_one(B), at_one(N)
    k = next(i for i, c in enumerate(b) if c)
    assert not any(n[:k])
    assert F(n[k], b[k]) == F(3, 2)
    assert F(n[k + 1] * b[k] - n[k] * b[k + 1], b[k] ** 2) == F(-25, 2)
    assert evaluate(V, Q) / evaluate(B, Q) ** 2 == value
    assert evaluate(V, F(97, 100)) > 0
    # W(x)/x^25 has the form -a/x - b + sum(c_k x^k), with a,b,c_k > 0.
    # It increases strictly from -infinity to +infinity on x > 0.
    assert len(W) == 103 and not any(W[:24]) and not any(W[101:])
    assert W[24:26] == [-219902325555200, -2968681394995200]
    assert min(W[26:101]) > 0

    # Enclose the minimum in the plot. Here x = exp(t) - 1.
    left, right = F(2923498, 10**8), F(2923499, 10**8)
    assert evaluate(W, left) < 0 < evaluate(W, right)
    # As x increases, q decreases. All four positive terms above increase.
    # Bound the minimum value by combining the appropriate endpoints.
    p1, s1, n1, d1 = magnitude_terms(left)
    p2, s2, n2, d2 = magnitude_terms(right)
    lower, upper = p1 - s2 + n1 / d2, p2 - s1 + n2 / d1
    assert F(13819785, 10**7) < lower < upper < F(13819795, 10**7)
    return left, right


def verify_subsets():
    counts = []
    for size in range(2, 9):
        count = 0
        for subset in combinations(IDS, size):
            _, _, _, W = polynomials(subset)
            assert min(W) >= 0 and max(W) > 0, subset
            count += 1
        assert count == comb(9, size)
        counts.append(count)
    assert sum(counts) == 501
    return counts


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required. Run Python without -O.")
    verify_metric()
    value, _ = derivative_terms(F(1))
    assert F(-154641, 100000) < value < F(-154640, 100000)
    # Adding eta = log(200000/199999)/log(50/49) to off-diagonal entries
    # subtracts eta ||c||^2 from the quadratic form on zero-sum vectors.
    A, C = derivative_terms(F(199999, 200000))
    assert F(-48030, 100000) < A < F(-48029, 100000) and -1556 < C < -1555
    left, right = verify_full(value)
    counts = verify_subsets()
    print("PASS: negative type and 252 triangle inequalities")
    print("M(0+) = 3/2, M'(0+) = -25/2")
    print("-1.54641 < M'(log(50/49)) < -1.54640")
    print("Unique minimum at t* with", left, "< exp(t*) - 1 <", right)
    # Only the human-readable approximation uses floating-point arithmetic.
    print(f"t* is approximately {log1p((left + right) / 2):.6f}")
    print("1.3819785 < M(t*) < 1.3819795")
    print("Strict negative type perturbation: A < 0 and C < 0")
    print("Counts for subset sizes 2 through 8:", *counts)
    print("501 proper subsets of sizes 2 through 8 have positive derivative")


if __name__ == "__main__":
    main()
