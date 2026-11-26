"""Reproduce numerical checks for the sharp ordered-simplex distance bounds."""
from itertools import product
from math import inf, isclose


def length(displacement, increasing_count, p):
    residual = sum(displacement[:increasing_count]) - sum(displacement[increasing_count:])
    magnitudes = (*displacement, abs(residual))
    if p == inf:
        return max(magnitudes)
    return sum(value**p for value in magnitudes)**(1 / p)


def best_bound(m, n, p):
    if p == inf:
        return max(min(m, n + 1), min(n, m + 1))

    def branch(increasing, decreasing):
        balance = increasing**(1 - p)
        return (1 + balance) / (balance + (decreasing + 1)**(1 - p))

    return max(branch(m, n), branch(n, m))**(1 / p)


def grid_maximum(m, n, p, limit):
    best = 0
    count = 0
    for end in product(range(limit + 1), repeat=m + n):
        denominator = length(end, m, p)
        if denominator == 0:
            continue
        for middle in product(*(range(coordinate + 1) for coordinate in end)):
            best = max(best, length(middle, m, p) / denominator)
            count += 1
    return best, count


def witnesses(m, n):
    # Integer multiples of the two rational equalizing constructions.
    return [
        ((n + 1,) * m + (0,) * n, (n + 1,) * m + (m,) * n),
        ((0,) * m + (m + 1,) * n, (n,) * m + (m + 1,) * n),
    ]


def main():
    A, B, C = (20, 20, 30, 30), (30, 30, 30, 10), (30, 30, 20, 20)
    assert all(sum(profile) == 100 and min(profile) > 0 for profile in (A, B, C))
    assert A[0] <= B[0] <= C[0] and A[1] <= B[1] <= C[1] and A[2] >= B[2] >= C[2]
    gaps = [tuple(abs(a - z) for a, z in zip(A, profile)) for profile in (B, C)]
    assert [max(gap) for gap in gaps] == [20, 10]
    assert [sum(v*v for v in gap) for gap in gaps] == [600, 400]

    for p in (1, 1.25, 1.5, 2, 3, 5, inf):
        extremum, pairs = grid_maximum(2, 1, p, 6)
        target = best_bound(2, 1, p)
        assert pairs == 21951 and isclose(extremum, target, rel_tol=1e-12)
        print(f"p={p:<4}  grid={extremum:.12f}  theorem={target:.12f}  pairs={pairs}")
        for m, n in product(range(1, 7), repeat=2):
            ratios = [length(x, m, p) / length(y, m, p) for x, y in witnesses(m, n)]
            assert isclose(max(ratios), best_bound(m, n, p), rel_tol=1e-12)
        for m, n in ((1, 1), (1, 2), (2, 2), (3, 1), (2, 3)):
            observed, _ = grid_maximum(m, n, p, 2)
            assert observed <= best_bound(m, n, p) + 1e-12
    print("Verified the interior example, all grid bounds and both extremal families.")


if __name__ == "__main__":
    main()
