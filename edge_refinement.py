"""Outward-rounded exclusion certificate for the six-dimensional minimax problem.

All intervals use integers in units of 10^-12. The four box coordinates are
the qubit Bloch length r, total qutrit coherence B, omitted-basis kernel
weight w=1-q, and conditional nonzero eigenvalue mean mu. For w=0 any mu
in the eigenvalue interval represents the same state. See the notebook for
the Fourier edge inequality and the row and column bounds used below.

Run with Python 3.8 or later. A successful return excludes every box.
"""

from itertools import product
from math import isqrt


SCALE = 10**12
TARGET = 49 * SCALE // 1000  # 0.049
BOX_COORDINATES = ("r", "B", "w", "mu")


def mul_lo(x, y):
    return x * y // SCALE


def mul_hi(x, y):
    return -((-x * y) // SCALE)


def div_hi(x, y):
    if y <= 0:
        raise ArithmeticError("A positive denominator is required")
    return -((-x * SCALE) // y)


def sqrt_lo(x):
    # Applied to lower bounds on quantities already known to be nonnegative.
    return isqrt(max(0, x) * SCALE)


def sqrt_hi(x):
    if x < 0:
        raise ArithmeticError("Negative upper bound for a square root")
    return isqrt(x * SCALE) + 1


def column_deficit(remainder, target):
    return mul_lo(4 * target, sqrt_lo(remainder)) - 2 * remainder


def rounded_edge_patterns(target_sq):
    # In the basis (1, exp(i*pi/3)), the squared norm is x*x + x*y + y*y.
    roots = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    squared_triples = set()
    for phases in product(range(6), repeat=3):
        triple = []
        for frequency in range(3):
            terms = [roots[(phase + 2*j*frequency) % 6] for j, phase in enumerate(phases)]
            x, y = map(sum, zip(*terms))
            triple.append(x*x + x*y + y*y)
        squared_triples.add(tuple(triple))

    return [tuple((sqrt_lo(12*target_sq*m)//3, (sqrt_hi(12*target_sq*m)+2)//3)
                  for m in triple) for triple in sorted(squared_triples)]


def spectral_edge_cap(previous, heavy_lo, n0, r0, r1, w1, mu1, c1, h1):
    # Bound |G_he|^2 using (G^2-lambda_- G)_he and its spectral expansion.
    lambda_lo = (SCALE - r1) // 2
    lambda_hi = (SCALE + r1 + 1) // 2
    gap = heavy_lo + n0 - (SCALE-r0+1)//2
    if gap <= 0:
        return previous
    excited = mul_hi(mul_hi(r1, w1), max(0, mu1-lambda_lo))
    numerator = sqrt_hi(mul_hi(c1, h1)) + mul_hi(lambda_hi, sqrt_hi(excited))
    amplitude = div_hi(numerator, gap)
    return min(previous, mul_hi(amplitude, amplitude))


def verify(log_row=None):
    """Return the number of visited boxes, optionally emitting one row per visit."""
    unit = SCALE
    target = TARGET
    if target**2 % unit != 0:
        raise ArithmeticError("The column-deficit modulus must be exact")
    target_sq = target**2 // unit
    marks = [(mul_lo(target, sqrt_lo(m * unit)), mul_hi(target, sqrt_hi(m * unit)))
             for m in (12, 44, 76, 108)]
    if 22 * 18 * target_sq >= unit:
        raise ArithmeticError("The initial spectral bounds require a smaller target")

    initial = ((0, marks[-1][1]), (0, 12 * target_sq),
               (0, unit // 2), ((unit-marks[-1][1])//2, (unit+marks[-1][1]+1)//2))
    patterns = rounded_edge_patterns(target_sq)
    stack = [(initial, None, 0)]
    visited = 0

    def record(outcome, rule=None, split_axis=None, split_at=None):
        if log_row is not None:
            bounds = tuple(endpoint for interval in original for endpoint in interval)
            log_row((visited, parent, depth, *bounds, outcome, rule, split_axis, split_at))

    while stack:
        original, parent, depth = stack.pop()
        (r0, r1), (b0, b1), (w0, w1), (mu0, mu1) = original
        visited += 1
        lambda_lo = (unit - r1) // 2
        lambda_hi = (unit + r1 + 1) // 2
        mu0, mu1 = max(mu0, lambda_lo), min(mu1, lambda_hi)
        if mu0 > mu1:
            record("excluded", "eigenvalue_range")
            continue

        # B <= 12t^2 - (r^2-12t^2)_+ g(min(6,r/t)).
        norm_ratio = min(6 * unit, div_hi(r1, target))
        slope = (10 * unit - norm_ratio) * unit // (4 * (norm_ratio + 2 * unit))
        b1 = min(b1, 12 * target_sq - mul_lo(max(0, mul_lo(r0, r0)-12*target_sq), slope))
        # Tight row/column marginal tradeoff, packing the excess squared spin.
        excess = max(0,mul_lo(r0,r0)-12*target_sq)
        cap = 0
        for _ in range(3):
            take = min(32*target_sq,excess)
            excess -= take
            rem = 3*target - sqrt_lo(4*target_sq+take)//2
            cap += mul_hi(rem,rem)
        b1 = min(b1,cap)
        if b0 > b1:
            record("excluded", "marginal_coherence_cap")
            continue

        dist = min(max(0, r0-mark1, mark0-r1) for mark0, mark1 in marks)
        clipped = min(dist, 2 * target)
        deficit = max(mul_lo(target, dist),
                      mul_lo(2*target, clipped) - (mul_hi(clipped, clipped)+1)//2)
        f_hi = 18 * target_sq - deficit
        period = 4 * target_sq
        if b0 // period == b1 // period:
            gap = min(column_deficit(b0 % period, target),
                      column_deficit(b1 % period, target))
            f_hi = min(f_hi, 18*target_sq - gap)
        correlation_hi = f_hi - mul_lo(r0, r0)//6 - b0
        if correlation_hi < 0:
            record("excluded", "correlation_budget")
            continue

        # B >= (1-w) w mu^2; w lies on the branch below 1/2.
        ratio = div_hi(b1, mul_lo(mu0, mu0))
        if 4 * ratio < unit:
            w1 = min(w1, (unit - sqrt_lo(unit - 4*ratio) + 1)//2)
        if w0 > w1:
            record("excluded", "kernel_weight_range")
            continue
        weight_product = mul_lo(w0, unit-w0)
        if weight_product > 0:
            mu1 = min(mu1, sqrt_hi(div_hi(b1, weight_product)))
        if mu0 > mu1:
            record("excluded", "conditional_eigenvalue_range")
            continue
        q_lo = unit - w1
        n0 = mul_lo(w0, mu0)
        n1 = min(mul_hi(w1, mu1), div_hi(b1, mul_lo(q_lo, mu0)))
        if n0 > n1:
            record("excluded", "omitted_diagonal_range")
            continue

        # n is the omitted diagonal entry. H is the sum of squared incident
        # coherences, and c is the squared coherence of the surviving edge.
        s2_lo, s2_hi = unit-mul_hi(r1, r1), unit-mul_lo(r0, r0)
        h0 = max(0, mul_lo(n0, unit-n1) - (mul_hi(s2_hi, w1)+3)//4)
        h1 = mul_hi(n1, unit-n0) - mul_lo(s2_lo, w0)//4
        c0, c1 = max(0, b0-h1), b1-h0
        if h0 > h1 or c0 > c1:
            record("excluded", "coherence_ranges")
            continue

        # The other two diagonal weights differ by delta >= 0. Bound
        # the incident coherence to the heavier one using lambda_+ I-rho >= 0.
        delta_sq_lo = mul_lo(unit-n1, unit-n1) - mul_hi(s2_hi, unit-w0) - 4*c1
        delta_sq_hi = mul_hi(unit-n0, unit-n0) - mul_lo(s2_lo, q_lo) - 4*c0
        if delta_sq_hi < 0:
            record("excluded", "diagonal_gap")
            continue
        delta_lo = sqrt_lo(delta_sq_lo)
        heavy_lo = (unit-n1+delta_lo)//2
        if heavy_lo > lambda_hi:
            record("excluded", "diagonal_eigenvalue_cap")
            continue
        heavy_edge_hi = min(h1, mul_hi(lambda_hi-n0, lambda_hi-heavy_lo))
        # Round each marginal Fourier coefficient to a closest hexagon vertex.
        radius_lo = sqrt_lo(12*target_sq)
        radius_hi = sqrt_hi(12*target_sq)
        deficit_sum = 3*(12*target_sq-b0)
        epsilon = div_hi(2*deficit_sum, 3*radius_lo)
        if 4*deficit_sum < 12*target_sq:
            # All three distances lie on the smaller-root branch.
            epsilon = min(epsilon, (radius_hi-sqrt_lo(12*target_sq-4*deficit_sum)+5)//6)
        heavy_edge_hi = spectral_edge_cap(heavy_edge_hi, heavy_lo, n0, r0, r1,
                                          w1, mu1, c1, h1)
        # Enumerate squared moduli of the rounded Fourier triple (all label orders).
        edge_intervals = [(sqrt_lo(c0),sqrt_hi(c1)),
                          (0,sqrt_hi(heavy_edge_hi)),
                          (sqrt_lo(max(0,h0-heavy_edge_hi)),sqrt_hi(h1))]
        choices = [p for p in patterns if all(
            low-epsilon <= size_hi and high+epsilon >= size_lo
            for (size_lo,size_hi),(low,high) in zip(edge_intervals,p))]
        if not choices:
            record("excluded", "fourier_vertex_patterns")
            continue
        upper_c = max(p[0][1] for p in choices) + epsilon
        upper_x = max(p[1][1] for p in choices) + epsilon
        lower_c = max(0, min(p[0][0] for p in choices) - epsilon)
        c1 = min(c1, mul_hi(upper_c, upper_c))
        heavy_edge_hi = min(heavy_edge_hi, mul_hi(upper_x, upper_x))
        c0 = max(c0, mul_lo(lower_c, lower_c))
        h0 = max(h0,b0-c1)
        h1 = min(h1,b1-c0)
        if h0>h1 or c0>c1:
            record("excluded", "fourier_coherence_ranges")
            continue
        delta_sq_lo = mul_lo(unit-n1, unit-n1) - mul_hi(s2_hi, unit-w0) - 4*c1
        delta_sq_hi = mul_hi(unit-n0, unit-n0) - mul_lo(s2_lo, q_lo) - 4*c0
        if delta_sq_hi < 0:
            record("excluded", "fourier_diagonal_gap")
            continue
        delta_lo = sqrt_lo(delta_sq_lo)
        heavy_lo = (unit-n1+delta_lo)//2
        if heavy_lo > lambda_hi:
            record("excluded", "fourier_diagonal_eigenvalue_cap")
            continue
        heavy_edge_hi = min(heavy_edge_hi, h1, mul_hi(lambda_hi-n0,lambda_hi-heavy_lo))
        heavy_edge_hi = spectral_edge_cap(heavy_edge_hi, heavy_lo, n0, r0, r1,
                                          w1, mu1, c1, h1)
        # Pick one common marginal-hexagon vertex nearest the large coherence.
        heavy_hi = min(lambda_hi,(unit-n0+sqrt_hi(delta_sq_hi)+1)//2)
        light_hi = (unit-n0-delta_lo+1)//2
        lattice_min=max(0,min(p[2][0] for p in choices)-epsilon)
        gram_sq_lo = max(0,h0-heavy_edge_hi,mul_lo(lattice_min,lattice_min))
        Rlo, Rhi = sqrt_lo(12*target_sq), sqrt_hi(12*target_sq)
        projection_lo = sqrt_lo(3*gram_sq_lo)//2
        inward = Rhi-projection_lo
        if inward < 0:
            record("excluded", "fourier_hexagon_projection")
            continue
        if 4*inward < Rlo and 4*gram_sq_lo >= 36*target_sq:
            inward = min(inward,(Rhi-sqrt_lo(4*gram_sq_lo-36*target_sq)+3)//4)
        perp = min((sqrt_hi(h1)+1)//2,mul_hi(sqrt_hi(3*unit),inward))
        bias = max(abs(unit-2*heavy_lo),abs(unit-2*heavy_hi))
        dot_err = mul_hi(bias,perp)+2*sqrt_hi(mul_hi(c1,heavy_edge_hi))
        dom_sq = 2*mul_hi(n1,light_hi)-gram_sq_lo
        if dom_sq < 0:
            record("excluded", "dominant_edge_norm")
            continue
        difference = sqrt_hi(mul_hi(r1,r1)+dom_sq+2*dot_err)
        weak_sum = sqrt_hi(c1)+sqrt_hi(heavy_edge_hi)
        slack = min(6*inward,
                    2*sqrt_hi(3*mul_hi(inward,inward)+(3*mul_hi(weak_sum,weak_sum)+1)//2))
        mixed_cap = sqrt_hi(3*correlation_hi+dom_sq+2*dot_err
                            +2*mul_hi(sqrt_hi(dom_sq),slack))
        main_lo = sqrt_lo(mul_lo(s2_lo, q_lo)//2 + c0)
        other_hi = sqrt_hi(2 * mul_hi(n1, heavy_hi))
        if main_lo > other_hi + min(mixed_cap, difference+slack):
            record("excluded", "fourier_edge_bound")
            continue
        imbalance = max(0, 2*mul_lo(n0, delta_lo)+h0-2*heavy_edge_hi)
        incident = mul_hi(n1, unit-n0) + (mul_hi(s2_hi, w1)+3)//4
        if imbalance > incident:
            record("excluded", "incident_edge_imbalance")
            continue

        # Fourier edge triangle inequality: ||main|| <= sqrt(3 C)
        # + sqrt(S_1) + sqrt(S_2), with S_1,S_2 the incident squared norms.
        cross = sqrt_hi(mul_hi(incident, incident) - mul_lo(imbalance, imbalance))
        pair_hi = sqrt_hi(incident + cross)
        if main_lo > sqrt_hi(3*correlation_hi) + pair_hi:
            record("excluded", "fourier_triangle_inequality")
            continue

        box = [(r0, r1), (b0, b1), (w0, w1), (mu0, mu1)]
        scales = (1, 17, 2, 1)
        axis = max(range(4), key=lambda i: (box[i][1]-box[i][0]) * scales[i])
        left, right = box[axis]
        if right-left < 2:
            raise ArithmeticError(("Unresolved box", box))
        mid = (left+right)//2
        record("split", split_axis=BOX_COORDINATES[axis], split_at=mid)
        for half in ((left, mid), (mid, right)):
            child = box.copy()
            child[axis] = half
            stack.append((child, visited, depth + 1))
    return visited


if __name__ == "__main__":
    count = verify()
    print("All", count, "visited boxes excluded or split.")
    print("Certified minimum probability error >", TARGET, "/", SCALE)
