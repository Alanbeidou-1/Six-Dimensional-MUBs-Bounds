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
TARGET = 4915 * SCALE // 100000  # 0.04915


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


def row_deficit(distance, target):
    clipped = min(distance, 2 * target)
    return max(mul_lo(target, distance),
               mul_lo(2 * target, clipped) - (mul_hi(clipped, clipped) + 1) // 2)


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


def marginal_phase_excluded(bounds, x0, x1, s0, s1, *, shared_facets=False):
    """Exclude one phase rectangle. g=s+ip, p>0, and b=u+iv=G01*G20."""
    n0, n1, heavy0, heavy1, light0, light1, c0, c1, h0, h1, r0, b1, corr, target, main = bounds
    gram0 = max(0, h0-x1)
    gram1 = h1-x0
    if gram0 > gram1:
        return True
    abs_s1 = max(abs(s0), abs(s1))
    abs_s0 = max(0, s0, -s1)
    p0 = max(sqrt_lo(3*gram0)//2, sqrt_lo(gram0-mul_hi(abs_s1,abs_s1)))
    p_sq1 = gram1-mul_lo(abs_s0,abs_s0)
    if p_sq1 < 0:
        return True
    p1 = sqrt_hi(p_sq1)
    if p0 > p1:
        return True
    if p0 <= 0:
        return False
    radius_sq = 12*mul_hi(target,target)
    d1 = sqrt_hi(radius_sq)-p0
    d0 = max(0,sqrt_lo(radius_sq)-p1)
    if d1 < 0 or abs_s0 > mul_hi(sqrt_hi(3*SCALE),d1):
        return True

    # det G=0 determines L=Re(g*b). Enclose v=(s*u-L)/p and
    # u^2+v^2=c*x, then impose the two sloping hexagon facets.
    L0 = (mul_lo(heavy0,gram0)+mul_lo(n0,c0)+mul_lo(light0,x0)
          -mul_hi(heavy1,mul_hi(n1,light1)))//2
    L1 = (mul_hi(heavy1,gram1)+mul_hi(n1,c1)+mul_hi(light1,x1)
          -mul_lo(heavy0,mul_lo(n0,light0))+1)//2
    u1 = sqrt_hi(mul_hi(x1,c1))
    u0 = -u1
    if shared_facets:
        # Let a=G20, b=G01 and Y_k=omega^k*a+omega^(-k)*conj(b).
        # The two extreme-column facet inequalities have slack
        # (sqrt(3)*d-s)/2 + Re(omega^alpha*Y_1) and
        # (sqrt(3)*d+s)/2 - Re(omega^alpha*Y_2), with d=R-p.
        # Sum products of these nonnegative slacks, cyclically shifting
        # the second setting by j. Orthogonality gives
        # 2 Re(omega^j*Y_1*conj(Y_2)) <= 3*d^2-s^2 for all three j.
        # Substitute Y_1*conj(Y_2)=2u+omega^2*c+omega*x.
        facet_cap = 3*mul_hi(d1,d1) - mul_lo(abs_s0,abs_s0)
        u0 = max(u0, (2*c0-x1-facet_cap)//2, (2*x0-c1-facet_cap)//2)
        u1 = min(u1, (facet_cap+c1+x1+3)//4)
        if u0 > u1:
            return True
    for _ in range(2):
        products = (s0*u0,s0*u1,s1*u0,s1*u1)
        low = min(products)//SCALE-L1
        high = -((-max(products))//SCALE)-L0
        v0 = low*SCALE//(p0 if low<0 else p1)
        v1 = -((-high*SCALE)//(p1 if high<0 else p0))
        abs_v0 = max(0,v0,-v1)
        u_sq1 = mul_hi(c1,x1)-mul_lo(abs_v0,abs_v0)
        if u_sq1 < 0:
            return True
        amp = sqrt_hi(u_sq1)
        lower = v0+2*mul_lo(s0,d1 if s0<0 else d0)
        upper = v1+2*mul_hi(s1,d0 if s1<0 else d1)
        facet_loss = mul_lo(sqrt_lo(3*SCALE), max(0,lower,-upper))
        u0 = max(u0,-amp,x0+c0+facet_loss-3*mul_hi(d1,d1)-mul_hi(abs_s1,abs_s1))
        u1 = min(u1,amp)
        if u0 > u1:
            return True

    # Real and imaginary parts of the unmodulated Pauli edge.
    pair = mul_hi(n1,light1)
    real_sq = pair-gram0+mul_hi(abs_s1,abs_s1)
    imag_sq = pair-mul_lo(abs_s0,abs_s0)
    edge_sq = 2*pair-gram0
    variance = c1+x1-2*u0
    if min(real_sq,imag_sq,edge_sq,variance) < 0:
        return True
    inward_norm = sqrt_hi(3*mul_hi(d1,d1)+(3*variance+1)//2)
    transverse = sqrt_lo(c0+x0+2*u0)
    peak_sum = mul_lo(sqrt_lo(3*SCALE),p0)+max(abs_s0,transverse//2)
    corr = min(corr,18*mul_hi(target,target)-4*mul_lo(target,peak_sum)+b1-mul_lo(r0,r0)//6)
    if corr < 0:
        return True
    low_dot = min((SCALE-2*h)*s for h in (heavy0,heavy1) for s in (s0,s1))//SCALE+2*u0
    # Two upper bounds for -Re(T^dagger v_edge), with ||T||^2=3C.
    negative_cross = min(
        mul_hi(sqrt_hi(3*corr),sqrt_hi(real_sq))+mul_hi(inward_norm,sqrt_hi(imag_sq)),
        -low_dot+mul_hi(inward_norm,sqrt_hi(3*real_sq)+sqrt_hi(imag_sq)))
    mixed_sq = 3*corr+edge_sq+2*negative_cross
    other_sq = 2*mul_hi(n1,heavy1)-x0
    return min(mixed_sq,other_sq)<0 or main > sqrt_hi(other_sq)+sqrt_hi(mixed_sq)


def phase_children_excluded(bounds, xl, xh, sl, sh, levels, shared_facets):
    """Bisect an inconclusive phase rectangle, keeping both closed halves."""
    if levels == 0 or (xh-xl < 2 and sh-sl < 2):
        return False
    xm, sm = (xl+xh)//2, (sl+sh)//2
    x_parts = ((xl, xm), (xm, xh)) if xh-xl >= 2 else ((xl, xh),)
    s_parts = ((sl, sm), (sm, sh)) if sh-sl >= 2 else ((sl, sh),)
    for xa, xb in x_parts:
        for sa, sb in s_parts:
            if not marginal_phase_excluded(bounds, xa, xb, sa, sb, shared_facets=shared_facets):
                if not phase_children_excluded(bounds, xa, xb, sa, sb, levels-1, shared_facets):
                    return False
    return True


def all_phases_excluded(bounds, x0, x1, perp, phase_refinement=0, *, shared_facets=False):
    if x0 > x1:
        return True
    for i in range(3):
        xl = x0 + (x1-x0)*i//3
        xh = x0 + (x1-x0)*(i+1)//3
        for j in range(6):
            sl = -perp+2*perp*j//6
            sh = -perp+2*perp*(j+1)//6
            if not marginal_phase_excluded(bounds, xl, xh, sl, sh, shared_facets=shared_facets):
                if not phase_children_excluded(bounds, xl, xh, sl, sh, phase_refinement, shared_facets):
                    return False
    return True


def prepare(target):
    """Build the root interval and target-dependent constants."""
    unit = SCALE
    if not 0 < 18 * target < unit:
        raise ArithmeticError("The spectral bounds require 0 < target < 1/18")
    if target**2 % unit != 0:
        raise ArithmeticError("The column-deficit modulus must be exact")
    target_sq = target**2 // unit
    marks = tuple((mul_lo(target, sqrt_lo(m * unit)), mul_hi(target, sqrt_hi(m * unit)))
                  for m in (12, 44, 76, 108))

    # The marginal tradeoff below implies 16 B <= 216 t^2 - 2 r^2.
    # Therefore (1-r)^2 - 16 B >= 2/3 - 216 t^2 > 0.
    # With lambda_-=(1-r)/2, this gives B/lambda_-^2 < 1/4 and q > 1/2.
    initial = ((0, marks[-1][1]), (0, 12 * target_sq),
               (0, unit // 2), ((unit-marks[-1][1])//2, (unit+marks[-1][1]+1)//2))
    return initial, marks, rounded_edge_patterns(target_sq), target_sq


def refine_box(box, target, marks, patterns, target_sq, early_prune=None, *, phase_refinement=0, shared_facets=False):
    """Exclude a box or return its tightened bounds before subdivision.

    An optional early-prune callback takes (box, target, target_sq, f_hi)
    and returns an exclusion label or None, together with an upper bound on F.
    """
    unit = SCALE
    (r0, r1), (b0, b1), (w0, w1), (mu0, mu1) = box
    lambda_lo = (unit - r1) // 2
    lambda_hi = (unit + r1 + 1) // 2
    mu0, mu1 = max(mu0, lambda_lo), min(mu1, lambda_hi)
    if mu0 > mu1:
        return "bounds", None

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
        return "bounds", None

    dist = min(max(0, r0-mark1, mark0-r1) for mark0, mark1 in marks)
    f_hi = 18 * target_sq - row_deficit(dist, target)
    period = 4 * target_sq
    if b0 // period == b1 // period:
        gap = min(column_deficit(b0 % period, target),
                  column_deficit(b1 % period, target))
        f_hi = min(f_hi, 18*target_sq - gap)
    correlation_hi = f_hi - mul_lo(r0, r0)//6 - b0
    if correlation_hi < 0:
        return "bounds", None

    # B >= (1-w) w mu^2; w lies on the branch below 1/2.
    ratio = div_hi(b1, mul_lo(mu0, mu0))
    if 4 * ratio < unit:
        w1 = min(w1, (unit - sqrt_lo(unit - 4*ratio) + 1)//2)
    if w0 > w1:
        return "bounds", None
    weight_product = mul_lo(w0, unit-w0)
    if weight_product > 0:
        mu1 = min(mu1, sqrt_hi(div_hi(b1, weight_product)))
    if mu0 > mu1:
        return "bounds", None

    tightened = ((r0, r1), (b0, b1), (w0, w1), (mu0, mu1))
    if early_prune is not None:
        reason, capped_f_hi = early_prune(tightened, target, target_sq, f_hi)
        if reason is not None:
            return reason, None
        correlation_hi = min(correlation_hi, capped_f_hi - mul_lo(r0, r0)//6 - b0)
        if correlation_hi < 0:
            return "bounds", None

    q_lo = unit - w1
    n0 = mul_lo(w0, mu0)
    n1 = min(mul_hi(w1, mu1), div_hi(b1, mul_lo(q_lo, mu0)))
    if n0 > n1:
        return "bounds", None

    # n is the omitted diagonal entry. H is the sum of squared incident
    # coherences, and c is the squared coherence of the surviving edge.
    s2_lo, s2_hi = unit-mul_hi(r1, r1), unit-mul_lo(r0, r0)
    h0 = max(0, mul_lo(n0, unit-n1) - (mul_hi(s2_hi, w1)+3)//4)
    h1 = mul_hi(n1, unit-n0) - mul_lo(s2_lo, w0)//4
    c0, c1 = max(0, b0-h1), b1-h0
    if h0 > h1 or c0 > c1:
        return "bounds", None

    # The other two diagonal weights differ by delta >= 0. Bound
    # the incident coherence to the heavier one using lambda_+ I-rho >= 0.
    delta_sq_lo = mul_lo(unit-n1, unit-n1) - mul_hi(s2_hi, unit-w0) - 4*c1
    delta_sq_hi = mul_hi(unit-n0, unit-n0) - mul_lo(s2_lo, q_lo) - 4*c0
    if delta_sq_hi < 0:
        return "bounds", None
    delta_lo = sqrt_lo(delta_sq_lo)
    heavy_lo = (unit-n1+delta_lo)//2
    if heavy_lo > lambda_hi:
        return "bounds", None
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
        return "bounds", None
    upper_c = max(p[0][1] for p in choices) + epsilon
    upper_x = max(p[1][1] for p in choices) + epsilon
    lower_c = max(0, min(p[0][0] for p in choices) - epsilon)
    c1 = min(c1, mul_hi(upper_c, upper_c))
    heavy_edge_hi = min(heavy_edge_hi, mul_hi(upper_x, upper_x))
    c0 = max(c0, mul_lo(lower_c, lower_c))
    h0 = max(h0,b0-c1)
    h1 = min(h1,b1-c0)
    if h0>h1 or c0>c1:
        return "bounds", None
    delta_sq_lo = mul_lo(unit-n1, unit-n1) - mul_hi(s2_hi, unit-w0) - 4*c1
    delta_sq_hi = mul_hi(unit-n0, unit-n0) - mul_lo(s2_lo, q_lo) - 4*c0
    if delta_sq_hi < 0:
        return "bounds", None
    delta_lo = sqrt_lo(delta_sq_lo)
    heavy_lo = (unit-n1+delta_lo)//2
    if heavy_lo > lambda_hi:
        return "bounds", None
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
        return "bounds", None
    if 4*inward < Rlo and 4*gram_sq_lo >= 36*target_sq:
        inward = min(inward,(Rhi-sqrt_lo(4*gram_sq_lo-36*target_sq)+3)//4)
    perp = min((sqrt_hi(h1)+1)//2,mul_hi(sqrt_hi(3*unit),inward))
    bias = max(abs(unit-2*heavy_lo),abs(unit-2*heavy_hi))
    dot_err = mul_hi(bias,perp)+2*sqrt_hi(mul_hi(c1,heavy_edge_hi))
    dom_sq = 2*mul_hi(n1,light_hi)-gram_sq_lo
    if dom_sq < 0:
        return "bounds", None
    difference = sqrt_hi(mul_hi(r1,r1)+dom_sq+2*dot_err)
    weak_sum = sqrt_hi(c1)+sqrt_hi(heavy_edge_hi)
    slack = min(6*inward,
                2*sqrt_hi(3*mul_hi(inward,inward)+(3*mul_hi(weak_sum,weak_sum)+1)//2))
    mixed_cap = sqrt_hi(3*correlation_hi+dom_sq+2*dot_err
                        +2*mul_hi(sqrt_hi(dom_sq),slack))
    main_lo = sqrt_lo(mul_lo(s2_lo, q_lo)//2 + c0)
    other_hi = sqrt_hi(2 * mul_hi(n1, heavy_hi))
    if main_lo > other_hi + min(mixed_cap, difference+slack):
        return "bounds", None
    imbalance = max(0, 2*mul_lo(n0, delta_lo)+h0-2*heavy_edge_hi)
    incident = mul_hi(n1, unit-n0) + (mul_hi(s2_hi, w1)+3)//4
    if imbalance > incident:
        return "bounds", None

    # Fourier edge triangle inequality: ||main|| <= sqrt(3 C)
    # + sqrt(S_1) + sqrt(S_2), with S_1,S_2 the incident squared norms.
    cross = sqrt_hi(mul_hi(incident, incident) - mul_lo(imbalance, imbalance))
    pair_hi = sqrt_hi(incident + cross)
    if main_lo > sqrt_hi(3*correlation_hi) + pair_hi:
        return "bounds", None

    phase_bounds = (n0, n1, heavy_lo, heavy_hi, max(0,unit-n1-heavy_hi), light_hi,
                    c0,c1,h0,h1,r0,b1,correlation_hi,target,main_lo)
    x_lo = max(0, h0-mul_hi(n1,light_hi))
    if all_phases_excluded(phase_bounds, x_lo, heavy_edge_hi, perp, phase_refinement, shared_facets=shared_facets):
        return "phase", None
    return "candidate", tightened


def split_box(box):
    """Bisect the widest scaled splittable axis into two covering boxes."""
    scales = (1, 17, 2, 1)
    widths = tuple(right - left for left, right in box)
    axes = (axis for axis, width in enumerate(widths) if width >= 2)
    axis = max(axes, key=lambda i: widths[i] * scales[i], default=None)
    if axis is None:
        return ()

    left, right = box[axis]
    midpoint = (left + right)//2
    return tuple(box[:axis] + (half,) + box[axis+1:]
                 for half in ((left, midpoint), (midpoint, right)))


def verify(target=TARGET):
    initial, marks, patterns, target_sq = prepare(target)
    stack = [initial]
    visited = 0
    while stack:
        box = stack.pop()
        visited += 1
        _, candidate = refine_box(box, target, marks, patterns, target_sq)
        if candidate is None:
            continue
        children = split_box(candidate)
        if not children:
            raise ArithmeticError(("Unresolved box", candidate))
        stack.extend(children)
    return visited


if __name__ == "__main__":
    count = verify()
    print("All", count, "visited boxes excluded or split.")
    print("Certified minimum probability error >", TARGET, "/", SCALE)
