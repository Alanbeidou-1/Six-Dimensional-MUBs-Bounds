"""Certify strict local minimality of the six-dimensional notebook witness.

Use Python 3.8+ without third-party packages. The exact equioscillation
identity at this witness is proved in the notebook. This certificate checks
that the 18 active signed gradients positively span the 10-dimensional chart
and gives a finite Fubini-Study radius for strict minimality.
"""

from fractions import Fraction
from math import isqrt


SCALE = 1 << 160


class I:
    """Closed interval with endpoints stored as integer multiples of 1/SCALE."""

    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi

    @staticmethod
    def integer(n):
        return I(n * SCALE, n * SCALE)

    def __add__(self, other):
        return I(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        ends = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(ends) // SCALE, -((-max(ends)) // SCALE))

    def __truediv__(self, other):
        if other.lo <= 0 <= other.hi:
            raise ArithmeticError("Denominator contains zero")
        # 1/x decreases on either side of zero.
        reciprocal = I(SCALE**2 // other.hi, -((-SCALE**2) // other.lo))
        return self * reciprocal

    def sqrt(self):
        if self.lo < 0:
            raise ArithmeticError("Square root interval extends below zero")
        return I(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)


zero, one, two, three = (I.integer(n) for n in range(4))


class C:
    """Complex rectangle with independent real and imaginary intervals."""

    def __init__(self, re, im=zero):
        self.re = re
        self.im = im

    def __add__(self, other):
        return C(self.re + other.re, self.im + other.im)

    def __neg__(self):
        return C(-self.re, -self.im)

    def __mul__(self, other):
        return C(self.re * other.re - self.im * other.im,
                 self.re * other.im + self.im * other.re)

    def conj(self):
        return C(self.re, -self.im)


def measurement_data():
    root3 = three.sqrt()
    invroot2 = one / two.sqrt()
    phase = C(invroot2, invroot2)
    cos_half = ((one + one/root3) / two).sqrt()
    sin_half = ((one - one/root3) / two).sqrt()
    plus = [C(cos_half), phase * C(sin_half)]
    # cross/|cross| in the notebook is (1 - i sqrt(3))/2.
    cross_phase = C(one/two, -root3/two)
    minus = [cross_phase * C(-sin_half), cross_phase * phase * C(cos_half)]

    d = (I.integer(13).sqrt() - three) / two
    a = one / (two-d).sqrt()
    b = C(a * ((one+d).sqrt() + d) / two) * phase
    c = C(a * ((one+d).sqrt() - d) / two) * C(-invroot2, invroot2)
    z = [entry for j in range(2)
         for entry in (C(a) * minus[j], -b * plus[j], -c * plus[j])]
    if (z[0].conj() * z[0]).re.lo <= 0:
        raise ArithmeticError("Chart requires a nonzero first component")

    u = C(invroot2)
    axes = [((u, u), (u, -u)), ((u, C(zero, invroot2)), (u, C(zero, -invroot2))),
            ((C(one), C(zero)), (C(zero), C(one)))]
    omega = C(-one/two, root3/two)
    phases = [C(one), omega, omega.conj()]
    sixth = one / I.integer(6)
    gradients = []
    outcomes = []
    losses = []
    for axis, spins in enumerate(axes):
        for spin in spins:
            for k in range(3):
                bra = [(spin[q] * phases[(axis*j*j + k*j) % 3]
                        * C(one/root3)).conj() for q in range(2) for j in range(3)]
                amp = sum((v * x for v, x in zip(bra, z)), C(zero))
                prob = (amp.conj() * amp).re
                offset = prob - sixth
                if offset.lo <= 0 <= offset.hi:
                    raise ArithmeticError("Unresolved sign of probability offset")
                sign2 = two if offset.lo > 0 else -two
                outcomes.append((amp, bra, prob, one if offset.lo > 0 else -one))
                # For every unit v orthogonal to z, p_i(v) <= 1-p_i(z).
                # Hence the signed loss sign_i*(p_i(z)-p_i(v)) is <= k_i.
                losses.append(prob if offset.lo > 0 else one-two*prob)
                # d|<b,z+h>|² / ||z+h||² at h=0, with h[0]=0.
                row = [amp.conj() * v + (-(C(prob) * x.conj()))
                       for v, x in zip(bra[1:], z[1:])]
                gradients.append([sign2 * t.re for t in row] +
                                 [-sign2 * t.im for t in row])
    return z, gradients, losses, outcomes


def dot(left, right):
    return sum((x*y for x, y in zip(left, right)), zero)


def certificate():
    z, gradients, losses, outcomes = measurement_data()
    columns = list(zip(*gradients))
    # Solve (G^T G)D = G^T by outward-rounded elimination, all RHS at once.
    rows = [[dot(c, e) for e in columns] + list(c) for c in columns]
    n = len(rows)
    pivots = []
    for i in range(n):
        pivot = rows[i][i]
        if pivot.lo <= 0:
            raise ArithmeticError("Could not certify a positive Gram pivot")
        pivots.append(pivot)
        for j in range(i+1, n):
            multiplier = rows[j][i] / pivot
            for k in range(i+1, len(rows[j])):
                rows[j][k] = rows[j][k] - multiplier * rows[i][k]

    left_inverse_columns = []
    for outcome in range(len(gradients)):
        solution = [zero] * n
        for i in reversed(range(n)):
            rest = dot(rows[i][i+1:n], solution[i+1:])
            solution[i] = (rows[i][n+outcome] - rest) / rows[i][i]
        left_inverse_columns.append(solution)
    left_inverse = list(zip(*left_inverse_columns))
    # w = 1-G D 1 solves G^T w=0 exactly.
    d_one = [sum(row, zero) for row in left_inverse]
    weights = [one-dot(row, d_one) for row in gradients]
    if any(w.lo <= 0 for w in weights):
        raise ArithmeticError("Could not certify all gradient weights positive")
    # If Gx <= k, set t=k-Gx. Then x=Dk-Dt and w^T t=w^T k.
    # Thus x is in the convex hull of Dk-D[:,i]*(w^T k)/w_i.
    d_k = [dot(row, losses) for row in left_inverse]
    weighted_loss = dot(weights, losses)
    squared_radii = []
    for w, column in zip(weights, left_inverse_columns):
        scale = weighted_loss / w
        vertex = [q-scale*b for q, b in zip(d_k, column)]
        lifted = [C(zero)] + [C(vertex[i], vertex[5+i]) for i in range(5)]
        # Orthogonal projection of an affine-chart increment onto z-perp.
        parallel = sum((u.conj()*b for u, b in zip(z, lifted)), C(zero))
        tangent = [v + (-(u*parallel)) for u, v in zip(z, lifted)]
        squared_radii.append(sum(((v.conj()*v).re for v in tangent), zero))

    # A competitor at angle theta would obey Gx <= k for the affine lift
    # of v / tan(theta), v a unit tangent. Thus cot(theta) <= R.
    r_upper = Fraction(14528, 1000)
    if any(Fraction(r.hi, SCALE) >= r_upper**2 for r in squared_radii):
        raise ArithmeticError("Could not certify the tangent radius")
    t = 1 / r_upper
    angle_lower = Fraction(687, 10000)
    # atan(t) >= t - t^3/3 by integrating 1/(1+x^2) >= 1-x^2.
    if t - t**3/3 <= angle_lower:
        raise ArithmeticError("Angular bound is too small")
    return pivots, weights, r_upper, angle_lower


# Each entry is (support upper bound, nonnegative dual weights), in 10^-5.
# Ordered by ten basis directions, their negatives, then their weighted sum.
# The numerical search that selected the integers is outside the proof.
DUAL_SCALE = 100000
DUALS = [
    (164196, [196, 0, 84625, 0, 72358, 0, 0, 0, 51247, 96379, 91224, 0, 0, 0, 16582, 87195, 103104, 68536]),
    (132372, [0, 118059, 22711, 0, 100106, 14219, 0, 5658, 0, 0, 93023, 0, 5869, 82167, 34606, 10544, 108734, 35270]),
    (166662, [0, 0, 0, 31019, 152314, 27739, 69215, 115396, 50681, 8258, 84873, 0, 15450, 0, 80627, 31635, 43372, 0]),
    (146941, [0, 29988, 44758, 20855, 51974, 78188, 30063, 9663, 65952, 40955, 0, 0, 0, 0, 0, 0, 167109, 43995]),
    (112365, [0, 10405, 73311, 34801, 0, 3289, 0, 0, 75450, 0, 93396, 36817, 0, 516, 20483, 0, 58789, 3985]),
    (144440, [86740, 0, 89807, 33263, 65248, 0, 51470, 0, 69339, 2587, 26095, 0, 62782, 0, 58494, 1424, 31725, 0]),
    (117569, [0, 0, 0, 42078, 88662, 8203, 3704, 0, 0, 0, 110220, 40477, 72142, 35124, 2507, 23440, 55332, 13299]),
    (165365, [76140, 60908, 9010, 35190, 37462, 82145, 62332, 0, 80165, 17277, 54448, 0, 0, 0, 0, 39172, 83884, 47549]),
    (145270, [0, 0, 0, 51191, 132877, 73673, 49, 24299, 76971, 52368, 53452, 71880, 5618, 0, 60683, 2642, 0, 0]),
    (154184, [27040, 22249, 0, 0, 8828, 0, 36440, 26010, 33, 116805, 151618, 22064, 0, 124857, 33626, 0, 134161, 0]),
    (101960, [29086, 0, 0, 67138, 46634, 54274, 0, 104350, 21130, 0, 64788, 35205, 10509, 63320, 0, 0, 6396, 0]),
    (163802, [0, 0, 0, 113962, 47132, 50893, 0, 24866, 28589, 111319, 60390, 41555, 782, 0, 73846, 89950, 69490, 0]),
    (200240, [41722, 0, 112914, 91576, 16956, 0, 0, 0, 38090, 49687, 70201, 94367, 0, 0, 0, 0, 386, 142063]),
    (127037, [0, 0, 44211, 5415, 0, 35079, 0, 0, 2631, 74071, 132185, 31755, 41216, 95676, 46968, 76731, 0, 0]),
    (99245, [0, 0, 0, 18525, 102753, 24459, 22315, 68538, 0, 60376, 0, 13817, 45238, 10672, 0, 39546, 0, 75045]),
    (149973, [0, 0, 0, 0, 21082, 100285, 0, 2750, 57379, 6560, 37613, 113061, 0, 0, 57367, 40469, 33935, 103752]),
    (133386, [0, 33152, 54957, 5152, 0, 58539, 9022, 31393, 82230, 82902, 0, 0, 0, 0, 64181, 19962, 38328, 69510]),
    (177804, [0, 0, 88731, 31590, 84182, 7841, 0, 0, 0, 0, 8231, 132080, 3574, 20908, 108508, 48193, 47584, 0]),
    (136559, [45939, 70768, 48861, 13895, 0, 0, 0, 0, 9546, 0, 34510, 12487, 5959, 62121, 0, 123052, 160804, 21904]),
    (155250, [0, 0, 67072, 71383, 64973, 112596, 0, 0, 62931, 0, 30732, 2626, 0, 0, 52399, 79631, 30089, 61021]),
    (217142, [0, 0, 104629, 65940, 57430, 44846, 0, 0, 75449, 131880, 102560, 46530, 0, 0, 60453, 66069, 111116, 105551]),
]


def positive_definite(matrix):
    """Certify positive definiteness by Hermitian Schur complements."""
    for i in range(len(matrix)):
        pivot = matrix[i][i].re
        if pivot.lo <= 0:
            return False
        for j in range(i+1, len(matrix)):
            ratio = matrix[j][i] * C(one/pivot)
            for k in range(i+1, len(matrix)):
                matrix[j][k] = matrix[j][k] + (-(ratio*matrix[i][k]))
    return True


def refined_radius(coarse_radius):
    """Use the same unit orthogonal state in all 18 quadratic loss terms."""
    if coarse_radius >= 15:
        raise ArithmeticError("Coarse radius must be less than 15")
    z, _, _, outcomes = measurement_data()
    mag = (z[0].conj()*z[0]).re.sqrt()
    # Last five columns of a unitary completion of z form an orthonormal
    # complex basis of z-perp. Real coordinates are real parts then imag parts.
    tangent = []
    for j in range(1, 6):
        col = [-z[0]*C(one/mag)*z[j].conj()]
        for i in range(1, 6):
            col.append(C(one if i == j else zero) + (-z[i]*z[j].conj()*C(one/(one+mag))))
        tangent.append(col)

    J = []
    observables = []
    for amp, bra, prob, sign in outcomes:
        coords = [sum((a*b for a, b in zip(bra, col)), C(zero)) for col in tangent]
        signed = [amp.conj()*g*C(two*sign) for g in coords]
        J.append([g.re for g in signed] + [-g.im for g in signed])
        obs = [[(C(prob if j == k else zero) + (-(coords[j].conj()*coords[k]))) * C(sign)
                for k in range(5)] for j in range(5)]
        observables.append(obs)

    # Exact orthogonal change of real coordinates using rational 3-4-5 rotations.
    basis = [[zero for _ in range(10)] for _ in range(10)]
    for i, j in [(3, 9), (2, 1), (4, 0), (7, 6), (5, 8)]:
        basis[i][i] = basis[j][j] = I.integer(4)/I.integer(5)
        basis[i][j], basis[j][i] = three/I.integer(5), -three/I.integer(5)
    limits = [I.integer(n)/I.integer(DUAL_SCALE) for n, _ in DUALS]
    diff = [limits[i]-limits[i+10] for i in range(10)]
    directions = basis + [[-v for v in row] for row in basis]
    directions.append([dot(diff, column) for column in zip(*basis)])

    for index, ((_, ints), bound, direction) in enumerate(zip(DUALS, limits, directions)):
        if len(ints) != 18 or min(ints) < 0:
            raise ArithmeticError("Invalid dual multipliers")
        multipliers = [I.integer(x)/I.integer(DUAL_SCALE) for x in ints]
        residual = [dot(col, multipliers)-val for col, val in zip(zip(*J), direction)]
        err = dot(residual, residual).sqrt()
        # For any feasible x and unit v, direction.x <= <v,Hv>+||x|| err.
        # Subtract 15 err to account for the initial rigorous bound on ||x||.
        allowed = bound-I.integer(15)*err
        gap = [[C(allowed if j == k else zero) +
                (-sum((C(lam)*obs[j][k] for lam, obs in zip(multipliers, observables)), C(zero)))
                for k in range(5)] for j in range(5)]
        if not positive_definite(gap):
            raise ArithmeticError(f"Unverified support bound {index}")

    # If -l_i <= x_i <= u_i, then x_i^2 <= (u_i-l_i)x_i+u_i*l_i.
    # The last verified direction bounds the sum of the linear terms.
    radius_sq = dot(limits[:10], limits[10:20])+limits[20]
    radius = Fraction(4836, 1000)
    if Fraction(radius_sq.hi, SCALE) >= radius**2:
        raise ArithmeticError("Refined radius check failed")
    angle = Fraction(2038, 10000)
    y = 1/radius
    if y-y**3/3 <= angle:
        raise ArithmeticError("Refined angle check failed")
    return radius, angle


if __name__ == "__main__":
    pivots, weights, r_upper, angle_lower = certificate()
    print("Certified positive Gram pivots:", len(pivots))
    for name, values in (("Gram pivots", pivots), ("gradient weights", weights)):
        # Report rigorous integer lower bounds with denominator 1000.
        print("Every", name, "entry is at least", 1000*min(x.lo for x in values)//SCALE,
              "/ 1000")
    print("Projected outer-simplex radius <", r_upper)
    print("Certified strict local minimum for 0 < Fubini-Study angle <=",
          angle_lower, "radians")
    radius, angle = refined_radius(r_upper)
    print("Refined tangent radius <", radius)
    print("Certified strict local minimum for 0 < Fubini-Study angle <=", angle, "radians")
