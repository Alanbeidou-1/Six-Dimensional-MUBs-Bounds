"""Exclude nearly equioscillating improvements to the six-dimensional witness.

Every strictly better pure state must have max(abs(p-1/6))-min(abs(p-1/6))
greater than 1/10000. The same conclusion holds for any equally good ray
outside the 144 known rays. Run alongside equioscillation_certificate.py and
local_certificate.py with Python 3.8+.

This certificate uses the notebook's global bound, its two-support lemma,
the sharp bound for the computational-basis-eigenvector class, and the
0.2038-radian local rigidity certificate. All enclosures below use integers.
"""

from itertools import combinations, permutations

import equioscillation_certificate as eq
import local_certificate as lc


ETA_DEN = 10000
EXCEPTIONAL = {(11, 11, 11), (11, 11, 25)}
I = lc.I
C = lc.C
zero, one, two, three = lc.zero, lc.one, lc.two, lc.three


def error_interval(n, scale, interval_type):
    """Outward enclosure of [-n*eta, n*eta]."""
    radius = (n * scale + ETA_DEN - 1) // ETA_DEN
    return interval_type(-radius, radius)


def verify_patterns():
    """Use templates centered at u=t-eta/2 (t is the maximum absolute error).

    Spread <= eta puts each entry within eta/2 of its signed template.
    Since 6(eta/2)<2u, every setting has three plus and three minus signs.
    The three qutrit marginal errors in each setting sum to zero and have
    modulus <= eta. Their squared sum is at most 2 eta^2. Orthogonality
    of the three MUB traceless diagonal subspaces therefore gives a total
    squared offdiagonal Hilbert-Schmidt perturbation <= 6 eta^2.

    If all nominal coherences vanish, the smallest diagonal of the actual
    qutrit state is <= sqrt(6) eta, using its kernel. Removing that column
    changes probabilities by <= sqrt(sqrt(6) eta), strictly smaller than
    1/(6 sqrt(3)) - .0515. The two-support lemma excludes those patterns.
    """
    if eq.SCALE % (2 * ETA_DEN):
        raise ArithmeticError("Half-thickness not on the interval grid")
    half_width = eq.SCALE // (2 * ETA_DEN)
    excluded = diagonal_count = exceptional_count = visits = 0
    exceptional_orbits = set()
    for pattern, size in eq.sign_orbits():
        data = eq.pattern_data(pattern)
        if data is None:
            if pattern in EXCEPTIONAL:
                exceptional_count += size
                exceptional_orbits.add(pattern)
            elif all(((mask >> 3) ^ (mask & 7)) == 7 for mask in pattern):
                diagonal_count += size
            else:
                raise ArithmeticError("Unclassified degenerate table")
            continue
        excluded += size
        # The global lower bound is on t, while the template center is u.
        stack = [(eq.Box(-eq.SCALE, 2*eq.SCALE),
                  eq.Box(49*eq.SCALE//1000 - half_width, 103*eq.SCALE//2000), sign)
                 for sign in (1, -1)]
        while stack:
            X, center, sign = stack.pop()
            visits += 1
            if eq.impossible(X, center, sign, data, half_width):
                continue
            if X.hi-X.lo > 12*(center.hi-center.lo):
                stack.extend((sub, center, sign) for sub in X.split())
            else:
                stack.extend((X, sub, sign) for sub in center.split())
    if (excluded, diagonal_count, exceptional_count) != (7344, 512, 144) or exceptional_orbits != EXCEPTIONAL:
        raise ArithmeticError("Incomplete sign-pattern classification")
    return visits


def abs_squared(z):
    return z.re*z.re + z.im*z.im


def branch_sqrt(z):
    """One square-root branch; the caller tests both signs."""
    modulus = abs_squared(z).sqrt()
    if z.im.lo <= 0 <= z.im.hi:
        raise ArithmeticError("Could not determine the discriminant quadrant")
    s = one if z.im.lo > 0 else -one
    if z.re.lo > 0:
        real = ((modulus+z.re)/two).sqrt()
        return C(real, z.im/(two*real))
    imag = s*((modulus-z.re)/two).sqrt()
    return C(z.im/(two*imag), imag)


def orbit(seed, powers):
    swapped = [(z.conj()+C(zero, one)*seed[(j+3)%6].conj())*C(one/two.sqrt())
               for j,z in enumerate(seed)]
    for initial in (seed, swapped):
        for order in permutations(range(3)):
            for flip in range(2):
                for sign in (one, -one):
                    for phase in range(3):
                        yield [C(sign if q else one)*powers[(phase*k)%3]
                               *initial[3*(q ^ flip)+order[k]]
                               for q in range(2) for k in range(3)]


def close_to(ray, proposed):
    # For normalized vectors this sum is 1-|<ray,proposed>|^2, even if
    # interval overestimates widen the moduli of the individual amplitudes.
    distance_sq = sum(abs_squared(ray[i]*proposed[j] + (-ray[j]*proposed[i])).hi
                      for i,j in combinations(range(6), 2))
    return distance_sq < 3*lc.SCALE//100


def verify_projected_rays():
    """Reconstruct every projected ray compatible with either one-edge orbit.

    For these representatives only the nominal 12 edge can be nonzero.
    Write n=rho_00. If n <= .001, removing column 0 changes probabilities
    by <= sqrt(.001), contradicting the two-support lemma. The qubit Bloch
    length is <= sqrt(3)*(2u+3 eta)<.18, giving lambda_minus>.41.
    The sum of the squared moduli of both weak coherences is <= 3 eta^2
    by the Hilbert-Schmidt estimate above. Therefore rho^2 >= lambda_minus*rho
    gives n(lambda_minus-n) <= 3 eta^2, forcing n>.4.
    Remove the spin direction of column 0 from the other two columns and
    normalize. The lost weight E < 7.5 eta^2 and the pure-state trace
    distance from the original ray to the projected phi is < 2.75 eta.
    Since delta(phi)>=delta_c, its template center satisfies
    delta_c - 3.25 eta < u <= delta_c - .5 eta. Each probability is within
    3.25 eta of the template at u. A Pauli component or a Fourier contrast
    changes by at most twice the trace distance under projection (the
    observables have operator norm 1). Each was originally within 3 eta
    of its template, giving a total < 9 eta. For the exceptional coherence
    y the original error is <= sqrt(3) eta. Projection adds at most E:
    the discarded row contributes at most E/2 to that pair and its
    normalization correction is E*|y| <= E/2. Thus the error is < 2 eta.

    In the first (X) setting, write phi=a*g|0>+e*(b|1>+c|2>), <g|e>=0,
    <g|X|e>=K>0, and y=b*conj(c). In the joint probabilities P, let
    Q_k=sum_s P_{s,k} and D_k=P_{+,k}-P_{-,k}. Fourier inversion gives
    y=sum_k Q_k omega^(-k) and
    S=b+conj(c)=(sum_k D_k omega^k - <e|X|e> conj(y))/(a*K).
    Thus b and conj(c) are the two roots of z^2 - S*z + y.
    """
    uncertainty = error_interval(4, lc.SCALE, I)
    root3 = three.sqrt()
    powers = [C(one), C(-one/two, root3/two), C(-one/two, -root3/two)]
    delta_c = (I.integer(13).sqrt()-two)/(I.integer(18)*root3)
    seed, _, _, measurements = lc.measurement_data()
    rays = list(orbit(seed, powers))
    excluded = close = 0
    for pattern in sorted(EXCEPTIONAL):
        eta = one/I.integer(ETA_DEN)
        center = delta_c - I((eta/two).lo, (eta*I.integer(13)/I.integer(4)).hi)
        nominal = [[one/I.integer(6) + (center if mask & (1 << k) else -center)
                    for k in range(6)] for mask in pattern]
        p = [[value + uncertainty for value in row] for row in nominal]
        signs = [[1 if mask & (1 << k) else -1 for k in range(6)] for mask in pattern]
        r = [I.integer(sum(row[:3])-sum(row[3:]))*center + error_interval(9, lc.SCALE, I)
             for row in signs]
        y = sum((powers[(-k)%3]*C(nominal[0][k]+nominal[0][k+3]) for k in range(3)), C(zero))
        y_error = error_interval(2, lc.SCALE, I)
        y = y + C(y_error, y_error)
        contrast = sum((powers[k]*C(nominal[0][k]-nominal[0][k+3]) for k in range(3)), C(zero))
        contrast_error = error_interval(9, lc.SCALE, I)
        contrast = contrast + C(contrast_error, contrast_error)
        r_length = sum((v*v for v in r), zero).sqrt()

        for R in (r_length, -r_length):
            axis = [v/R for v in r]
            g0 = ((one+axis[2])/two).sqrt()
            g = [C(g0), C(axis[0], axis[1])*C(one/(two*g0))]
            # e=(X-<g|X|g>)g/K fixes the relative spinor phase.
            K = (one-axis[0]*axis[0]).sqrt()
            e = [(w+(-(C(axis[0])*v)))*C(one/K) for v,w in zip(g,g[::-1])]
            a = ((one+R)/two).sqrt()
            total = (contrast+C(axis[0])*y.conj())*C(one/(a*K))
            root = branch_sqrt(total*total + (-C(I.integer(4))*y))
            for root_sign in (root, -root):
                b = (total+root_sign)*C(one/two)
                c = (total+(-root_sign)).conj()*C(one/two)
                phi = [v for j in range(2) for v in (C(a)*g[j], b*e[j], c*e[j])]
                for index, (_,bra,_,_) in enumerate(measurements):
                    pred = abs_squared(sum((x*v for x,v in zip(bra,phi)), C(zero)))
                    box = p[index//6][index%6]
                    if pred.hi < box.lo or pred.lo > box.hi:
                        excluded += 1
                        break
                else:
                    if not any(close_to(z, phi) for z in rays):
                        raise ArithmeticError("Unclassified projected ray")
                    # Trace distance from the original state to this ray is
                    # < sqrt(.03)+2.75 eta < .2 < sin(.2038), so local rigidity applies.
                    close += 1
    if excluded + close != 8:
        raise ArithmeticError("Incomplete coverage of reconstructed spinors")
    return excluded, close


if __name__ == "__main__":
    print("Interval boxes for 7344 nondegenerate patterns:", verify_patterns())
    print("Near-diagonal patterns covered by two-support bound:", 512)
    print("One-edge orbit branches excluded / near a known ray:", verify_projected_rays())
    print("Every strictly better ray has absolute-error spread > 1 /", ETA_DEN)
