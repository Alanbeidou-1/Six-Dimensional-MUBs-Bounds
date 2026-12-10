"""Classify equioscillating sign patterns for the three canonical measurements.

A computation on [0.049, 0.0515]. The global lower bound and the analytic
computational-basis-eigenvector theorem are supplied by the accompanying note.
Uses only the Python standard library. All interval tests are rounded outward.
With --thickness 0.00005, extend the non-coordinate exclusions to probability
cubes of this radius around each nominal sign table. The exactly coordinate
cases then refer to the centers only; they require separate perturbation bounds.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

SCALE = 10**12


class Box:
    """An interval with integer endpoints in units of 1/SCALE."""
    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        if isinstance(other, int):
            return Box(self.lo + other*SCALE, self.hi + other*SCALE)
        return Box(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.lo*other, self.hi*other
            return Box(min(a,b), max(a,b))
        u = (self.lo*other.lo, self.lo*other.hi,
             self.hi*other.lo, self.hi*other.hi)
        return Box(min(u)//SCALE, -((-max(u))//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, positive_integer):
        if not isinstance(positive_integer,int) or positive_integer <= 0:
            raise ArithmeticError("A positive integer divisor is required")
        return Box(self.lo//positive_integer, -((-self.hi)//positive_integer))

    def square(self):
        val = self*self
        return Box(max(0, val.lo), val.hi)

    def misses_zero(self):
        return self.lo > 0 or self.hi < 0

    def split(self):
        mid = (self.lo+self.hi)//2
        if mid == self.lo:
            raise ArithmeticError("Failed to separate a surviving box")
        return Box(self.lo, mid), Box(mid, self.hi)


def sign_orbits():
    # k maps to l*k+m*a+n, setting a maps to A*a+B. An even set of
    # qubit-outcome swaps is encoded by the three-bit mask h.
    rows = [sum(1 << v for v in subset) for subset in combinations(range(6), 3)]
    unseen = set(product(rows, repeat=3))
    result = []
    while unseen:
        pattern = min(unseen)
        orbit = set()
        for A,B,l,m,n in product((1,-1),range(3),(1,-1),range(3),range(3)):
            for h in (0,3,5,6):
                q = [0]*3
                for a in range(3):
                    for s,k in product(range(2),range(3)):
                        if pattern[a] >> (3*s+k) & 1:
                            out = 3*(s^((h>>a)&1))+(l*k+m*a+n)%3
                            q[(A*a+B)%3] |= 1 << out
                orbit.add(tuple(q))
        if not orbit <= unseen:
            raise ArithmeticError("Overlapping sign orbits")
        unseen.difference_update(orbit)
        result.append((pattern,len(orbit)))
    return result


# Arithmetic in Z[omega], represented by u + v*omega.
PHASES = ((1,0),(0,1),(-1,-1))


def multiply(a,b):
    u,v=a
    x,y=b
    return u*x-v*y,u*y+v*x-v*y


def norm2(a):
    u,v=a
    return u*u-u*v+v*v


def pattern_data(pattern):
    n, d = [], []
    for mask in pattern:
        v=[2*((mask>>k)&1)-1 for k in range(6)]
        n.append([v[k]+v[k+3] for k in range(3)])
        d.append([v[k]-v[k+3] for k in range(3)])
    gram={}
    for i,j in product(range(3),repeat=2):
        if i==j:
            continue
        terms=[multiply((n[a][k],0),PHASES[(a*(i*i-j*j)+k*(i-j))%3])
               for a,k in product(range(3),repeat=2)]
        gram[i,j]=tuple(map(sum,zip(*terms)))
    edge=[gram[(i+1)%3,(i+2)%3] for i in range(3)]
    if sum(pair!=(0,0) for pair in edge)<=1:
        return None  # A coordinate eigenvector throughout the whole interval.
    triple=multiply(edge[0],multiply(edge[1],edge[2]))
    off=[norm2(g) for g in edge]
    # 3*(X^2+3Y^2-1)/t^2, with X=3*G_00-1, Y=G_11-G_22.
    purity=9*sum(sum(v)**2 for v in d)-4*sum(off)
    coeff=[]
    for a,k in product(range(3),repeat=2):
        terms=[multiply(g,PHASES[(a*(j*j-i*i)+(k+1)*j-k*i)%3])
               for (i,j),g in gram.items()]
        u,v=map(sum,zip(*terms))
        coeff.append((2*u-v,v))
    return n,d,purity,off,2*triple[0]-triple[1],coeff


def impossible(X,t,which_y,data,thickness=0):
    n,d,purity,off,triple,coeff=data
    t2=t.square()
    noise=Box(-thickness,thickness)
    epsilon=Box(thickness,thickness)
    # For nominal signs, |r_a| <= 6t and B <= 12t^2. Their perturbations
    # satisfy |delta r_a| <= 6 eps and ||delta G_off||_HS <= sqrt(24) eps.
    # Thus the error in 3r^2-12B is at most 468 eps (2t+eps).
    purity_error=468*noise*(2*t+epsilon)
    y2=(1+t2*purity/3+purity_error-X.square())/3
    if y2.hi<0:
        return True
    Y=Box(isqrt(max(0,y2.lo)*SCALE),isqrt(y2.hi*SCALE)+1)*which_y
    d0=(X+1)/3
    diag=[d0,(1-d0+Y)/2,(1-d0-Y)/2]
    if min(v.hi for v in diag)<0:
        return True
    # det(G)=0, since the pure six-vector consists of three qubit columns.
    det=diag[0]*diag[1]*diag[2]-t2*sum(x*b for x,b in zip(diag,off))/9
    det=det+t2*t*triple/27
    # The nominal matrix uses the actual diagonal. Its eigenvalues lie within
    # 4 eps of lambda_+, lambda_-, 0. Hence |det| <= 4 eps(1/2+4 eps)^2.
    if (det+2*noise).misses_zero():
        return True
    for a in range(3):
        q=[(1+t*3*v)/3+2*noise for v in n[a]]
        diff=[t*v+2*noise for v in d[a]]
        z=[q[k].square()-diff[k].square() for k in range(3)]
        edges=[]
        for k in range(3):
            u,v=coeff[3*a+k]
            # Conditional off-diagonal overlaps change by <= 4 eps. In this
            # real/imaginary normalization the two radii are 72 and 72/sqrt(3).
            two_abs2=((3*X+t*u+72*noise).square()
                      +3*(3*Y+t*v+42*noise).square())/162
            l=(k+1)%3
            edges.append(two_abs2-q[k]*q[l]-diff[k]*diff[l])
        # The component of each conditional Bloch vector perpendicular to
        # the measured qubit axis lives in a common two-dimensional plane.
        det=z[0]*z[1]*z[2]+2*edges[0]*edges[1]*edges[2]
        det=det-sum(z[k]*edges[(k+1)%3].square() for k in range(3))
        if det.misses_zero():
            return True
    return False


def verify(thickness=0):
    if not isinstance(thickness,int) or not 0<=thickness<=SCALE//20000:
        raise ValueError("Thickness must be a nonnegative scaled integer up to 0.00005")
    patterns=sign_orbits()
    tested=skipped=visits=0
    for pattern,size in patterns:
        data=pattern_data(pattern)
        if data is None:
            skipped+=size
            continue
        tested+=size
        stack=[(Box(-SCALE,2*SCALE),Box(49*SCALE//1000,103*SCALE//2000),s)
               for s in (1,-1)]
        while stack:
            X,t,sign=stack.pop()
            visits+=1
            if impossible(X,t,sign,data,thickness):
                continue
            if X.hi-X.lo > 12*(t.hi-t.lo):
                stack.extend((sub,t,sign) for sub in X.split())
            else:
                stack.extend((X,sub,sign) for sub in t.split())
    if tested+skipped!=8000:
        raise ArithmeticError("Incomplete sign-pattern classification")
    print("Sign-pattern orbits:",len(patterns))
    print("Excluded by conditional Gram determinant tests:",tested,"patterns")
    if thickness:
        print("Centered on sign tables with a coordinate eigenvector:",skipped,"patterns")
        print("Certified exclusion thickness for the other patterns:",Fraction(thickness,SCALE))
    else:
        print("Covered by the coordinate-eigenvector theorem:",skipped,"patterns")
    print("Checked interval boxes:",visits)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--thickness", type=Fraction, default=Fraction(0),
                        help="Probability units, between 0 and 0.00005 inclusive")
    thickness=parser.parse_args().thickness*SCALE
    if thickness.denominator!=1:
        parser.error("Thickness must be an integer multiple of 10^-12")
    verify(thickness.numerator)
