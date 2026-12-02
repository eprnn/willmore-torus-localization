"""Exact checks for the curvature cutoff and the circular comparison."""

from fractions import Fraction as F
from collections import defaultdict
from math import factorial

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

candidate = [
    [9905051, -684138, -185894, -33241, -4598, -192, 208, 123, 51, 19, 6, 2, 1],
    [-841280, -1551010, -338737, -60277, -8365, -308, 411, 241, 100, 37, 13, 4, 1],
    [-774186, -865738, -223890, -43857, -6284, -127, 395, 225, 94, 35, 12, 4, 1],
    [-377365, -428020, -128577, -27845, -4093, 47, 362, 200, 84, 31, 11, 4, 1],
    [-167486, -201878, -68447, -16173, -2387, 157, 313, 169, 71, 27, 9, 3, 1],
    [-72432, -92809, -34681, -8792, -1257, 200, 255, 136, 58, 22, 8, 3, 1],
    [-31050, -41926, -16930, -4520, -589, 195, 198, 105, 46, 18, 6, 2, 1],
    [-13246, -18660, -8002, -2202, -230, 167, 146, 78, 34, 14, 5, 2, 0],
    [-5615, -8173, -3661, -1010, -58, 130, 103, 55, 25, 10, 4, 1, 0],
    [-2349, -3501, -1610, -429, 13, 93, 69, 37, 17, 7, 3, 1, 0],
    [-952, -1441, -667, -161, 31, 61, 43, 23, 10, 4, 2, 1, 0],
    [-355, -539, -245, -47, 27, 34, 23, 12, 6, 2, 1, 0, 0],
    [-100, -151, -65, -7, 13, 13, 9, 4, 2, 1, 0, 0, 0],
]
circle = [[p] for p in [
    9971451, -712654, -704264, -334986, -142188, -58110, -23371,
    -9328, -3707, -1467, -573, -212, -62,
]]

def atan_bounds(d, count):
    partial = sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(count))
    next_term = F((-1)**count, (2*count+1)*d**(2*count+1))
    return min(partial, partial+next_term), max(partial, partial+next_term)

xlo, xhi = atan_bounds(5, 20)
ylo, yhi = atan_bounds(239, 7)
machin_lo = 16*xlo-4*yhi
machin_hi = 16*xhi-4*ylo
pi_lo = F(314159265358979323846, 10**20)
pi_hi = F(314159265358979323847, 10**20)
assert pi_lo < machin_lo <= machin_hi < pi_hi

def rounding_bounds(lo, hi, scale=10**11):
    return F((lo*scale)//1, scale), F(-((-hi*scale)//1), scale)

def trig(r, sine=False):
    sign = 1
    if sine:
        r %= 2
        if r > 1:
            r -= 1
            sign = -1
    assert 0 <= r <= 1
    x = r*pi_lo
    offset = int(sine)
    n = 16
    value = sum((-1)**j*x**(2*j+offset)/factorial(2*j+offset)
                for j in range(n))
    error = x**(2*n+offset)/factorial(2*n+offset) + pi_hi-pi_lo
    return rounding_bounds(sign*value-error, sign*value+error)

sqrt2_lo = F(1414213562373, 10**12)
sqrt2_hi = F(1414213562374, 10**12)
assert sqrt2_lo**2 < 2 < sqrt2_hi**2

def series(z, n):
    term_coefficient = value = F(1)
    for j in range(1, n+1):
        term_coefficient *= F(16*j*j-1, 16*j*j)
        value += term_coefficient*z**(2*j)
    return value

def i_bounds(z, n=20):
    lo = series(z, n)
    return 2*sqrt2_lo*lo, 2*sqrt2_hi*(lo+z**(2*n+2)/(1-z*z))

assert series(F(3, 4), 5) > F(17, 8)
assert 2*sqrt2_lo*F(17, 8) > 6
z_lo, z_hi = F(609, 1000), F(61, 100)
n_at_lo_upper, n_at_hi_lower = F(23391, 10000), F(23388, 10000)
assert ((n_at_lo_upper-1)**2-1)**2 > 1-z_lo*z_lo
assert ((n_at_hi_lower-1)**2-1)**2 < 1-z_hi*z_hi
assert n_at_lo_upper**2*i_bounds(z_lo)[1] < 24
assert n_at_hi_lower**2*i_bounds(z_hi)[0] > 24

def h(n):
    return F(1, 2) if n else F(1)

def norm_squared(poly):
    return sum(c*c*h(i)*h(j) for (i,j), c in poly.items())

def times_d(poly, a, b):
    out = defaultdict(F)
    for (i, j), c in poly.items():
        out[i,j] += c
        out[i+1,j] -= a*c/2
        out[abs(i-1),j] -= a*c/2
        out[i,j+1] -= b*c/2
        out[i,abs(j-1)] -= b*c/2
    return out

def residual_squared(coeffs, a, b, eigenvalue):
    poly = {(i,j): F(c) for i, row in enumerate(coeffs)
            for j, c in enumerate(row) if c}
    derivative = {(i,j): (2*(i*i+j*j)-1)*c
                  for (i,j), c in times_d(poly, a, b).items()}
    residual = times_d(derivative, a, b)
    for k, c in poly.items():
        residual[k] -= eigenvalue*c
    return norm_squared(residual)/norm_squared(poly)

def strip_bounds(coeffs, r):
    # Marginal after integrating over the second cosine coordinate.
    marginal = defaultdict(F)
    for i, row in enumerate(coeffs):
        for k, other in enumerate(coeffs):
            cross = sum(h(j)*c*d for j, (c,d) in enumerate(zip(row, other)))/2
            marginal[i+k] += cross
            marginal[abs(i-k)] += cross
    lo = hi = marginal[0]*(1-r)
    for k, c in marginal.items():
        if not k:
            continue
        a, b = trig(k*r, sine=True)
        endpoints = [-c*x/(k*p) for x in (a,b) for p in (pi_lo,pi_hi)]
        lo += min(endpoints)
        hi += max(endpoints)
    return lo/marginal[0], hi/marginal[0]

a, b = F(23, 34), F(7, 34)
zc = 4*a*b
assert a*a+b*b == F(1, 2) and zc == F(161,289) and zc < z_lo
eigenvalue = -F(770045, 10**6)
candidate_error = F(1, 1000)/abs(eigenvalue)
assert residual_squared(candidate, a,b,eigenvalue) < F(1, 1000)**2
r = F(7, 30)
test_mass_lo, test_mass_hi = strip_bounds(candidate, r)
assert test_mass_lo > F(8204, 10000) and test_mass_hi < F(8205, 10000)
assert test_mass_lo-candidate_error > F(819, 1000)
m = 64
th_hi = [trig(r+(1-r)*F(i,m))[1] for i in range(m)]
ph_hi = [trig(F(j,m))[1] for j in range(m)]
candidate_strip_upper = (1-r)*sum(
    rounding_bounds((1-a*x-b*y)**-2, (1-a*x-b*y)**-2)[1]
    for x in th_hi for y in ph_hi)/(m*m)
assert candidate_strip_upper < F(98,100) and i_bounds(zc)[0] > 4

a0 = F(707106781187, 10**12)
da = F(1, 10**12)
assert (a0-da)**2 < F(1, 2) < (a0+da)**2
eigenvalue = -F(758829, 10**6)
# Both D operators have norm <2. The middle diagonal has norm
# <=4*13^2 on the Fourier support of Dv. Perturbing both D factors
# changes the normalized residual by at most 4*(4*13^2)*da.
circle_error = (F(48, 10**5)+4*(4*13**2)*da)/abs(eigenvalue)
assert residual_squared(circle, a0, 0, eigenvalue) < F(48,10**5)**2
r = F(1, 4)
test_mass_lo, test_mass_hi = strip_bounds(circle, r)
assert test_mass_lo > F(8055, 10000) and test_mass_hi < F(8056, 10000)
assert test_mass_hi+circle_error < F(807, 1000)
th_lo = [trig(r+(1-r)*F(i+1,m))[0] for i in range(m)]
circle_strip_lower = (1-r)*sum(
    rounding_bounds((1-a0*x+da)**-2, (1-a0*x+da)**-2)[0]
    for x in th_lo)/m
assert circle_strip_lower > F(3,4) > sqrt2_hi/2
print("Exact checks passed: cutoff (0.609, 0.610), candidate probability > 0.819, circular optimum < 0.807.")
