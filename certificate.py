#!/usr/bin/env python3
"""Global concentration certificate for the proposed Physics Commons problem in issue #2.

NumPy proposes eigenvectors and an LP pivot. Rational and integer checks
certify all reported bounds. --rational-ritz supplies a pure rational proposal.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import heapq
import sys
from math import isqrt, factorial, lcm
import numpy as np


INT_MAX = (1 << 63) - 1
LOW, HIGH = F(23, 100), F(5, 12)


def floor(x):
    return x.numerator // x.denominator if isinstance(x, F) else int(x)


def ceil(x):
    return -floor(-x)


def upper_sqrt(x, bits=35):
    scale = 1 << bits
    return F(isqrt(ceil(x*scale*scale))+1, scale)


def atan_bounds(d, bits):
    value, k = F(0), 0
    while True:
        term = F((-1)**k, (2*k+1)*d**(2*k+1))
        if abs(term) < F(1, 1 << bits):
            return min(value, value+term), max(value, value+term)
        value += term
        k += 1


@lru_cache(maxsize=None)
def pi_bounds(bits):
    a, b = atan_bounds(5, bits+6)
    c, d = atan_bounds(239, bits+6)
    return 16*a-4*d, 16*b-4*c


def pole(r):
    return (1-r*r+2*r)/(2*(1+r*r)), (1-r*r-2*r)/(2*(1+r*r))


def curvature_sign(r):
    """Sign of curvature squared minus 4, using rational series bounds."""
    a, b = pole(r)
    if a < b or b < 0:
        raise ValueError("curvature_sign requires r below the circular pole")
    z = 4*a*b
    c = total = F(1)
    n = 0
    while True:
        digits = max(8, n)
        sqrt2_upper = upper_sqrt(F(2), digits)
        sqrt2_lower = sqrt2_upper-F(2, 1 << digits)
        factor = 2*(1+2*a)**2
        tail = z**(2*n+2)/(1-z*z)
        if factor*sqrt2_lower*total > 24:
            return 1
        if factor*sqrt2_upper*(total+tail) < 24:
            return -1
        n += 1
        c *= F(16*n*n-1, 16*n*n)
        total += c*z**(2*n)


def endpoint_boxes(bits):
    """Enclose both endpoints by dyadic subdivision, with exact comparisons."""
    a, b = F(23, 100), F(1, 4)
    assert curvature_sign(a) == 1 and curvature_sign(b) == -1
    for _ in range(bits):
        # Using two interior choices allows progress even if one is exactly a root.
        left, right = (2*a+b)/3, (a+2*b)/3
        # A finite term limit reports ambiguity instead of waiting at a zero.
        for limit in (8, 16, 32, 64, 128, 256, 512, 1024):
            signs = [curvature_sign_limited(r, limit) for r in (left, right)]
            if 1 in signs or -1 in signs:
                break
        else:
            # At any finite requested level, sufficiently many terms must work.
            limit = 2048
            while not any(signs):
                signs = [curvature_sign_limited(r, limit) for r in (left, right)]
                limit *= 2
        if signs[1] == 1:
            a = right
        elif signs[0] == -1:
            b = left
        elif signs == [1, -1]:
            a, b = left, right
        elif signs[0] == 1:
            a = left
        else:
            b = right
    c = F(isqrt(2 << (2*bits)), 1 << bits)-1
    d = c+F(1, 1 << bits)
    assert (c+1)**2 < 2 < (d+1)**2
    assert a < b < c < d
    return a, b, c, d


def curvature_sign_limited(r, n):
    a, b = pole(r)
    z = 4*a*b
    c = total = F(1)
    for j in range(1, n+1):
        c *= F(16*j*j-1, 16*j*j)
        total += c*z**(2*j)
    s = upper_sqrt(F(2), 2*n)
    factor = 2*(1+2*a)**2
    if factor*(s-F(2, 1 << (2*n)))*total > 24:
        return 1
    if factor*s*(total+z**(2*n+2)/(1-z*z)) < 24:
        return -1
    return 0


def shift(poly, axis):
    """Multiply by cos(theta) or cos(phi) in an unnormalized cosine basis."""
    out = defaultdict(F)
    for (i, j), c in poly.items():
        if axis == 0:
            out[i+1, j] += c/2
            out[abs(i-1), j] += c/2
        else:
            out[i, j+1] += c/2
            out[i, abs(j-1)] += c/2
    return dict(out)


def add(*terms):
    out = defaultdict(F)
    for scale, poly in terms:
        for index, c in poly.items():
            out[index] += scale*c
    return {k: v for k, v in out.items() if v}


def times_d(poly, a, b):
    return add((1, poly), (-a, shift(poly, 0)), (-b, shift(poly, 1)))


def middle(poly):
    return {(i, j): (2*(i*i+j*j)-1)*c for (i, j), c in poly.items()}


def inner(v, w):
    return sum(c*w.get((i, j), 0)*F(1, (1+(i>0))*(1+(j>0)))
               for (i, j), c in v.items())


@lru_cache(maxsize=None)
def ritz_arrays(n):
    length = n+3
    eye = np.eye(length)
    cosine = np.diag(np.full(length-1, .5), k=1)
    cosine[0, 1] = 2**-.5
    cosine += cosine.T
    i = np.arange(length*length).reshape(length, length)[:-2, :-2].ravel()
    diag = 2*np.arange(length)[:, None]**2+2*np.arange(length)[None, :]**2-1
    return np.eye(length*length)[:, i], np.kron(cosine, eye)[:, i], \
        np.kron(eye, cosine)[:, i], diag.ravel()


def ritz(n, a, b, scale):
    eye, c, s, diag = ritz_arrays(n)
    d = eye-float(a)*c-float(b)*s
    values, vectors = np.linalg.eigh(d.T @ (diag[:, None]*d))
    v = vectors[:, 0].reshape(n+1, n+1).copy()
    v[1:, :] *= 2**.5
    v[:, 1:] *= 2**.5
    coeffs = np.rint(v*scale).astype(object)
    return {(i, j): F(int(coeffs[i, j])) for i in range(n+1)
            for j in range(n+1) if coeffs[i, j]}


def rational_ritz(n, a, b, scale):
    """Exact Chebyshev-filter iteration with a verified Ritz residual."""
    den = lcm(a.denominator, b.denominator)
    a_num, b_num = int(a*den), int(b*den)
    d_den = 2*den
    spectral_ceiling = 16*(n+1)**2
    j_den = d_den*d_den*spectral_ceiling
    accuracy = F(1, max(8, n)**8)

    def d_num(poly):
        out = defaultdict(int)
        for (i, j), c in poly.items():
            out[i, j] += d_den*c
            out[i+1, j] -= a_num*c
            out[abs(i-1), j] -= a_num*c
            out[i, j+1] -= b_num*c
            out[i, abs(j-1)] -= b_num*c
        return out

    def l_num(poly):
        return {k: c for k, c in d_num(middle(d_num(poly))).items()
                if c and k[0] <= n and k[1] <= n}

    prev, v = {}, {(0, 0): 1}
    degree = 0
    while True:
        lv = l_num(v)
        if degree % 16 == 0:
            # Remove the large common scale before rational residual arithmetic.
            lead = max(map(abs, v.values()))
            pp = {k: F(c, lead) for k, c in v.items()}
            ll = {k: F(c, lead*d_den*d_den) for k, c in lv.items()}
            nrm = inner(pp, pp)
            eigenvalue = inner(pp, ll)/nrm
            error = add((1, ll), (-eigenvalue, pp))
            if eigenvalue < 0 and inner(error, error) < accuracy**2*nrm:
                return {k: F(floor(c*scale+F(1, 2))) for k, c in pp.items()
                        if floor(c*scale+F(1, 2))}
        factor = 1 if degree == 0 else 2
        keys = set(v) | set(lv) | set(prev)
        updated = {k: factor*(j_den*v.get(k, 0)-2*lv.get(k, 0))
                      -j_den*j_den*prev.get(k, 0) for k in keys}
        prev, v = v, {k: c for k, c in updated.items() if c}
        degree += 1

def spectral(poly, a, b, n, bits):
    norm = inner(poly, poly)
    ad = middle(times_d(poly, a, b))
    lv = times_d(ad, a, b)
    lam = inner(poly, lv)/norm
    assert lam < -F(1, 2)
    res = add((1, lv), (-lam, poly))
    first = []
    for axis in (0, 1):
        derivative = add((1, shift(ad, axis)),
                         (1, times_d(middle(shift(poly, axis)), a, b)))
        first.append(upper_sqrt(inner(derivative, derivative)/norm, bits))
    return (-lam, upper_sqrt(inner(res, res)/norm, bits), first,
            4*(n+1)**2)


def arr_cast(x):
    """Use machine integers only when every entry fits."""
    if isinstance(x, np.ndarray) and x.dtype == np.int64:
        return x
    values = np.asarray(x, dtype=object)
    if max(abs(int(value)) for value in values.flat) <= INT_MAX:
        return values.astype(np.int64)
    return values


def safe(x, upper):
    return x if upper <= INT_MAX else x.astype(object)



@lru_cache(maxsize=None)
def cos_matrix(m, n, grid_bits):
    scale = 1 << grid_bits
    pilo, pihi = pi_bounds(grid_bits+4)
    cosines = []
    for j in range(m+1):
        x = pilo*j/m
        value = F(0)
        k = 0
        while True:
            term = (-1)**k*x**(2*k)/factorial(2*k)
            if k >= 3 and abs(term) < F(1, 4*scale):
                break
            value += term
            k += 1
        assert pihi-pilo < F(1, 4*scale)
        cosines.append(max(-scale, min(scale, floor(scale*value))))
    a = arr_cast(cosines)
    index_dtype = np.int64 if max(m*(n+1), 2*m) <= INT_MAX else object
    k = np.arange(n+1, dtype=index_dtype)[:, None]
    j = np.arange(m+1, dtype=index_dtype)[None, :]
    idx = np.abs((k*j+m) % (2*m)-m)
    # Reduction gives indices between 0 and m, within the allocated array.
    return a[idx.astype(np.intp, copy=False)]


def sample(poly, a, b, m, n, grid_bits, mass_bits):
    """Return rounded mass arrays and rigorous interpolation errors."""
    grid = 1 << grid_bits
    mass = 1 << mass_bits
    basis = cos_matrix(m, n, grid_bits)
    norm = inner(poly, poly)
    # Choose a rational overall scale so the largest coefficient stays near 1.
    lead = max(abs(c) for c in poly.values())
    coeffs = {k: c/lead for k, c in poly.items()}
    norm /= lead**2
    rounded = np.array([[floor(coeffs.get((i, j), F(0))*grid)
                         for j in range(n+1)] for i in range(n+1)], dtype=object)
    coeff_sum = int(sum(map(abs, rounded.flat)))
    if coeff_sum*grid+(n+1)*grid <= INT_MAX:
        rounded = rounded.astype(np.int64)
    else:
        basis = basis.astype(object)
    # The first floor applies separately to each intermediate coefficient.
    amp = (((basis.T @ rounded)//grid) @ basis)//grid
    amp_max = int(np.max(np.abs(amp)))
    if mass_bits <= 2*grid_bits:
        amp_sq = safe(amp, amp_max**2)**2
        p = amp_sq//(1 << (2*grid_bits-mass_bits))
    else:
        amp_sq = safe(amp, amp_max**2*mass)**2
        p = amp_sq*(1 << (mass_bits-2*grid_bits))
    p = arr_cast(p)
    # Each cosine has error <=2/grid. The replacement of the coefficient
    # array, the two floor operations, and the product of two cosines give:
    v_error = F((n+1)**2+n+2, grid)+F(4*coeff_sum, grid**2)+F(4*coeff_sum, grid**3)
    v0 = sum(map(abs, coeffs.values()))
    v_deriv = [(sum(abs(c)*i**k for (i, j), c in coeffs.items()),
                sum(abs(c)*j**k for (i, j), c in coeffs.items())) for k in (1, 2)]
    d2 = 2*(sum(x*x for x in v_deriv[0])+v0*sum(v_deriv[1]))
    pihi = pi_bounds(grid_bits+4)[1]
    h = pihi/m
    p_error = (2*v0+v_error)*v_error+F(1, mass)+h*h*d2/8
    ca = floor(a*grid)
    cb = floor(b*grid)
    x = basis[1]
    x = safe(x, 2*grid*grid)
    d = grid-(ca*x[:, None]//grid)-(cb*x[None, :]//grid)
    assert int(np.min(d)) > 0
    d = safe(d, max(mass*grid*grid, int(np.max(d))**2))
    w = arr_cast((mass*grid*grid)//(d*d))
    assert int(np.min(w)) > 0
    # Sample denominator error <= (2*(|a|+|b|)+4)/grid <6/grid.
    d_rel = F(60, grid)
    site_rel = (1-d_rel)**-2-1+F(4, mass)
    # w'' <= w_max,cell*(6(a^2+b^2)/.1^2+2(|a|+|b|)/.1).
    # w_max,cell / w(x) <= (1+9h)^2.
    interp_rel = h*h*318*(1+9*h)**2/8
    w_rel = interp_rel+site_rel*(1+interp_rel)
    return p, w, norm, p_error, w_rel


def grid_measures(p, w, cells):
    m = p.shape[0]-1
    p = safe(p, int(np.max(p))*4*(m+1)**2)
    w = safe(w, int(np.max(w))*4*(m+1)**2)
    if cells:
        def transform(v):
            return v[:-1, :-1]+v[:-1, 1:]+v[1:, :-1]+v[1:, 1:]
    else:
        f = np.full(m+1, 2, dtype=np.int64)
        f[[0, -1]] = 1
        def transform(v):
            return v*f[:, None]*f[None, :]
    return transform(p).ravel(), transform(w).ravel(), 4*m*m


def lp_bounds(p, w, q):
    """Rigorous primal and dual values. Floating sorting only selects a pivot."""
    total_w = int(np.sum(w))
    total_p = int(np.sum(p))
    if q <= 0:
        return F(0), F(0)
    if q >= 1:
        return F(total_p), F(total_p)
    budget = q*total_w
    float_safe = max(int(np.max(p)), int(np.max(w))).bit_length() < 1020
    if float_safe:
        order = np.argsort(np.asarray(p, dtype=float)/np.asarray(w, dtype=float))[::-1]
    for exact in ((False, True) if float_safe else (True,)):
        if exact:
            order = np.array(sorted(range(len(p)),
                                    key=lambda i: F(int(p[i]), int(w[i])),
                                    reverse=True))
        cum = np.cumsum(w[order])
        i = int(np.searchsorted(cum, ceil(budget)))
        boundary = int(order[i])
        pv, wv = int(p[boundary]), int(w[boundary])
        used = int(cum[i-1]) if i else 0
        primal = int(np.sum(p[order[:i]]))+(budget-used)*F(pv, wv)
        vmax = max(int(np.max(p))*wv+int(np.max(w))*pv, total_p*wv)
        diff = safe(p, vmax)*wv-safe(w, vmax)*pv
        dual = (budget*pv+int(np.maximum(diff, 0).sum()))/wv
        assert primal <= dual
        if dual-primal <= 1:
            return primal, dual
    raise ArithmeticError("exact ratio order disagrees with primal/dual certificate")


class Calculator:
    def __init__(self, n, m, bits, mass_bits, rational):
        self.n, self.m, self.bits, self.mass_bits = n, m, bits, mass_bits
        self.rational = rational

    @lru_cache(maxsize=None)
    def data(self, r):
        assert LOW <= r <= HIGH
        a, b = pole(r)
        assert abs(a)+abs(b) < F(9, 10) and a*a+b*b == F(1, 2)
        n, m, bits = self.n, self.m, self.bits
        proposal = rational_ritz if self.rational else ritz
        v = proposal(n, a, b, 1 << bits)
        beta, error, first, second = spectral(v, a, b, n, bits+10)
        p, w, norm, p_error, w_error = sample(v, a, b, m, n, bits, self.mass_bits)
        if w_error >= 1:
            raise ValueError("increase grid size or precision")
        return beta, error, first, second, p, w, norm, p_error, w_error

    def upper(self, left, right):
        center = (left+right)/2
        beta, error, first, second, p, w, norm, p_error, w_error = self.data(center)
        radius = (right-left)/2
        # |a'|<1/2 and |b'|<3/2 throughout [23/100, 5/12].
        da, db = radius/2, 3*radius/2
        residual = error+da*first[0]+db*first[1]+(da+db)**2*second
        r = 10*(da+db)
        if r >= 1:
            return F(1)
        q = F(1, 4)*((1+r)/(1-r))**2*(1+w_error)/(1-w_error)
        if residual/beta >= F(1, 4) or q >= 1:
            return F(1)
        pp, ww, denom = grid_measures(p, w, False)
        _, u = lp_bounds(pp, ww, q)
        return min(F(1), (u/(denom*(1 << self.mass_bits))+p_error)/norm+residual/beta)

    def lower(self, center):
        beta, error, _, _, p, w, norm, p_error, w_error = self.data(center)
        q = F(1, 4)*(1-w_error)/(1+w_error)
        pp, ww, denom = grid_measures(p, w, True)
        ell, _ = lp_bounds(pp, ww, q)
        return max(F(0), (ell/(denom*(1 << self.mass_bits))-p_error)/norm-error/beta)


def print_bound(x, digits=6, rounding=ceil):
    units = rounding(x*10**digits)
    whole, frac = divmod(units, 10**digits)
    return f"{whole}.{frac:0{digits}d}"


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", type=int, default=14)
    parser.add_argument("--grid", type=int, default=256)
    parser.add_argument("--bits", type=int, default=20)
    parser.add_argument("--mass-bits", type=int)
    parser.add_argument("--lower-samples", type=int, default=0)
    parser.add_argument("--level", type=int, help="run a guaranteed-convergent production level")
    parser.add_argument("--digits", type=int, default=6)
    parser.add_argument("--endpoint-bits", type=int, default=20)
    parser.add_argument("--splits", type=int, default=128)
    parser.add_argument("--rational-ritz", action="store_true")
    args = parser.parse_args()
    if args.level is not None:
        assert args.level >= 0
        if args.level in (0, 1, 2):
            settings = ((12, 128, 19, 19, 16), (14, 256, 21, 21, 128),
                        (16, 512, 22, 18, 192))
            args.basis, args.grid, args.bits, args.mass_bits, args.splits = settings[args.level]
        else:
            n = args.level+8
            args.basis, args.grid, args.bits = n, (n+1)**2, n+16
            args.mass_bits, args.endpoint_bits = n+16, n+16
            args.splits = 2*(1 << ((n+1)**3).bit_length())-1
            args.lower_samples, args.rational_ritz = n, True
            args.digits = max(args.digits, args.level)
    if args.mass_bits is None:
        args.mass_bits = args.bits
    assert args.basis >= 1 and args.grid >= 80 and min(args.bits, args.mass_bits) >= 16
    calc = Calculator(args.basis, args.grid, args.bits, args.mass_bits, args.rational_ritz)
    left, first_feasible, last_feasible, right = endpoint_boxes(args.endpoint_bits)
    lower = calc.lower(first_feasible)
    lower_at = first_feasible
    for j in range(1, args.lower_samples+1):
        center = first_feasible+(last_feasible-first_feasible)*F(j, args.lower_samples)
        test = calc.lower(center)
        if test > lower:
            lower, lower_at = test, center
        calc.data.cache_clear()
    queue = [(-calc.upper(left, right), left, right)]
    points = 1
    for _ in range(args.splits):
        neg_parent_upper, lo, hi = heapq.heappop(queue)
        parent_upper = -neg_parent_upper
        mid = (lo+hi)/2
        if first_feasible <= mid <= last_feasible:
            test = calc.lower(mid)
            if test > lower:
                lower, lower_at = test, mid
        for a, b in ((lo, mid), (mid, hi)):
            child_upper = min(parent_upper, calc.upper(a, b))
            heapq.heappush(queue, (-child_upper, a, b))
            points += 1
        assert -queue[0][0] <= parent_upper
        # Each center is used for one box, and the parent center may be reused.
        # Release large spatial arrays at known-safe boundaries.
        if calc.data.cache_info().currsize > 8:
            calc.data.cache_clear()
    upper = -queue[0][0]
    assert lower <= upper
    print(f"basis={args.basis} grid={args.grid} bits={args.bits} mass_bits={args.mass_bits} boxes={len(queue)}")
    print(f"lower {print_bound(lower, args.digits, floor)} at r={lower_at}")
    print(f"upper {print_bound(upper, args.digits)}")
    print(f"parameter enclosure [{print_bound(left, 9, floor)}, {print_bound(right, 9)}]")
    print(f"verified {points} box bounds")


if __name__ == "__main__":
    main()
