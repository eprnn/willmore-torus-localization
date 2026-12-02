#!/usr/bin/env python3
"""Certify a negative r derivative on the terminal Clifford-torus interval."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
from pathlib import Path
import sys
import numpy as np


if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

SOURCE = Path(__file__).resolve().with_name("verify_exclusion.py")
assert sha256(SOURCE.read_bytes()).hexdigest() == "90cb92579bb53439e5ea19399b5fd0a5be07616db11ff416a72ca3feb9efd62c"
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("exclusion_certificate", SOURCE)
endpoint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(endpoint)
c = endpoint.c

LEFT = F(2328139,10000000)
RIGHT = F(4659,20000)
WITNESS_MASS = F(910532460,10**9)


def deriv_pole(r):
    den = (1+r*r)**2
    return (1-2*r-r*r)/den, -(1+2*r-r*r)/den


def area_log_drop(left,right):
    """Lower bound on -I'(r)/I(r)."""
    z_low,z_high = endpoint.z_of(right),endpoint.z_of(left)
    assert 0 < z_low <= z_high < 1
    k = total = F(1)
    first = F(0)
    for j in range(1,25):
        k *= 1-F(1,16*j*j)
        total += k*z_high**(2*j)
        first += 2*j*k*z_low**(2*j-1)
    total += z_high**50/(1-z_high*z_high)
    return 16*left*(1-right**2)/(1+right**2)**3 * first/total


def sqrtlo(x):
    return max(F(0), c.upper_sqrt(x,50)-F(2,1 << 50))


def sqrtup(x):
    return c.upper_sqrt(x,50)


def residual_in_box(error,first,second,radius):
    da,db = radius/2,3*radius/2
    return error+da*first[0]+db*first[1]+(da+db)**2*second


def mass_floor(order,bits):
    """Uniform mass lower bound using the certified near-cap witness."""
    r = endpoint.WITNESS
    a,b = c.pole(r)
    v = c.ritz(order,a,b,1 << bits)
    beta,err,first,second = c.spectral(v,a,b,order,50)
    radius = max(r-LEFT,RIGHT-r)
    rho = 20*radius
    err_uniform = residual_in_box(err,first,second,radius)
    mass = ((1-rho)/(1+rho))**2*WITNESS_MASS-(err_uniform+err)/beta
    assert mass > F(1,2)
    return mass


def cos_times(v,aa,bb):
    return c.add((aa,c.shift(v,0)),(bb,c.shift(v,1)))


def projected_derivative_bound(v,a,b,ap,bp,norm,eta,lg,g2,radius):
    """Bound the ground-complement norm of L'(r)f at every r in the box."""
    dv = c.times_d(v,a,b)
    dprime = cos_times(v,-ap,-bp)
    lpv = c.add((1,cos_times(c.middle(dv),-ap,-bp)),
                 (1,c.times_d(c.middle(dprime),a,b)))
    lp_norm2 = c.inner(lpv,lpv)/norm
    projected = sqrtup(lp_norm2-(c.inner(v,lpv)/norm)**2)
    # D' variation coefficients are at most 5*rho_param. D variation
    # coefficients are at most rho_param/2 and 3*rho_param/2.
    variation = F(0)
    for axis,weight in ((0,F(1,2)),(1,F(3,2))):
        shifted = c.middle(c.shift(v,axis))
        first = c.add((1,c.shift(c.middle(dv),axis)),
                      (1,c.times_d(shifted,a,b)))
        second = c.add((1,c.shift(c.middle(dprime),axis)),
                       (1,cos_times(shifted,-ap,-bp)))
        variation += radius*(5*sqrtup(c.inner(first,first)/norm)
                             +weight*sqrtup(c.inner(second,second)/norm))
    degrees = max(max(i,j) for i,j in v)
    variation += 160*(degrees+1)**2*radius**2
    # With g=f-v_unit, form identity gives
    # 2||grad(Dg)||^2 <= ||g|| ||Lg|| + 4||g||^2.
    grad = sqrtup((g2*lg+4*g2*g2)/2)
    graph = 40*lg+28*grad+36*g2
    return projected+variation+graph+eta*sqrtup(lp_norm2)


def cells(a,b,ap,bp,radius,i_lo,i_hi,grid,scale_bits=23):
    """Pointwise physical density and D'/D bounds on folded angular cells."""
    G = 1 << scale_bits
    M = 1 << 20
    cos = c.cos_matrix(grid,1,scale_bits)[1]
    lo,hi = cos[1:]-2,cos[:-1]+2
    A,B = c.floor(a*G),c.floor(b*G)
    assert A>=0 and B>=0
    delta = c.ceil(2*radius*G)+2
    d_lo = G-(-((-A*hi)//G))[:,None]-(-((-B*hi)//G))[None,:]-delta
    d_hi = G-(A*lo//G)[:,None]-(B*lo//G)[None,:]+delta
    assert np.min(d_lo)>0

    P,Q = c.floor(-ap*G),c.floor(-bp*G)
    assert P<0 and Q>0
    delta_deriv = c.ceil(10*radius*G)+2
    p_hi = -((-P*lo)//G)
    q_hi = -((-Q*hi)//G)
    num_hi = p_hi[:,None]+q_hi[None,:]+delta_deriv
    divisor = np.where(num_hi>=0,d_lo,d_hi)
    m_hi = -((-num_hi*M)//divisor)

    il,iu = c.floor(i_lo*G),c.ceil(i_hi*G)
    numerator = M*G**3
    area_low = c.arr_cast(numerator//(iu*d_hi.astype(object)**2))
    area_high = c.arr_cast(-((-numerator)//(il*d_lo.astype(object)**2)))
    max_area = int(np.max(area_high))
    max_m = int(np.max(np.abs(m_hi)))
    if max_area*max(1,max_m)*grid*grid > c.INT_MAX:
        area_low = area_low.astype(object)
        area_high = area_high.astype(object)
        m_hi = m_hi.astype(object)
    return area_low,area_high,m_hi,M


def certify_box(left,right,order,grid,bits,threshold_low,threshold_high,mass):
    r,radius = (left+right)/2,(right-left)/2
    a,b = c.pole(r)
    ap,bp = deriv_pole(r)
    assert a>0 and b>0
    d_min = 1-a-b
    rho = 2*radius/d_min
    assert rho < 1 and d_min > F(1,10)
    v = c.ritz(order,a,b,1 << bits)
    norm = c.inner(v,v)
    beta,error,first,second = c.spectral(v,a,b,order,50)
    residual = residual_in_box(error,first,second,radius)
    eta = residual/beta
    assert eta < F(1,50)
    g2,lg = F(3,2)*eta,residual+eta*eta
    # Fourier L2 -> Linfinity norm of A^{-1} is below 5/2.
    u_error = 25*lg

    u = c.times_d(v,a,b)
    lead = max(map(abs,u.values()))
    p,_,_,p_error,_ = c.sample(u,a,b,grid,order+1,26,19)
    low = np.minimum.reduce([p[:-1,:-1],p[1:,:-1],p[:-1,1:],p[1:,1:]])
    high = np.maximum.reduce([p[:-1,:-1],p[1:,:-1],p[:-1,1:],p[1:,1:]])
    i_lo = endpoint.area_bounds(endpoint.z_of(right))[0]
    i_hi = endpoint.area_bounds(endpoint.z_of(left))[1]
    area_low,area_high,m_high,M = cells(a,b,ap,bp,radius,i_lo,i_hi,grid)
    phys = M*grid*grid

    def certain(t):
        amplitude = (sqrtup(t/i_lo)+u_error)/(1-rho)
        cut = norm*amplitude**2/lead**2+p_error
        return low > c.floor(cut*(1 << 19))

    def possible(t):
        amplitude = max(F(0),sqrtlo(t/i_hi)-u_error)/(1+rho)
        cut = norm*amplitude**2/lead**2-p_error
        return high >= c.ceil(cut*(1 << 19))

    above_lo = F(int(area_low[certain(threshold_low)].sum()),phys)
    above_hi = F(int(area_high[possible(threshold_high)].sum()),phys)
    if not (above_lo > F(1,4) > above_hi):
        return None,(above_lo,above_hi,residual,u_error)
    inside,cover = certain(threshold_high),possible(threshold_low)
    assert np.all(~inside | cover)
    integrated = np.where(m_high>=0,m_high*area_high,m_high*area_low)
    upper_m = F(int(integrated[inside].sum())+
                int(np.maximum(integrated[cover & ~inside],0).sum()),phys*M)
    drift = area_log_drop(left,right)/4-2*upper_m
    assert drift>0
    area_contribution = threshold_low*drift
    norm_projected = projected_derivative_bound(v,a,b,ap,bp,norm,eta,lg,g2,radius)
    eig_contribution = 2*sqrtup(mass*(1-mass))*norm_projected/F(3,4)
    derivative_upper = eig_contribution-area_contribution
    return derivative_upper,(above_lo,above_hi,residual,u_error,upper_m,
                             area_contribution,eig_contribution,norm_projected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--boxes",type=int,default=8)
    parser.add_argument("--order",type=int,default=28)
    parser.add_argument("--grid",type=int,default=256)
    parser.add_argument("--bits",type=int,default=34)
    parser.add_argument("--low",type=F,default=F(7,10))
    parser.add_argument("--high",type=F,default=F(17,20))
    parser.add_argument("--cap-value",action="store_true")
    args = parser.parse_args()
    assert c.curvature_sign(LEFT)==1 and c.curvature_sign(RIGHT)==-1
    mass = mass_floor(args.order,args.bits)
    print("uniform mass lower",c.print_bound(mass,9,c.floor),flush=True)
    bounds = []
    for j in range(args.boxes):
        l = LEFT+(RIGHT-LEFT)*F(j,args.boxes)
        h = LEFT+(RIGHT-LEFT)*F(j+1,args.boxes)
        result,details = certify_box(l,h,args.order,args.grid,args.bits,args.low,args.high,mass)
        print(j, "dP/dr upper",float(result) if result is not None else "threshold unresolved",
              [float(x) for x in details],flush=True)
        if result is None or result >= 0:
            raise SystemExit(1)
        bounds.append(result)
    r_derivative_up = max(bounds)
    z_prime_abs_upper = 16*RIGHT*(1-LEFT**2)/(1+LEFT**2)**3
    print("dP/dr upper (rounded upward)", "-"+c.print_bound(-r_derivative_up,9,c.floor))
    print("dP/dz lower (rounded downward)",c.print_bound(-r_derivative_up/z_prime_abs_upper,9,c.floor))
    print("STRICT CAP MONOTONICITY VERIFIED",flush=True)
    if args.cap_value:
        cap_lo,cap_hi,_,_ = c.endpoint_boxes(31)
        assert LEFT < cap_lo < cap_hi < RIGHT
        assert c.curvature_sign(cap_lo)==1 and c.curvature_sign(cap_hi)==-1
        calc = endpoint.EndpointCalculator(28,2048,30,20,False)
        lo,hi = calc.lower(cap_hi),calc.upper(cap_lo,cap_hi)
        assert lo <= hi
        print("optimal P in ["+c.print_bound(lo,9,c.floor)+", "+
              c.print_bound(hi,9)+"]",flush=True)


if __name__ == "__main__":
    main()
