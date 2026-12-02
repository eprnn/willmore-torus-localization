#!/usr/bin/env python3
"""Certify a restricted parameter interval cannot contain a maximizing torus."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import importlib.util
from pathlib import Path
import sys


if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

CHECKER_DIGEST = "df9d091378fc4bc98bdceed4ebc80dce3089a573eb10517b9fe9f8d6d2681420"
SOURCE = Path(__file__).resolve().with_name("certificate.py")
assert sha256(SOURCE.read_bytes()).hexdigest() == CHECKER_DIGEST
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("global_certificate", SOURCE)
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)


def z_of(r):
    a, b = c.pole(r)
    return 4*a*b


@lru_cache(maxsize=1024)
def area_bounds(z):
    """Enclose the unnormalized angular area I=mean D^-2."""
    z2 = z*z
    coef = total = F(1)
    for j in range(1, 25):
        coef *= 1-F(1, 16*j*j)
        total += coef*z2**j
    tail = z2**25/(1-z2)
    sqrt2_upper = c.upper_sqrt(F(2), 60)
    sqrt2_lower = sqrt2_upper-F(2, 1 << 60)
    return 2*sqrt2_lower*total, 2*sqrt2_upper*(total+tail)


def curvature_bounds(r):
    a,_ = c.pole(r)
    lo,hi = area_bounds(z_of(r))
    factor = (1+2*a)**2/6
    precision = 80
    return (c.upper_sqrt(factor*lo,precision)-F(2,1 << precision),
            c.upper_sqrt(factor*hi,precision))


class EndpointCalculator(c.Calculator):
    @lru_cache(maxsize=1)
    def data(self, r):
        a,b = c.pole(r)
        s = abs(a)+abs(b)
        assert c.LOW <= r <= c.HIGH and s < F(9,10) and a*a+b*b == F(1,2)
        d_min = 1-s
        n,m,bits,mb = self.n,self.m,self.bits,self.mass_bits
        v = c.ritz(n,a,b,1 << bits)
        beta,error,first,second = c.spectral(v,a,b,n,bits+10)
        p,w,norm,p_error,_ = c.sample(v,a,b,m,n,bits,mb)

        # The weights in c.sample have denominator error <= 6/2**bits.
        # The sharper second derivative bound accounts for sin(theta)=0
        # at the closest pole instead of treating |sin(theta)| as 1 there.
        rel_d = F(6,1 << bits)/d_min
        site = (1-rel_d)**-2-1+F(4,1 << mb)
        h = c.pi_bounds(bits+4)[1]/m
        interp = h*h/8*(5*s/d_min)*(1+s*h/d_min)**2
        eta = (1+site)*(1+interp)-1
        assert eta < 1
        return beta,error,first,second,p,w,norm,p_error,eta,d_min

    def upper(self,left,right):
        r = (left+right)/2
        beta,error,first,second,p,w,norm,p_error,eta,d_min = self.data(r)
        radius = (right-left)/2
        da,db = radius/2,3*radius/2
        residual = error+da*first[0]+db*first[1]+(da+db)**2*second
        rho = (da+db)/d_min
        if residual/beta >= F(1,4) or rho >= 1:
            return F(1)
        pp,ww,denom = c.grid_measures(p,w,False)
        scale = denom*(1 << self.mass_bits)
        interp_area = F(int(ww.sum()),scale)
        _, actual_area = area_bounds(max(abs(z_of(left)),abs(z_of(right))))
        q = (1+eta)*(1+rho)**2*actual_area/(4*interp_area)
        if q >= 1:
            return F(1)
        _,u = c.lp_bounds(pp,ww,q)
        return min(F(1),(u/scale+p_error)/norm+residual/beta)

    def lower(self,r):
        beta,error,_,_,p,w,norm,p_error,eta,_ = self.data(r)
        pp,ww,denom = c.grid_measures(p,w,True)
        scale = denom*(1 << self.mass_bits)
        interp_area = F(int(ww.sum()),scale)
        actual_area,_ = area_bounds(z_of(r))
        q = (1-eta)*actual_area/(4*interp_area)
        ell,_ = c.lp_bounds(pp,ww,q)
        return max(F(0),(ell/scale-p_error)/norm-error/beta)


CONFIGS = ((12,128,20,18), (16,384,22,18), (20,768,24,18), (24,1536,27,19))
WIDTHS = (F(1,4096), F(1,32768), F(1,131072), F(1,4194304))
WITNESS = F(116407,500000)


def box_proof(left,right,threshold,last_stage,limit):
    solvers = [EndpointCalculator(*config,False) for config in CONFIGS[:last_stage+1]]
    count = Counter()
    stack = [(left,right,0,F(1))]
    leaves = []
    failed = []
    while stack and sum(count.values()) < limit:
        a,b,stage,parent_upper = stack.pop()
        upper = min(parent_upper,solvers[stage].upper(a,b))
        count[stage] += 1
        if upper < threshold:
            leaves.append((a,b,upper))
        elif b-a <= WIDTHS[stage]:
            if stage == last_stage:
                failed.append((a,b,upper))
            else:
                stack.append((a,b,stage+1,upper))
        else:
            mid = (a+b)/2
            stack.append((mid,b,stage,upper))
            stack.append((a,mid,stage,upper))
    if stack:
        failed.extend((a,b,upper) for a,b,_,upper in stack)
    coverage = sorted(leaves+failed)
    assert coverage[0][0] == left and coverage[-1][1] == right
    assert all(a[1] == b[0] for a,b in zip(coverage,coverage[1:]))
    return count,leaves,failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left",type=F,default=F(4659,20000))
    parser.add_argument("--last-stage",type=int,choices=range(4),default=3)
    parser.add_argument("--limit",type=int,default=480)
    parser.add_argument("--points",action="store_true")
    parser.add_argument("--separation",type=F,default=F(1,100000))
    args = parser.parse_args()
    left = args.left
    assert c.curvature_sign(WITNESS) == -1
    assert WITNESS < left < F(1,4)
    _,_,right_inside,right = c.endpoint_boxes(24)
    assert (right_inside+1)**2 < 2 < (right+1)**2

    solver = EndpointCalculator(*CONFIGS[args.last_stage],False)
    witness = solver.lower(WITNESS)
    # Use a fixed rational separation threshold even though the raw lower
    # estimate holds to more digits.
    assert args.separation > 0
    threshold = F(c.floor((witness-args.separation)*10**7),10**7)
    assert threshold < witness
    digits = 9
    print(f"witness r={WITNESS} z={z_of(WITNESS)}",flush=True)
    print(f"witness lower={c.print_bound(witness,digits,c.floor)}",flush=True)
    print(f"test r>={left} through r={right}; z_cut={z_of(left)}",flush=True)
    cap_lo,cap_hi,_,_ = c.endpoint_boxes(31)
    for name,r in (("witness",WITNESS),("cutoff",left)):
        lo,hi = curvature_bounds(r)
        if name == "witness":
            assert hi < 2
        print(f"{name} curvature in [{c.print_bound(lo,12,c.floor)},"
              f"{c.print_bound(hi,12)}]",flush=True)
    print(f"z_star in [{c.print_bound(z_of(cap_hi),12,c.floor)},"
          f"{c.print_bound(z_of(cap_lo),12)}]",flush=True)
    print(f"target upper < {c.print_bound(threshold,digits)}",flush=True)
    if args.points:
        for i in range(args.last_stage+1):
            calc = EndpointCalculator(*CONFIGS[i],False)
            print(f"stage={i} witness lower={c.print_bound(calc.lower(WITNESS),digits,c.floor)} "
                  f"cutoff-point upper={c.print_bound(calc.upper(left,left),digits)}",flush=True)
        return
    count,leaves,failed = box_proof(left,right,threshold,args.last_stage,args.limit)
    highest = max(u for _,_,u in leaves+failed)
    print(f"evaluations={sorted(count.items())} leaves={len(leaves)} unresolved={len(failed)}",flush=True)
    print(f"upper on test interval={c.print_bound(highest,digits)}",flush=True)
    if failed:
        print(f"leftmost unresolved={min(failed)[0]}",flush=True)
        raise SystemExit(1)
    assert highest < threshold < witness
    print("STRICT EXCLUSION VERIFIED",flush=True)


if __name__ == "__main__":
    main()
