"""Integer/Fraction verifier, NumPy used for bounded int64 arithmetic only."""
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt, factorial
from pathlib import Path
import json
import numpy as np

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

Q=10000
S=10**6
M=768
def ceil(x): return -((-x.numerator)//x.denominator)
def uppernorm(p):
 n=sum(F(v*v,(2 if i else 1)*(2 if j else 1)) for (i,j),v in p.items())
 return F(1+isqrt(n.numerator*10**12//n.denominator),10**6)
def combine(*terms):
 p=defaultdict(F)
 for scale,poly in terms:
  for k,v in poly.items():p[k]+=scale*v
 return p
def C(p,ax):
 q=defaultdict(F)
 for (i,j),v in p.items():
  for s in (-1,1):
   k=(abs(i+s),j) if ax==0 else (i,abs(j+s))
   q[k]+=v/2
 return q
def A(p):return {k:(2*(k[0]**2+k[1]**2)-1)*v for k,v in p.items()}
def seriesupper(z):
 s=c=F(1)
 for j in range(1,21):
  c*=F(16*j*j-1,16*j*j)
  s+=c*z**(2*j)
 return F(282843,100000)*(s+z**42/(1-z*z))
def atanbound(d,n):
 s=sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n))
 r=F((-1)**n,(2*n+1)*d**(2*n+1))
 return min(s,s+r),max(s,s+r)
xl,xh=atanbound(5,15);yl,yh=atanbound(239,5)
pi=F(3141592653589793,10**15)
assert pi<16*xl-4*yh<16*xh-4*yl<pi+F(1,10**15)<F(22,7)
def cosfixed(k):
 k%=4*M
 if k>2*M:k=4*M-k
 sign=1
 if k>M:k=2*M-k;sign=-1
 x=pi*k/(2*M)
 val=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(11))
 assert x**22/factorial(22)+F(1,10**15)<F(1,10**10)
 return round(sign*val*Q)
ctab=[cosfixed(i) for i in range(4*M)]
T=np.array([[ctab[i*(2*l+1)%(4*M)] for i in range(15)] for l in range(M)],dtype=np.int64)
def pars(u):return ((1-u*u+2*u)/(2*(1+u*u)),(1-u*u-2*u)/(2*(1+u*u)))
first,last=F(931,4000),F(83,200)
a,b=pars(first); assert 4*a*b>F(61,100)
a,b=pars(last); assert b<0
items=json.loads(Path(__file__).with_name('witnesses.json').read_text())
count=len(items); assert count==96
worst=F(0); maxerr=F(0)
for j,(eig,cent,V) in enumerate(items):
 delta=(last-first)/(2*count)
 u=first+(2*j+1)*delta;a,b=pars(u)
 e=F(3,2)*delta
 # Both parameter derivatives are at most sqrt(2), by circle rotation.
 z=max(abs(4*aa*bb) for aa,bb in (pars(u-delta),pars(u+delta)))
 Ih=ceil(Q*seriesupper(z)); assert Ih<5*Q
 lam=F(eig,S); assert lam<0 and 0<=cent<=400
 v={(i,k):F(c,S) for i,row in enumerate(V) for k,c in enumerate(row) if c}
 n2=sum(c*c/F((2 if i else 1)*(2 if k else 1)) for (i,k),c in v.items())
 assert n2>F(999,1000)
 def D(p):return combine((1,p),(-a,C(p,0)),(-b,C(p,1)))
 w=A(D(v))
 residual=uppernorm(combine((1,D(w)),(-lam,v)))
 center_err=residual/(F(999,1000)*abs(lam))
 for ax in (0,1):
  ac=A(C(v,ax))
  residual+=e*uppernorm(combine((1,C(w,ax)),(1,D(ac))))
  for bx in (0,1):residual+=e*e*uppernorm(C(ac,bx))
 err=residual/(F(999,1000)*abs(lam))
 maxerr=max(maxerr,err)
 # Each sampled cosine differs from the true midpoint by at most 1/Q.
 # Product error <= 2/Q since both factors lie in [-1,1].
 l1=sum(abs(c) for c in v.values())
 lip=sum((i+k)*abs(c) for (i,k),c in v.items())
 assert l1<4 and lip<25
 vpad=ceil(2*l1)
 # On a full 2M-by-2M midpoint grid, shifted norms and inner products
 # for trigonometric polynomials of degree 14 are exact by orthogonality.
 grad=sum(uppernorm({k:k[ax]*c for k,c in v.items()}) for ax in (0,1))
 translation=F(22,7)/(4*M)*grad/F(999,1000)
 vc=np.array(V,dtype=np.int64)
 sampled=T@vc@T.T
 # int64 product absolute sum <= Q^2*S*l1 < 4e14.
 vu=(np.abs(sampled)+Q*S-1)//(Q*S)+vpad
 # vu/Q bounds |v| at the cell midpoint.
 assert np.max(vu)<5*Q
 prob=(vu*vu*1000+999-1)//999  # units Q^-2
 # D upper from rounded coefficients and midpoint cosines, plus cell/parameter errors.
 ai=round(a*Q); bi=round(b*Q)
 dpad=ceil(Q*(2*e+(abs(a)+abs(b))*(F(1,Q)+F(22,7)/(2*M))+F(1,Q)))
 du=Q+(-ai*T[:,1,None]-bi*T[None,:,1]+Q-1)//Q+dpad
 assert np.min(du)>0 and np.max(du)<3*Q
 # Compute a cellwise lower bound for c h, in units of Q^-2.
 # h_lower units 1/Q. Q^4 fits in int64.
 h=Q**4//(Ih*du*du)
 cost=cent*h*(Q//100)
 pos=np.maximum(prob-cost,0)
 bound=F(cent,400)+F(int(pos.sum()),M*M*Q**2)+err+translation
 if j>=7: assert bound<F(90294,100000)
 worst=max(worst,bound)
 print(j,round(float(bound),7),round(float(err),6),flush=True)
 if j==0:
  assert 0<4*a*b<F(609,1000)
  assert n2<F(1001,1000)
  # Lower-bound mass of a union of symmetric cells at this feasible center.
  vl=np.maximum(np.abs(sampled)//(Q*S)-vpad,0)
  mass=vl*vl*1000//1001
  dl=Q+(-ai*T[:,1,None]-bi*T[None,:,1])//Q-dpad
  assert np.min(dl)>0
  z0=4*a*b
  ser=c=F(1)
  for n in range(1,21):
   c*=F(16*n*n-1,16*n*n)
   ser+=c*z0**(2*n)
  Il=int(F(282842,100000)*ser*Q)
  den=Il*dl*dl
  hupper=(Q**4+den-1)//den
  # The ordering is a heuristic. Integer totals certify the chosen cells.
  order=np.argsort(-(mass//hupper).ravel())
  sums=np.cumsum(hupper.ravel()[order],dtype=np.int64)
  m=np.searchsorted(sums,M*M*Q//4,side="right")
  assert m>0 and int(sums[m-1])*4<=M*M*Q
  lower=F(int(mass.ravel()[order[:m]].sum()),M*M*Q**2)-translation-center_err
  print("feasible center",str(u),"quarter lower",float(lower),flush=True)
  assert lower>F(90294,100000)
print('maximum',float(worst),'max residual allowance',float(maxerr))
assert worst<F(91987,100000)
