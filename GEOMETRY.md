# Geometry, attainment, and the circular benchmark

The supremum is attained. The reach constraint is redundant on the Willmore-minimizing family. An exact a posteriori calculation gives an admissible noncircular torus with quarter-area mass greater than 0.819 and bounds the circular representative below 0.807. A coarse uniform bound is $P_{1/4}\leq 1-\frac34 e^{-66}$. The [global certificate](CERTIFICATE.md) gives convergent enclosures, and the [cap certificate](CAP.md) determines the unique maximizer. [Problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/2)

## All admissible shapes

Marques–Neves identify the equality family as the conformal Clifford torus. By choosing the preimage of Euclidean infinity as the stereographic pole, any such representative is a stereographic projection followed by a Euclidean similarity. Indeed, after stereographic projection from that pole, the remaining Möbius map fixes infinity and is a similarity. Rotations preserving the two circle factors and their interchange reduce the pole to $p=(\cos t,0,\sin t,0)$, $0\leq t<\pi/4$. The angle $\pi/4$ puts the pole on the torus. This one-parameter geometry and Dupin cyclide description already appear in the literature. [Marques–Neves, 2014](https://annals.math.princeton.edu/2014/179-2/p06) · [Yu–Chen, 2022](https://arxiv.org/abs/2003.13116)

Write $x=(\cos\theta,\sin\theta,\cos\phi,\sin\phi)/\sqrt2$, $n=(\cos\theta,\sin\theta,-\cos\phi,-\sin\phi)/\sqrt2$, $a=\cos t/\sqrt2$, $b=\sin t/\sqrt2$ and $D_x=1-a\cos\theta-b\cos\phi$. Up to Euclidean isometry the embedding is $F(x)=s(x-(p\cdot x)p)/D_x$ into $p^\perp$. If $g_C=(d\theta^2+d\phi^2)/2$, its pullback metric is $s^2D^{-2}g_C$. Use uniform probability measure $d\mu=d\theta\,d\phi/(2\pi)^2$ and $I=\int D^{-2}\,d\mu$. The area constraint gives $s^2=6/I$.

The unit normal at $F(x)$ is $N_x=n+(p\cdot n)(x-p)/D_x$. Direct calculation gives
$$
 |F(y)-F(x)|^2=\frac{s^2|x-y|^2}{D_xD_y},\qquad
 N_x\cdot(F(y)-F(x))
 =\frac{s[D_x(n\cdot y)-(p\cdot n)(1-x\cdot y)]}{D_xD_y}.
$$
In Federer's reach formula the resulting inverse ratio is
$$
 \frac1s\left|D_x\frac{\cos(\theta'-\theta)-\cos(\phi'-\phi)}
 {2-\cos(\theta'-\theta)-\cos(\phi'-\phi)}-p\cdot n\right|.
$$
The fraction stays in $[-1,1]$, and both endpoints are achieved by coordinate chords from any $x$. The signed chord ratio tends to the normal curvature in each tangent direction. In the limit its cosine fraction is $(d\phi^2-d\theta^2)/(d\theta^2+d\phi^2)$, so the coordinate directions are principal, with curvatures $s^{-1}(-D_x-p\cdot n)$ and $s^{-1}(D_x-p\cdot n)$. It follows that
$$
 \operatorname{reach}(S)^{-1}
 = \max_x (D_x+|p\cdot n|)/s
 = \max_{x,i}|\kappa_i|=(1+2a)/s.
$$
Thus the curvature cap implies reach at least $1/2$, including global normal cut points. Ring-cyclide geometry describes the two focal sphere families and their relation to the medial axis. The calculation above establishes the formula used here for the admissible family. [Federer, 1959, Thm. 4.18](https://static1.squarespace.com/static/5cb91b1c70468025fd21e98b/t/5d37d6d2e6603300016d83dc/1563940577696/federer-curvature-measures-transAMS-1959.pdf#page=33) · [Pottmann and Peternell, 1998](https://www.dmg.tuwien.ac.at/geom/peternell/laggeo1.pdf)

Put $z=4ab=\sin(2t)$. The coordinates $\theta=\alpha+\gamma,\phi=\alpha-\gamma$ preserve uniform measure on the torus under pushforward. At fixed $\gamma$, $a\cos\theta+b\cos\phi$ is a shifted cosine in $\alpha$ with amplitude squared $\frac12(1+z\cos 2\gamma)$. The mean in $\alpha$ of $(1-r\cos\alpha)^{-2}$ is $(1-r^2)^{-3/2}$. Consequently
$$
 I(z)=2\sqrt2\left(1+\sum_{j\ge1} c_j z^{2j}\right),\quad
 c_j/c_{j-1}=1-\frac{1}{16j^2},\quad c_0=1.
$$
The curvature squared is $n(z)^2 I(z)/6$, where $n(z)=1+\sqrt{1+\sqrt{1-z^2}}$. At $z=3/4$ the terms through $j=5$ exceed $17/8$ before multiplication by $2\sqrt2$, so $I(3/4)>6$. Since $n(z)\ge2$ and $I$ increases, no $z\ge3/4$ is feasible. On $0<z\le3/4$, $I'/I\ge 2c_1 z/(1+c_1z^2)>z$. The first inequality follows by separating the first two terms, since each remaining monomial has larger logarithmic derivative. Meanwhile
$$
 -(n^2)'/n^2=\frac{z}{\sqrt{1-z^2}\sqrt{1+\sqrt{1-z^2}}(1+\sqrt{1+\sqrt{1-z^2}})}<z.
$$
Therefore the feasible set is exactly $0\le z\le z_*$, where $n(z_*)^2 I(z_*)=24$. The rational checks in the geometry verifier give $0.609<z_*<0.610$. The circular case at $z=0$ is feasible since its maximal curvature is about $1.658$.

## Spectrum and attainment

The metric factor and the curvature difference also verify the Willmore equality directly for every candidate. In fact $(M^2-K)dA=(D^2/s^2)dA=dA_{g_C}$, which integrates to $2\pi^2$. The integral of $K$ vanishes by Gauss–Bonnet.

The curvatures differ by $2D/s$, and the Laplacian in two dimensions scales by the inverse square of the metric conformal factor. Therefore the pulled-back Hamiltonian is $D^2(-\Delta_C-1)/s^2$, with $\Delta_C=2(\partial_\theta^2+\partial_\phi^2)$. Under the $L^2$ isometry given by multiplication by $\sqrt{2\pi^2}s/D$, the operator $s^2H$ becomes
$$
 L=D(-\Delta_C-1)D.
$$
The quadratic form of $-\Delta_C-1$ has negative index one (the constant mode) and zero nullity. Multiplication by $D$ is invertible on $H^1$, so $L$ likewise has one negative eigenvalue, with positive normalized eigenfunction $f$, and the rest of the spectrum is positive. Ground-state probabilities in these coordinates are $f^2d\mu$. The relative physical area measure is $h\,d\mu$, $h=D^{-2}/I$.

On the compact interval $0\leq z\leq z_*$, $D$ is uniformly positive and its smooth coefficients depend continuously on $z$. The normalized positive ground states vary continuously in $L^2(d\mu)$. To see this, any sequence of parameter values tending to $z$ gives normalized ground states uniformly bounded in $H^1$ by their nonpositive quadratic form and the uniform bounds on $D,1/D,\nabla D$. A strongly $L^2$-convergent subsequence then minimizes the limiting quadratic form by weak lower semicontinuity and comparison with the limiting minimizer as test function. Positivity and simplicity identify the limit. The area weight $h$ varies uniformly. For any one $z$, rearrangement at a density threshold gives
$$
 P_{1/4}(z)=\min_{0\leq c\leq4}\left(\frac c4+\int(f^2-ch)_+\,d\mu\right).
$$
Equality follows by thresholding $f^2/h$, with a fraction of a tie level set when necessary since area is nonatomic. The minimization can stop at $c=4$ since the value at zero is 1. Its objective varies uniformly in $c\in[0,4]$ by $L^1$ continuity of $f^2$ and $h$. This proves attainment.

## A coarse explicit upper bound

Write $Lf=-\beta f$ and put $u=Df>0$. Since $L1=-D(2-D)\ge -1$, taking the inner product with $f$ gives $0<\beta\le1$. Also $D\ge1-\sqrt{(1+z)/2}>1/10$. The equation for $u$ is $(-\Delta_C+q)u=0$ with $q=\beta/D^2-1\in[-1,99]$. At heat time $T=1/6$ the Feynman–Kac comparison gives
$$
 e^{-99T}e^{T\Delta_C}u\le u\le e^T e^{T\Delta_C}u.
$$
The periodized planar Gaussian for $\Delta_C$, with kernel measured relative to $\mu$, is at least $3\pi e^{-3\pi^2/2}$ everywhere by taking nearest coordinate displacement in $[-\pi,\pi]^2$. The Fourier series and the integral bound for the Gaussian sum give the upper bound $(1+\sqrt{3\pi})^2$. Their prefactor ratio exceeds $1/2$. Hence $\min u/\max u>e^{-33}$ using $\pi^2<10$ and $\log2<1$. Any complementary set of physical area $3/4$ has ground-state probability at least $\frac34(\min u/\max u)^2$. This gives a weak numerical bound that applies to the whole feasible family.

## Certified improvement

Choose $a=23/34,b=7/34$, so $a^2+b^2=1/2$, $z=161/289<z_*$, and take the strip $|\theta|\ge 7\pi/30$ in $[-\pi,\pi]^2$. Its physical area is less than one quarter, so it can be extended measurably to a quarter. Its probability exceeds 0.819.

For the circular representative $b=0$, the ground state $u$ is independent of $\phi$ and even in $\theta$ by symmetry and simplicity. On $(0,\pi)$ its derivative $v$ has zero Dirichlet boundary data and solves
$$
 (-2\partial_\theta^2+\beta D^{-2}-1)v
 =-(\beta D^{-2})'u>0 .
$$
The operator form on Dirichlet data $w$ equals $2\int u^2 |(w/u)'|^2$, by integration by parts and the equation for $u$. Testing with the negative part of $v$ proves $v\ge0$, and the strict right-hand side gives $v>0$ in the interior. Thus the maximizing quarter is a tail in $|\theta|$. The strip $|\theta|\ge\pi/4$ has more than one quarter of the area, so its mass is an upper bound. The strip's probability is less than 0.807.

The checker uses finite cosine polynomials $v$ with integer coefficients, whose overall scale cancels. Its exact residual checks use $L=D(-\Delta_C-1)D$ and a negative rational trial eigenvalue $\lambda$. If the normalized residual is at most $\epsilon$, the excited-state fraction in norm is at most $\epsilon/|\lambda|$, since the rest of the spectrum is nonnegative. For unit $v$ and ground state $f$, the difference of the two rank-one projections has nonzero eigenvalues $\pm\sqrt{1-|\langle f,v\rangle|^2}$, as seen by restricting to their two-dimensional span. Taking its trace with multiplication by the indicator of any set bounds the probability error by $\epsilon/|\lambda|$. The strip's test polynomial probability is an exact finite cosine integral with rational enclosures for sines. Monotone rectangle sums give the needed area inequalities with rational cosine enclosures. The verification is independent of the floating-point exploratory eigensolver that produced the coefficients.

The spectral approach extends to certified finite Fourier calculations at other parameters, including parameter intervals by bounding the change of $D(-\Delta_C-1)D$ on each trial polynomial. Prior spectral studies treat toroidal bound states or Willmore-based spectral bounds. [Encinosa and Mott, 2003](https://doi.org/10.1103/PhysRevA.68.014102) · [Gimeno i Garcia and Markvorsen](https://arxiv.org/abs/2302.06920)


The standard-library replay is [verify_geometry.py](verify_geometry.py).
