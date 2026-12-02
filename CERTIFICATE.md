# Proof of the global enclosure

The supremum in [Physics Commons issue 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/2) is attained and lies in the rational enclosure **[0.909146, 0.912043]**. The algorithm below yields certified lower and upper bounds that converge to the same value. It also recovers the choice of the top quarter by physical area, including possible ties. The exact maximizing parameter, uniqueness, and saturation of the curvature cap at all maximizers remain unresolved.

The [geometry and attainment proof](GEOMETRY.md) is supported by [independent checks](INDEPENDENT.md). In brief, the Willmore equality family consists of Euclidean similarities of the stereographic Clifford tori. For $0\leq t<\pi/4$, let $a=\cos(t)/\sqrt2$, $b=\sin(t)/\sqrt2$, and $D=1-a\cos\theta-b\cos\phi$. In the spherical Clifford coordinates, the metric is $s^2D^{-2}(d\theta^2+d\phi^2)/2$, where $s^2=6/I$ and $I=\int D^{-2}\,d\mu$ for uniform probability measure $\mu$ on the angular torus. The curvature cap becomes $(1+2a)^2I\leq24$. The exact inverse reach equals the maximum absolute principal curvature, as follows from the signed normal chord ratio, so the reach condition is automatic. The feasible set is the compact interval $0\leq z=\sin(2t)\leq z_*$ with $0.609<z_*<0.610$. [Marques–Neves](https://annals.math.princeton.edu/2014/179-2/p06) · [Yu–Chen](https://arxiv.org/abs/2003.13116) · [Federer, Thm. 4.18](https://static1.squarespace.com/static/5cb91b1c70468025fd21e98b/t/5d37d6d2e6603300016d83dc/1563940577696/federer-curvature-measures-transAMS-1959.pdf#page=33)

The operator after the physical $L^2$ isometry is $s^2H=L=DAD$, where $A=-2(\partial_\theta^2+\partial_\phi^2)-1$. Denote its positive normalized ground state by $f$. Ground-state probability is $f^2\,d\mu$, and area is proportional to $D^{-2}\,d\mu$. The multiplication by $D$ is invertible and $A$ has negative index one, so $L$ has one negative eigenvalue and positive excited spectrum. All ground states are even in both coordinates by reflection symmetry and simplicity. Therefore one can optimize on the folded square $[0,\pi]^2$ with probability measure $d\theta\,d\phi/\pi^2$. The full and folded optimum agree because the threshold objective depends only on the joint distribution of the two densities. The parameter dependence is continuous in the ground-state $L^2$ norm by form compactness and simplicity. The threshold dual with a compact threshold range then gives continuity of the quarter-area functional. [Problem definition and da Costa Hamiltonian](https://github.com/OpenRSI-Foundation/physics-commons/issues/2)

## Parameter and spectral enclosures

Use the rational coordinate $r=\tan(\pi/8-t/2)$ and set
$$
a(r)=\frac{1-r^2+2r}{2(1+r^2)},\qquad
b(r)=\frac{1-r^2-2r}{2(1+r^2)}.
$$
The true interval is $[r_*,\sqrt2-1]$. The code encloses $r_*$ by ternary subdivision and enclosure of the unique curvature root. At rational $r$ the series is
$$
I(r)=2\sqrt2\sum_{j\geq0}c_j(4ab)^{2j},
\quad c_0=1,\quad c_j=c_{j-1}(1-1/(16j^2)).
$$
The partial sum plus a geometric tail bounds the sum, since $0<c_j\le1$. Ternary subdivision compares two distinct points so that it can shrink the bracket even if one of them equals the root. Integer square root encloses $\sqrt2-1$. The upper search covers the entire outer interval. Lower witness points lie in the inner interval. Both converge to the true interval. On the fixed interval $[23/100,5/12]$ containing the outer ranges used here, $a^2+b^2=1/2$, $|a|+|b|<9/10$, $D>1/10$, $|a'|<1/2$, and $|b'|<3/2$. For the derivative of $a$, use $(1-2r-r^2)/(1+r^2)^2$. For $b$, use $|dt/dr|=2/(1+r^2)$ and the trigonometric expression for $b$.

At a rational center $r_c$, let $v$ be a rational cosine polynomial of degree at most $N$ in each variable and $\lambda$ its negative rational Rayleigh quotient. Apply $L_c$ exactly using two shifts of each cosine mode and the diagonal values $2(i^2+j^2)-1$. The residual stays in degree $N+2$. If $\epsilon=\|(L_c-\lambda)v\|_2/\|v\|_2$, then the probability measures of normalized $v$ and $f_c$ differ on any measurable set by at most $\epsilon/|\lambda|$. Indeed, projection onto the excited spectrum has norm at most $\epsilon/|\lambda|$, since the excited spectrum is positive. For unit vectors the eigenvalues of the difference of their rank-one projections are the positive and negative sine of their mutual angle. Testing against the multiplication projection of the set proves the probability statement.

For a parameter box of radius $\delta$, set $\delta_a=\delta/2$, $\delta_b=3\delta/2$. Let $B_\theta$ and $B_\phi$ be multiplication by the respective coordinate cosines. The triangle bound on the same polynomial is
$$
\frac{\|(L_r-\lambda)v\|_2}{\|v\|_2}
\leq \epsilon+
\sum_{j\in\{\theta,\phi\}}\delta_j\,
 \frac{\|(B_jAD_c+D_cAB_j)v\|_2}{\|v\|_2}
+4(N+1)^2(\delta_a+\delta_b)^2 .
$$
Each first derivative term is a finite rational cosine polynomial, and rational upper square roots enclose its norm. The quadratic term follows from the support of $(D_r-D_c)v$ in modes of degree at most $N+1$. The local spectral probability error is this residual bound divided by $|\lambda|$.

For a point in the box,
$$
1-\rho\leq D_r/D_c\leq1+\rho,\qquad
\rho=10(\delta_a+\delta_b).
$$
If $\rho<1$, any set of quarter area for $D_r^{-2}$ occupies at most $q_c=\frac14((1+\rho)/(1-\rho))^2$ of the center area for $D_c^{-2}$. An inapplicable box bound is replaced by the universal bound 1. This yields a rigorous bound over the box using just the center angular calculation.

## Angular enclosure

Write $p=v^2$ without enforcing unit norm and $w=D_c^{-2}$. The final integral for $p$ is divided by the exact norm squared of $v$. Let $p_B,w_B$ be piecewise bilinear interpolants of rounded rational values on an angular grid of $m$ equal subintervals on each coordinate. The code checks
$$
 |p-p_B|\leq E_p,\qquad |w-w_B|\leq \eta w
$$
with explicit rational constants. The following details are enough to reproduce the roundoff check.

- At scale $G=2^{\mathrm{bits}}$, the signed integer cosine samples are within $2/G$ of the true cosines. Machin’s formula and alternating series enclose $\pi$ and the cosine values with all arithmetic rational. Samples are clipped to $[-1,1]$.
- To evaluate $v$, scale its largest absolute coefficient to 1, round each coefficient down at scale $G$, and apply the two cosine matrices with one floor at each stage. The coefficient replacement and arithmetic floors contribute at most $((N+1)^2+N+2)/G$. If $C$ is the sum of absolute rounded coefficient numerators, replacing the cosines contributes at most $(4/G+4/G^2)C/G$. Squaring and rounding at mass scale $2^{\mathrm{mass\_bits}}$ gives an absolute vertex error. The second derivative sum of $p$ is bounded by $2(M_{10}^2+M_{01}^2+M_{00}(M_{20}+M_{02}))$, with $M_{ij}=\sum|v_{kl}|k^i l^j$ using the scaled exact coefficients. Add that bound times the squared grid spacing divided by 8.
- The approximate denominator at a vertex differs from $D_c$ by at most $6/G$. This follows from the cosine error, coefficient rounding and the two arithmetic floors. Its relative error is at most $60/G$ since $D>1/10$. For $w=D_c^{-2}$, a relative error bound is $(1-60/G)^{-2}-1+4/2^{\mathrm{mass\_bits}}$, including the rounding of $w$ itself since $w>1/4$. On a cell of side $d=\pi/m$, the sum of the two absolute pure second derivatives of $w$ is at most $318\max_{\rm cell} w$. Also $\max_{\rm cell}w/w(x)\le(1+9d)^2$ for all cell points $x$. Interpolation of the exact corner values therefore has relative error at most $318d^2(1+9d)^2/8$. Multiply the two relative-error envelopes to obtain the total $\eta$.

The $d^2/8$ factor follows from the ordinary one-dimensional interpolation remainder applied in each coordinate and positivity of affine interpolation weights. Integer products and sums use fixed-width integers only under explicit overflow bounds and arbitrary-size integers otherwise. Floating-point sorting proposes a fractional knapsack pivot. The primal and dual values are verified with integer arithmetic. An exact rational sort is available if that pivot fails to give a tight certificate.

For the upper bound, any allowed set at the center area budget $q_c$ has $w_B$ area budget at most $q_c(1+\eta)/(1-\eta)$. Then apply the threshold dual
$$
P(p_B,w_B;q)=\inf_{T\geq0}\left(Tq\int w_B\,d\mu+\int(p_B-Tw_B)_+\,d\mu\right).
$$
Pointwise convexity of $x\mapsto x_+$ bounds the integrated positive part by the two-dimensional trapezoidal sum of its corner values. This is the dual to a finite fractional knapsack over vertex weights. Add $E_p$, divide by the exact norm squared and add the parameter-box spectral probability error.

For a lower witness use a feasible rational center and the stricter $w_B$ area budget $\frac14(1-\eta)/(1+\eta)$. Use the actual cell means of $p_B,w_B$, which equal their corner averages, in a fractional knapsack. For any cell with a selected fraction of its $w_B$ area, the highest-density subset of that fraction attains at least that fraction of the $p_B$ mass. This follows by thresholding with respect to the nonatomic cell area, allowing any required fraction of a tie level. The resulting set has actual center area at most one quarter, so it extends to an exactly quarter-area set. Subtract $E_p$, divide by the exact norm squared and subtract the center spectral probability error.

## Why the bounds converge

The numerical front end can propose a Ritz vector, which affects the speed and sharpness but never the validity of an enclosure. There is also a rational construction with a termination proof. In the degree-$N$ cosine space, the Ritz operator $L_N$ has a unique negative eigenvalue in $[-1,-3/4]$. The lower bound $-1$ follows on the full problem by taking the inner product of $L1=-D(2-D)\geq-1$ with its positive ground state. The Rayleigh quotient of the constant trial function is $-3/4$, since $\int(a\cos\theta+b\cos\phi)^2\,d\mu=1/4$. This also ensures nonzero overlap between the constant and the negative Ritz mode. The rest of the Ritz spectrum is nonnegative. Put $M=16(N+1)^2$ and $J=1-2L_N/M$. The excited eigenvalues of $J$ lie in $[-1,1]$, while its ground value exceeds 1. Applying the polynomial $T_k(J)$ of Chebyshev degree $k$ to the constant multiplies the ground coefficient by an unbounded factor, and all excited coefficients by factors of absolute value at most 1. Exact integer recurrence after clearing denominators therefore eventually gives a negative Rayleigh quotient and normalized Ritz residual less than $\max(8,N)^{-8}$. The code then rounds the coefficients at scale $G$.

Ground states are bounded uniformly in every Sobolev norm on the fixed $r$ interval. Indeed $u=Df$ has bounded $L^2$ norm and satisfies $-\Delta_Cu=(1-\beta/D^2)u$ for $0<\beta\leq1$. Since $D$ is uniformly positive and all its derivatives are uniformly bounded, the flat Fourier elliptic estimate and application of the product rule iterate to give the asserted bounds. Multiplication by $D^{-1}$ gives the corresponding bounds for $f$. All ground states are in the even cosine sector. Projection to degree $N$ thus approximates $f$ in $H^2$ and all fixed higher norms faster than any power of $N^{-1}$, uniformly in $r$. Its finite and infinite residual norms also converge that quickly. The negative Ritz spectral gap gives a Ritz-vector error of the same order in $L^2$ relative to this projection. Applying $L$ to a polynomial multiplies its norm by at most $16(N+1)^2$, so the full residual of the normalized Ritz vector tends to zero uniformly. The extra rational iteration error is $O(N^{-8})$ before rounding, by the Ritz gap, and rounding contributes $O(N/G)$ in $L^2$ when the largest coefficient is scaled to 1. The corresponding change in full residual tends to zero at the precisions below.

Use the practical settings printed by --level 0, --level 1 and --level 2 as initial finite enclosures. For later levels use $N=\mathrm{level}+8$, angular grid $m=(N+1)^2$, precision $G=2^{N+16}$ for both sets of integer samples, and the rational Ritz construction. The cutoff enclosures use $N+16$ refinement steps. The program evaluates at least a uniform feasible rational grid of $N+1$ points for the lower bound. For the upper bound set $2^d=2^{1+\mathrm{bitlength}((N+1)^3)}$ and perform $2^d-1$ best-upper-first binary splits. A box of depth at least $d$ has width $O(N^{-3})$. At those depths both linear and quadratic spectral perturbations tend to zero uniformly. The first derivative terms are bounded uniformly by the $H^2$ convergence and the bounded smooth coefficients. The probability interpolation errors also tend to zero uniformly. For $p$, the weighted coefficient sums through order two are uniformly bounded by Fourier Sobolev estimates for $f$ and Cauchy–Schwarz for the small polynomial error. The coefficient normalization is harmless because $\langle f,1\rangle$ has a positive minimum on the fixed compact interval. The rounded vertex and cell-average fractional problems approach the same threshold objective uniformly, since the densities are uniformly Lipschitz, $w>1/4$, and the nonnegative threshold can be restricted to a fixed bounded interval when the area fraction is near $1/4$. The shifts in area budget tend to zero uniformly.

Every split replaces a terminal box with its two children, preserving coverage. The checker stores the smaller of the fresh child estimate and the parent’s stored estimate for each child. Both estimates bound the objective on that child, and the maximum stored value across terminal boxes is therefore nonincreasing within each level.

Let $\varepsilon_N\to0$ bound the slack of every fresh estimate at depth $d$ or deeper above the true optimum $P_*$. Such a bound exists by the uniform local convergence just proved and the vanishing width of the exterior endpoint enclosures. The stored estimates at depth $d$ or deeper are at most their fresh estimates, so they too are at most $P_*+\varepsilon_N$. If the terminal maximum after $2^d-1$ splits were above $P_*+\varepsilon_N$, monotonicity would imply that each of those splits removed a distinct box of depth less than $d$, and a further box at depth less than $d$ would still attain the terminal maximum. This would require $2^d$ distinct boxes at depths less than $d$, where the complete binary tree has only $2^d-1$. Thus the stated split count gives a global upper bound of at most $P_*+\varepsilon_N$. The feasible lower grid becomes dense and its local lower bounds converge uniformly, so the largest lower witness converges to the same global optimum. Intersecting successive rational enclosures makes them nested if desired. Outward printed precision grows without bound in the production levels. This is a certified converging sequence as requested by the problem. The all-rational high-level schedule favors an elementary termination proof and uses much more computation than the adaptive settings that produce the displayed enclosure.


The [run log](log.md) identifies the finite levels exercised in this package.
