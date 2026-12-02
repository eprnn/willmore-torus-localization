# The Willmore torus optimum saturates the curvature cap

**The maximizing pole parameter is uniquely $z=z_*$.** The derivative certificate gives $dP_{1/4}/dz\geq0.149663825$ throughout the remaining physical interval after the [140-box exclusion](EXCLUSION.md). In the rational pole coordinate, $dP_{1/4}/dr\leq-0.450324829$ on the entire rational interval $2328139/10000000\leq r\leq4659/20000$. This covers $r_*$, since $2328139/10000000<r_*$, and the exclusion covers $4659/20000\leq r\leq\sqrt2-1$. The excluded shapes are strictly worse than a feasible witness inside the monotonic interval. The fixed area and the Clifford family reduction therefore give a unique maximizing shape up to Euclidean isometry. [Open problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2) · [Willmore equality theorem](https://annals.math.princeton.edu/2014/179-2/p06)

## Differentiation at the optimal area threshold

Use the folded angular square with uniform probability measure $\mu$, $p=f^2$, $w=D^{-2}$, $I=\int w\,d\mu$, and $h=w/I$. Here $f$ is the positive flat-normalized ground state of $L=DAD$ and $A=-2\Delta-1$, with $\Delta$ in the ordinary angle coordinates. The established parameterization in [the global proof](CERTIFICATE.md) gives
$$
 D=1-a(r)\cos\theta-b(r)\cos\phi,\qquad
 z(r)=1-\frac{8r^2}{(1+r^2)^2}.
$$
The one negative eigenvalue $\lambda=-\beta$ lies in $[-1,-3/4]$. The lower bound follows by pairing $L1=-D(2-D)\geq-1$ with $f>0$. The constant's Rayleigh quotient is $-3/4$ because $a^2+b^2=1/2$.

The normalized eigenpair varies smoothly in $H^2\times\mathbb R$. To see this, apply the implicit function theorem to $(Lf-\lambda f,\|f\|_2^2-1)$. The derivative in $(f,\lambda)$ is invertible by the spectral gap on $f^\perp$ and the scalar normalization equation. Its inverse maps $L^2\times\mathbb R$ to $H^2\times\mathbb R$ by applying the Fourier elliptic estimate for $A$ to $A(Dg)=D^{-1} Lg$. Therefore $p$ and its first parameter derivative are continuous angular functions.

Put $u=Df>0$. The equation is $( -2\Delta+\beta D^{-2}-1)u=0$. On $(0,\pi)\times\mathbb T$, $\partial_\theta u$ has homogeneous Dirichlet data by reflection and solves the differentiated equation with forcing $2\beta a\sin\theta\,u/D^3>0$. The ground-state transform
$$
\langle v,(-2\Delta+\beta D^{-2}-1)v\rangle
=2\int u^2|\nabla(v/u)|^2\,d\mu
$$
on the Dirichlet space, tested with the negative part, proves $\partial_\theta u\geq0$. The strict positive forcing rules out a zero interior minimum. Consequently each level set of $p/h=I u^2$ has area zero, by considering each fixed $\phi$ on the half-period. Every interval inside the density range has positive area by continuity and connectedness. This proves that the quarter-area threshold $c_r$ is unique and stable under parameter changes.

In the threshold dual $P(r)=\min_{0\leq c\leq4}[c/4+\int(p-ch)_+\,d\mu]$, the objective is continuously differentiable in $r$ near the unique minimizing threshold because its threshold set has area zero. Continuity of the minimizer and comparison with the objectives at the minimizing thresholds at two nearby parameters give the envelope identity
$$
 P'(r)=2\int_{\Omega_r}f f'\,d\mu-c_r\int_{\Omega_r}h'\,d\mu,\qquad
 \Omega_r=\{I(Df)^2>c_r\}.
$$
With $m=D'/D$ the area derivative is
$$
 \int_{\Omega_r}h'\,d\mu=-2\int_{\Omega_r}m h\,d\mu-\tfrac14I'/I .
$$

## Bounding the eigenfunction term without solving a derivative equation

Let $v$ be a rational Fourier trial and let $\widehat v=v/\|v\|_2$ with its sign chosen so that $\langle f,\widehat v\rangle\geq0$. On each box the existing spectral residual method gives $\|(L_r-\lambda_v)\widehat v\|_2\leq\epsilon$, with the negative rational trial eigenvalue $\lambda_v$ from the box center. Define $\eta=\epsilon/|\lambda_v|$. The nonnegative excited spectrum bounds the excited component of $\widehat v$ by $\eta$ and also gives
$$
\|g\|_2\leq\tfrac32\eta,\qquad
\|L_r g\|_2\leq\epsilon+\eta^2,\qquad g=f-\widehat v .
$$
For the second inequality, apply $\lambda_j\leq|\lambda_j-\lambda_v|$ for each excited eigenvalue $\lambda_j\geq0$. The remaining ground component contributes at most $\beta(1-\langle f,\widehat v\rangle)\leq\eta^2$. The orthogonal projections $Q_f$ and $Q_v$ onto the respective complements differ in operator norm by at most $\eta$.

The derivative of the eigenpair equation implies $\|f'\|_2\leq\|Q_f L'_r f\|_2/\beta$. Since $\langle f,f'\rangle=0$,
$$
\left|2\int_{\Omega_r}f f'\,d\mu\right|
\leq 2\sqrt{P(r)(1-P(r))}\,\|Q_f L'_r f\|_2/\beta .
$$
The checker obtains the uniform bound $P(r)\geq0.900076637$ by transporting the certified witness from the exclusion. The normalized physical areas differ by a factor at most $((1+\rho)/(1-\rho))^2$, where $\rho=20\max|r-r_w|$. Restrict the witness optimum to a smaller area by the reciprocal factor. The corresponding probability is at least the same fraction of the full witness probability because the optimal average density is nonincreasing with the area budget. The box and witness spectral-angle bounds then bound the total change in probability. Since the uniform lower bound exceeds $1/2$, it gives an upper bound on $P(r)(1-P(r))$.

The checker computes $Q_v L'_{r_c}\widehat v$ and $L'_{r_c}\widehat v$ exactly from finite Fourier polynomials at each center $r_c$. For a box of radius $R$, the variations of $(a,b)$ are bounded by $(R/2,3R/2)$ and those of $(a',b')$ by $(5R,5R)$. The latter follow from $|t'|\leq2$, $|t''|\leq2$ on the parameter range, applied to $a=\cos t/\sqrt2$, $b=\sin t/\sqrt2$. Expanding $L'_r=D'_r A D_r+D_r A D'_r$ bounds its variation on the finite trial by exact norms of the four linear terms and a quadratic remainder at most $160(N+1)^2R^2$, where $N$ is its maximal angular degree. Add $\eta\|L'_{r_c}\widehat v\|_2$ for the change of projection.

To bound $L'_r g$ without differentiating an approximate eigenfunction, use $L'=mL+Lm$ and
$$
 L'g=2m Lg-4D\nabla m\cdot\nabla(Dg)-2D^2(\Delta m)g .
$$
On the terminal parameter range, $D>1/10$, $D<2$, $|D'|\leq2$, and $|\nabla D|^2\leq 2(|a|+|b|)(D-\min D)$. These give $|m|\leq20$ and $\|D\nabla m\|_\infty<7$, using $(D-\min D)/D^2\leq1/(4\min D)$. Also
$$
 D^2\Delta m=D\Delta D'-D'\Delta D-2\nabla D'\cdot\nabla D
          +2m|\nabla D|^2 .
$$
The four terms have bounds 4, 2, 4 and 7.2, respectively. Thus
$$
 \|L'g\|_2\leq40\|Lg\|_2+28\|\nabla(Dg)\|_2+36\|g\|_2,\qquad
 2\|\nabla(Dg)\|_2^2\leq\|g\|_2\|Lg\|_2+4\|g\|_2^2.
$$
This completes the enclosure of $Q_fL'_r f$.

## Certifying the moving quarter-area integral

A pointwise error bound for $u=Df$ comes from the same graph residual. On the full angular torus the Fourier multiplier norm satisfies
$$
 \|A^{-1}:L^2\to L^\infty\|^2
 \leq\sum_{k\in\mathbb Z^2}(2|k|^2-1)^{-2}
 \leq1+4+\tfrac49+\tfrac{32}{49}<\tfrac{25}{4}.
$$
Indeed, the shell $\max(|k_1|,|k_2|)=j$ has $8j$ points, and for $j\geq2$ the denominator before squaring is at least $(7/4)j^2$. The remaining sum of $j^{-3}$ is at most $1/8+\int_2^\infty x^{-3}dx=1/4$. Thus $\|D(f-\widehat v)\|_\infty\leq E=25\|Lg\|_2$. Unfolding an even function preserves its normalized $L^2$ norm, so this estimate applies on the folded square.

For the center trial $u_c=D_{r_c}\widehat v$ and $I_r\in[I_{\rm lo},I_{\rm hi}]$, let $1-\rho\leq D_r/D_{r_c}\leq1+\rho$. An angular point is certainly above density $t$ if
$$
 |u_c|>\frac{\sqrt{t/I_{\rm lo}}+E}{1-\rho}.
$$
It is possibly above $t$ only if
$$
 |u_c|\geq
 \frac{\max(0,\sqrt{t/I_{\rm hi}}-E)}{1+\rho}.
$$
Evaluate $u_c^2$ on the angular grid with the previous checker’s exact coefficient and bilinear interpolation errors. The minimum and maximum of the bilinear interpolant on a cell are bounded by its corner extrema. The code applies the preceding two inequalities on whole cells. It uses trial thresholds $c_L=7/10$ and $c_U=17/20$. For every parameter box the certified physical area certainly above $c_L$ is greater than $1/4$, and the physical area possibly above $c_U$ is less than $1/4$. Thus $c_L<c_r<c_U$ uniformly.

Let $K$ be the union of cells certainly above $c_U$ and $S$ the union of cells possibly above $c_L$. Then $K\subset\Omega_r\subset S$ and
$$
 \int_{\Omega_r}m h\,d\mu
 \leq\int_K m h\,d\mu+\int_{S\setminus K}(m)_+h\,d\mu .
$$
The code bounds both integrals by enclosing $D_r$ and the upper numerator $D_r'$ on each angular cell using rational coefficient bounds, endpoint cosine enclosures and the parameter variations above. A nonnegative upper bound on $m$ is multiplied by the upper area density, and a negative upper bound by the lower area density. The grid cells each have normalized reference area $1/m_{\rm grid}^2$. Integer sums are checked for fixed-width safety and use arbitrary precision if needed. The series for $I(z)$ gives its ratio in $h$ and the bound on $-I'/I$ by differentiating its positive-coefficient series and using $z'(r)<0$.

Subtracting $c_L(-2\int_{\Omega_r}m h-\tfrac14I'/I)$, using the lower enclosure for its positive parenthesis, from the eigenfunction-term upper bound certifies the derivative sign on each whole parameter box.

## Reproduction and limits

Run with Python and NumPy, with assertions enabled. Both previous checkers are imported read-only at recorded hashes.

    OPENBLAS_NUM_THREADS=1 python3 -W error -B verify_cap.py

The eight rational boxes are equal subdivisions of $[2328139/10000000,4659/20000]$. The default Fourier degree is 28 in each coordinate, and the angular grid contains $256^2$ cells. The Rayleigh vector proposals use NumPy and their rational residuals certify the enclosures independently of the proposal accuracy. All comparisons establishing the sign use exact rational or integer arithmetic. The per-box decimal diagnostics are representative displays of the exact bounds, and the final derivative enclosures are rounded in the certified directions.

In the default run, the physical area certainly above $c_L$ was at least 0.255733184 on each box, and the area possibly above $c_U$ was at most 0.244499159. The certified area term $c_r\int_{\Omega_r} h'\,d\mu$ was bounded below by 1.116898033. The absolute eigenfunction-term upper bound across all boxes was 0.666573204.

Separate runs with 192 angular panels, Fourier degree 24, and four parameter boxes certified respective lower bounds on $dP_{1/4}/dz$ of 0.147979538, 0.149463624, and 0.148505934. Other settings were held fixed in each run. These checks cover separate spatial, spectral, and parameter changes. An intentionally unsuitable threshold test with --low 79/100 --grid 192 exited with a threshold-bracket failure on the first box.

The cap value itself is enclosed in **[0.910579527, 0.910619112]**. To reproduce this tighter value enclosure, run:

    OPENBLAS_NUM_THREADS=1 python3 -W error -B verify_cap.py --cap-value

The code computes a rational enclosure of $r_*$ via 31 curvature-root subdivision steps. It bounds $P(r_*)$ above on that full parameter box with Fourier degree 28 and 2048 angular panels. The inner endpoint is feasible and provides the lower bound. Strict terminal monotonicity and the exclusion turn this cap enclosure into a global optimum enclosure. At the same Fourier degree, a separate 1536-panel calculation gave [0.910571648, 0.910626848].

The certificate identifies the cap as the unique maximizing parameter by strict monotonicity on the terminal interval and the previous exclusion. Monotonicity farther from the cap is outside this calculation.
