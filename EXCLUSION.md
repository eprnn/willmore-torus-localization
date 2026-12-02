# Near-cap location of the Willmore-torus maximizers

This is a restricted-range exclusion test for [Physics Commons issue 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/2). It builds on the [global certificate](CERTIFICATE.md) and its proof of attainment. The test compares certified bounds for an entire lower-curvature parameter interval against a single explicitly admissible torus.

Use the same stereographic pole coordinates as the global certificate. For $r=\tan(\pi/8-t/2)$, write
$$
a=\frac{1-r^2+2r}{2(1+r^2)},\qquad b=\frac{1-r^2-2r}{2(1+r^2)},\qquad
D=1-a\cos\theta-b\cos\phi .
$$
Then $z=\sin(2t)=4ab=1-8r^2/(1+r^2)^2$ is strictly decreasing throughout the physical interval $r_*\leq r\leq\sqrt{2}-1$. The left endpoint $r_*$ is the saturated curvature cap. Exact series enclosures give $0.232813948811<r_*<0.232813948812$ and $0.609824465761<z_*<0.609824465762$. The curvature-dependence proof in the global certificate applies to the whole feasible family. [Marques–Neves](https://annals.math.princeton.edu/2014/179-2/p06) · [Yu–Chen](https://doi.org/10.1090/proc/15750)

## Falsifiable exclusion test

The lower witness uses $r_w=116407/500000$, with exact $z_w=42357734006335585943201/69458913304335585943201$. Its area and Willmore energy are fixed by the same normalization as in the global certificate, and its maximum absolute principal curvature is certified to lie in $[1.999999753769,1.999999753788]$. Thus it is strictly admissible. Its quarter-area mass is at least $0.910532460$ in the finest witness calculation.

The target is the closed interval
$$
  \frac{4659}{20000}\leq r\leq \sqrt2-1 .
$$
Equivalently it contains every admissible surface with $z\leq z_{\rm cut}=108376088234850961/177836187434850961$. The test requires an upper estimate strictly below $0.910522400$ on every box covering this interval. Because $0.910522400<0.910532460-10^{-5}$, success certifies that every shape within $10^{-5}$ of the optimal mass has $z>z_{\rm cut}$. The code covers a rational interval up to $6949351/16777216>\sqrt2-1$ and checks that its certified leaves cover the entire interval without gaps. The same curvature formula gives $\kappa_{\max}\in[1.999346093203,1.999346093222]$ at $z_{\rm cut}$.

## Sharper angular area bounds

The spectral residual and the angular probability interpolation use the previously reviewed [checker](certificate.py). In particular, a rational Fourier trial polynomial at a box center comes with a probability error for *every* measurable set across the box. Relative area interpolation near the closest pole admits a sharper constant.

Let $w=D^{-2}$, $s=|a|+|b|$ and $d=1-s>0$. For either angular coordinate $x_i$ with cosine coefficient $a_i$,
$$
(\partial_iD)^2\leq 2|a_i|(D-d).
$$
Indeed, $D-d=\sum_i |a_i|(1-\operatorname{sgn}(a_i)\cos x_i)$, and $\sin^2 x_i\leq2(1-\operatorname{sgn}(a_i)\cos x_i)$. Using $(D-d)/D^2\leq1/(4d)$, the derivative of the angular area weight satisfies
$$
\frac{|\partial_{ii}w|}{w}
\leq6\frac{(\partial_iD)^2}{D^2}+2\frac{|\partial_{ii}D|}{D}\leq\frac{5|a_i|}{d}.
$$
On a cell of side $h$ the ratio of the maximum $w$ to its value at any cell point is at most $(1+sh/d)^2$. The coordinatewise linear interpolation remainder gives a pointwise relative error at most
$$
 \eta_{\rm interp}=\frac{h^2}{8}\frac{5s}{d}(1+sh/d)^2.
$$
The bound holds across the small extension past the circle, where $b$ has the opposite sign. The frozen integer sampling computation gives denominator error at most $6/G$ at each vertex, where $G$ is its cosine precision scale. The code combines the resulting relative vertex-error bounds and the interpolation bound to certify $(1-\eta)w\leq w_B\leq(1+\eta)w$ for the rounded bilinear interpolant.

The quarter-area budget also uses the exact total angular area $I=\int w\,d\mu$ from the binomial series in the global proof. The first 24 nonconstant terms are evaluated exactly and the rest enclosed by $|z|^{50}/(1-z^2)$ before multiplication by $2\sqrt2$. The interpolant area $I_B$ is the exact sum of its trapezoidal vertex weights. On a parameter box centered at $r_c$, the frozen derivative bounds give $D_r/D_{r_c}\leq1+\rho$. Any quarter-area set there satisfies
$$
 \int_\Omega w_B\,d\mu\leq(1+\eta)(1+\rho)^2 \frac{\max_{\rm box}I}{4}.
$$
The area bound uses the endpoint of largest $|z|$, because the series coefficients are positive and $z(r)$ is monotone. Dividing by the exact $I_B$ gives the upper knapsack budget for the interpolant at the box center. For the lower witness, a budget of $(1-\eta)I/(4 I_B)$ or smaller suffices to produce a set within its actual quarter area. Thus the exact-area series replaces the second pointwise interpolation factor that would otherwise be needed to relate the two total areas.

The search splits only unresolved boxes, keeps the tighter parent certificate when available, and increases the spectral order or angular grid on boxes below the stage's stated width. It uses four basis/grid/cosine-bit/mass-bit configurations $(12,128,20,18)$, $(16,384,22,18)$, $(20,768,24,18)$, $(24,1536,27,19)$. Floating-point Ritz vectors propose rational Fourier coefficients, and floating-point sorting can propose a pivot for the knapsack. The residual, angular errors, feasible lower budget, dual upper budget and separation tests use rational or exact integer arithmetic.

## Reproduction

Run in this directory with Python 3 and NumPy, keeping assertions enabled. The script reads the independently reviewed checker at its recorded SHA-256 and leaves it untouched.

    OPENBLAS_NUM_THREADS=1 python3 -B verify_exclusion.py --points
    OPENBLAS_NUM_THREADS=1 python3 -B verify_exclusion.py

The point-only command is a separate refinement diagnostic. Point estimates cannot certify the interval. The sweep checks overlap-free coverage and reports unresolved boxes as a failure.

## Observed result

**Strict exclusion passed.** The four stages evaluated 149, 93, 89 and 32 parameter boxes, respectively, and verified 140 terminal boxes with zero unresolved boxes. The maximum stored upper bound, rounded outward, was **0.910521129**. The witness lower bound, rounded downward, was **0.910532460**. Their certified separation is at least 0.000011331.

Consequently, every admissible torus within $10^{-5}$ of the optimal mass, including every maximizer, satisfies
$$
  0.609415270300 < z\leq z_* < 0.609824465762,\qquad
  1.999346093203 < \max_{S,i}|\kappa_i|\leq 2.
$$
The lower endpoint of the exact $z$ interval is $108376088234850961/177836187434850961$. The [cap certificate](CAP.md) proves strict monotonicity on this terminal interval and establishes exact saturation.

At the fixed witness and cutoff point, the four stage configurations gave the following outward bounds.

- Stage 0 gave witness lower 0.906014472 and cutoff-point upper 0.914987097.
- Stage 1 gave witness lower 0.909627292 and cutoff-point upper 0.911346898.
- Stage 2 gave witness lower 0.910255228 and cutoff-point upper 0.910750605.
- Stage 3 gave witness lower 0.910532460 and cutoff-point upper 0.910478111.

An intentionally under-budget run at stage 0 and one box evaluation returned exit 1 and reported two unresolved boxes. Separate rational checks verified the area enclosure at the circle, the cutoff fraction, the witness admissibility and the stated separation.

With point precision fixed at 27 cosine bits and 19 mass bits, basis orders 22 and 24 at 1536 angular panels gave witness lower bounds 0.910533375 and 0.910532460 and cutoff-point upper bounds 0.910475474 and 0.910478111. At basis order 24 the increase from 768 to 1536 panels improved the witness lower bound from 0.910477957 to 0.910532460 and lowered the cutoff-point upper bound from 0.910531586 to 0.910478111. Each bound includes the exact residual and rounding allowances.
