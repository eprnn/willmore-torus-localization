# Ground-state localization on curvature-constrained Willmore tori

**Erno Pirinen · Independent researcher · 2 December 2026**

The maximum ground-state probability in one quarter of the physical surface
area lies in **[0.910579527, 0.910619112]**. The unique maximizing shape,
up to Euclidean isometry, is the area-normalized stereographic Clifford
torus at the curvature cap $\max_{S,i}|\kappa_i|=2$. Its parameter $z_*$ is
the curvature root enclosed by $0.609824465761<z_*<0.609824465762$.
[Proof of uniqueness and value enclosure](CAP.md).

This study addresses the problem proposed by **José Manuel Nápoles-Duarte**
(Universidad Autónoma de Chihuahua) in OpenRSI Physics Commons issue #2.
Commons accepted the problem as PC-836 on 3 December 2026. The maintainer
wrote, “We will review Erno Pirinen's answer as a solution”.
[Filed certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/2#issuecomment-7344785386) · [Intake: to be reviewed as a solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/2#issuecomment-7385101660) · [Problem acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/2#issuecomment-7393094935).

## What the proof covers

For smooth closed embedded tori of area $12\pi^2$ and Willmore energy
$2\pi^2$, the Willmore equality theorem reduces the shapes to similarities
of stereographic images of the Clifford torus. An explicit calculation of
all signed normal chords proves that on this family the inverse reach
equals the largest absolute principal curvature. The curvature limit of
2 therefore implies reach at least $1/2$, which satisfies the requested
reach limit of $0.1$. The area constraint fixes the scale. The curvature
constraint leaves a compact interval of orientations. [Geometry and
attainment proof](GEOMETRY.md).

Pulling the da Costa Hamiltonian back to Clifford coordinates gives a
self-adjoint operator in fixed angular measure. Its normalized positive
ground state determines the probability density, and the transformed
measure determines the physical area. Thresholding their ratio, with an
appropriate fraction of any tie level, solves the quarter-area problem at
each parameter. Continuity then proves that a maximizing orientation
exists. [Geometry and attainment proof](GEOMETRY.md).

The uniqueness proof has two parts. A global exclusion bounds every shape
with $z\leq 108376088234850961/177836187434850961$ by $0.910521129$.
A feasible rational witness has probability at least $0.910532460$.
On the remaining interval, the threshold envelope identity, the
ground-state spectral gap and rational angular-cell bounds give
$dP_{1/4}/dz\geq0.149663825$. This strict increase puts the maximum at
$z_*$. [Global exclusion](EXCLUSION.md) · [Derivative proof](CAP.md).

An exact strip check gives a noncircular example with quarter-area
probability above $0.819$ and bounds the circular optimum below $0.807$.
The earlier global certificate gives a sequence of rational enclosures
converging to the same maximum, using finite cosine-polynomial residuals,
parameter-box perturbations and bilinear interpolation. An independent
implementation verifies a broader global bracket with fixed integer
witnesses. [Convergent global certificate](CERTIFICATE.md) · [Independent
checks](INDEPENDENT.md).

## Reproduce the checks

Use Python 3.12 or later and install NumPy from the pinned requirements.
The computations run offline once the dependency is available. Keep Python
assertions enabled.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python -W error -B verify_geometry.py
python -W error -B verify_exclusion.py
python -W error -B verify_cap.py --cap-value
```

The exclusion check covers the low-`z` range with 140 terminal boxes.
The cap check certifies the derivative sign on the remaining interval and
evaluates the optimum enclosure. Both load the required checker code
from the same directory. The cap check uses the exclusion result as a
premise, so run both checks to reproduce the uniqueness certificate.

The earlier global and independent calculations are also reproducible
from this directory.

```sh
python -B verify_independent.py
python -B certificate.py --level 2
```

Use `certificate.py --level 0` for a smaller initial run. The [run log](log.md)
records the exercised levels and the separate basis, angular-grid and
parameter refinements. [Raw checker output](check_output.txt) records
the runs. Levels 3 and above specify the mathematical convergence schedule.

## Sources and contributions

- Fernando C. Marques and André Neves, Willmore minimum and equality
  characterization. [Min-Max theory and the Willmore conjecture, Theorem A](https://arxiv.org/pdf/1202.6036).
- Thomas Yu and Jingmin Chen, one-parameter geometry of Willmore minimizers.
  [On the Uniqueness of Clifford Torus with Prescribed Isoperimetric Ratio](https://arxiv.org/abs/2003.13116).
- Herbert Federer, reach characterized by tangent-plane distance and
  Euclidean chords. [Curvature measures, Theorem 4.18](https://static1.squarespace.com/static/5cb91b1c70468025fd21e98b/t/5d37d6d2e6603300016d83dc/1563940577696/federer-curvature-measures-transAMS-1959.pdf#page=33).
- R. C. T. da Costa, curvature potential for a particle confined to a
  surface. [Quantum mechanics of a constrained particle](https://doi.org/10.1103/PhysRevA.23.1982).
- M. Encinosa and L. Mott, toroidal bound states, and Vicent Gimeno i Garcia
  and Steen Markvorsen, spectra and the Willmore energy.
  [Curvature-induced toroidal bound states](https://doi.org/10.1103/PhysRevA.68.014102) ·
  [Energy Spectrum of a constrained Quantum Particle and the Willmore Energy of the constraining Surface](https://arxiv.org/abs/2302.06920).

Erno Pirinen directed the investigation. OpenAI Codex with GPT-6.2
(Astra and Sol) assisted with the reductions, the two certificate
implementations, their audits and this review package. Google Gemini 4
contributed a separate geometry check and bounding work. Anthropic Claude
Opus 5.5 and Claude Fable 5.2 assisted with choosing the problem and
checking parts of the discrete calculation. In the follow-up, Google
Gemini 4 suggested comparing the area drift with a spectral-gap bound on
the eigenfunction derivative. OpenAI Codex implemented and audited the
pointwise spectral error, angular-cell certificate and tighter cap-value
enclosure.

The Python code is licensed under Apache-2.0 and the original prose under
CC BY 4.0. [Code license](LICENSE-CODE.txt) · [Text license](LICENSE-TEXT.txt).
