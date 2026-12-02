# Local verification log

The package was replayed on 2 December 2026 with Python 3.14.10 and
NumPy 2.5.5. All successful commands below used assertions and
one OpenBLAS thread. Their output is in [check_output.txt](check_output.txt).

## Geometry and separate global check

- `python -B verify_geometry.py` certified the curvature cutoff
  $0.609<z_*<0.610$, a feasible noncircular example with quarter-area
  probability above $0.819$, and a circular optimum below $0.807$.
- `python -B verify_independent.py` verified all 96 fixed parameter
  patches. It reported a lower bound of approximately $0.902946336120$
  at $r=59827/256000$ and a maximum patch upper bound of approximately
  $0.919864226860$. The displayed summary uses decimal approximations.
  The verifier checks the strict rational bracket $(0.90294,0.91987)$.

## Main global checker

- `python -B certificate.py --level 0` gave $[0.890958,1.000000]$.
  It used basis degree 12, 128 angular panels per axis and 17 terminal
  parameter boxes.
- `python -B certificate.py --level 1` gave $[0.906224,0.914914]$.
  It used basis degree 14, 256 panels per axis and 129 terminal boxes.
- `python -B certificate.py --level 2` gave $[0.909146,0.912043]$.
  It used basis degree 16, 512 panels per axis and 193 terminal boxes.
  The checker evaluated 385 box bounds. The lower witness is the exact
  rational $r=142808451737895559019339/613401598791596019548160$.
- `python -B certificate.py --basis 3 --grid 128 --bits 19 --rational-ritz --splits 1`
  gave $[0.674468,1.000000]$ and exercised the rational Ritz branch with
  two terminal boxes.

The main checker retained the smaller of each fresh child bound and its
parent's bound. It asserted that the largest terminal bound never
increased after a split. The global search used a certified outer
orientation interval and selected lower witnesses inside the inner
feasible interval.

## Basis and angular-grid refinement

These runs fixed the split budget at 192, cosine precision at 22 bits
and mass precision at 18 bits.

- **Basis only.** At 256 angular panels per axis, basis degrees 14 and
  16 gave $[0.906632,0.914499]$ and $[0.906550,0.914581]$, respectively.
  The global interval widened slightly when raising the basis order
  at this fixed grid. The worst-case interpolation and rounding
  allowances can grow with the number of coefficients.
- **Angular grid only.** At basis degree 16, 256 and 512 angular panels
  per axis gave $[0.906550,0.914581]$ and $[0.909146,0.912043]$.
  The 512-panel run is the level-2 replay above.
- **Local spectral residual.** At the first feasible rational endpoint
  returned by the 20-step endpoint enclosure, basis degrees 12, 14,
  16, 18 and 20 with 29-bit coefficient rounding gave outward
  normalized residual upper bounds $0.0005873831$, $0.0002011822$,
  $0.0001274638$, $0.0000686506$ and $0.0000323481$, respectively.
  The replay code is included with its output.

The full commands for the two 256-panel variations appear in the raw
output. The three production levels and the separate variations are
finite observations. The [convergence analysis](CERTIFICATE.md#why-the-bounds-converge)
concerns the mathematical schedule for all higher levels. Runs at level
3 and above remain outside this local replay.

## Earlier failure check

All three entry points rejected `python -O` with exit status 1 and
the diagnostic `Run with Python assertions enabled.`

## Uniqueness and tighter value enclosure

The updated package was replayed in a standalone directory with Python
3.14.10 and NumPy 2.5.5. The geometry, independent fixed-witness verifier and
level-2 global checker reproduced the earlier results above. The new
entry points ran with assertions enabled and Python warnings treated as
errors, using one OpenBLAS thread.

- `python -W error -B verify_exclusion.py` evaluated 149, 93, 89 and 32
  boxes at its four stages. Its 140 terminal boxes cover the low-$z$
  interval and certify $P_{1/4}\leq0.910521129$. The exact rational witness
  $r=116407/500000$ gives $P_{1/4}\geq0.910532460$.
- `python -W error -B verify_cap.py --cap-value` certified
  $dP_{1/4}/dz\geq0.149663825$ on the terminal physical interval. It used
  eight parameter boxes, Fourier degree 28 and 256 angular panels per axis
  for the derivative check. It used Fourier degree 28 and 2048 panels
  per axis for the cap value enclosure $[0.910579527,0.910619112]$.
- Holding the other derivative settings fixed,
  `verify_cap.py --grid 192`, `verify_cap.py --order 24` and
  `verify_cap.py --boxes 4` certified lower derivative bounds
  0.147979538, 0.149463624 and 0.148505934, respectively.
- Both new entry points rejected `python -O`, and a deliberately unsuitable
  threshold setting `verify_cap.py --low 79/100 --grid 192` returned exit
  status 1 when the threshold bracket failed.

The [raw output](check_output.txt) includes the staged replays.
