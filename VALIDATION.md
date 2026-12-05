# Numerical checks

The core test suite passed under Julia 1.12.1. It covers the 5+1 vacuum
geometry, mass and horizon identities, the outer characteristic condition,
scalar absorption, fixed-background invariance, fixed-areal-radius
interpolation, time integration and output round trips. Both evolution
paths kept the horizon mass fixed in vacuum and increased it during
coupled absorption. The plotting code was parsed without running an
OpenGL rendering session.

## Resolution and outer-radius checks

For the constraint-solved run with $t_{\max}=80R_0$, $\epsilon=10^{-4}$,
$r_{\max}=135R_0$, Courant number $0.125$ and observer $J=30R_0$:

| $\Delta r/R_0$ | Max. Hamiltonian RMS | Max. change in outer mass parameter |
| --- | ---: | ---: |
| 0.25 | $1.32\times10^{-3}$ | $2.49\times10^{-6}$ |
| 0.125 | $2.28\times10^{-4}$ | $2.07\times10^{-7}$ |
| 0.0625 | $2.41\times10^{-5}$ | $2.24\times10^{-8}$ |

The maximum observer-waveform difference dropped from
$5.46\times10^{-8}$ to $2.96\times10^{-9}$ between successive resolution
pairs over the sampled interval $1\le t/R_0\le69.5$. At $\Delta r/R_0=0.125$,
increasing $r_{\max}/R_0$ from 135 to 150 changed that waveform by at most
$1.9\times10^{-18}$. Halving the Courant number changed it by at most
$2.7\times10^{-13}$. These comparisons cover the pulse and its early
scattering, with amplitudes much larger than the late-time tail.

## Late-time runs

The baseline runner reached $t=1200R_0$ in both coupled and fixed-background
modes using $\Delta r=0.25R_0$, $r_{\max}=1400R_0$, $\epsilon=10^{-4}$ and
$J_{\rm obs}=30R_0$. The coupled horizon mass parameter grew from 0.5 to
0.502207. The fixed-background horizon mass remained 0.5.

| Mode | $T/R_0$ fit window | Fit | $\gamma$ in $\lvert\varphi\rvert\propto T^{-\gamma}$ |
| --- | --- | --- | ---: |
| Coupled | 200–500 | Power law | 6.53 |
| Coupled | 200–500 | Power law with two inverse-time corrections | 6.13 |
| Fixed background | 120–260 | Power law | 9.55 |
| Fixed background, $\Delta r/R_0=0.125$ | 120–260 | Power law | 10.92 |

The exponent in the last column is a fit parameter over the stated
window. The coupled signal changes sign in the 500–1200 window in the
default long run. The Float64 fixed-background waveform also becomes
noise dominated at late times. Both the fit window and grid spacing matter
at these amplitudes.

A separate check compared the coupled and fixed-background waveforms at
matched grid times with $\Delta r/R_0=0.25$, $r_{\max}/R_0=373$, and Courant
number 0.125. Doubling $\epsilon$ from $5\times10^{-5}$ to $10^{-4}$
increased their difference by a factor of 7.99 at each of
$t/R_0=180,220,300$. This is consistent with the leading cubic
backreaction in the scalar waveform.

The linear fixed-radius reference on a six-dimensional Schwarzschild
background is $T^{-10}$. The $T^{-6}$ nonlinear guide comes from the
small-data dispersive EKG asymptotics. The coupled slope reported here is a numerical observation for this
black-hole run. High-order spatial
stencils and extended precision would be needed to separate the linear
tail from numerical errors throughout the later window.
[Cardoso et al.](https://doi.org/10.1103/PhysRevD.68.061503) ·
[Bizoń, Chmaj and Rostworowski](https://arxiv.org/abs/0812.4333)
