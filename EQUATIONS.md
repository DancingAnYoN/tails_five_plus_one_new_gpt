# Einstein–Klein–Gordon equations in 5+1 MMIEF gauge

The geometry uses MTW curvature conventions, $G_6=c=1$,
$\kappa_6=8\pi$, and $K_{ij}=-\tfrac12\mathcal L_n\gamma_{ij}$.
The metric has round four-sphere orbits.

$$
ds^2=-\alpha^2dt^2+a^2(dr+\beta\,dt)^2+J^2d\Omega_4^2,
\qquad J=r+f(t),\qquad \alpha=a(1-\beta).
$$

Write $A=K^r{}_r$, and let $B$ be any one of the four equal
angular eigenvalues of $K^i{}_j$. Dots and primes denote $t$ and $r$
derivatives. Set $Q=aJB$, $\Phi=\varphi'$ and
$\Pi=(a/\alpha)(\dot\varphi-\beta\Phi)$.

$$
\beta=\frac{\dot f+Q}{1+Q},\qquad
A=B+JB'-\frac{2\pi J}{a}\Phi\Pi,\qquad
\dot f=\left.\frac{2\pi}{3}\frac{J^2}{a^2}(\Phi+\Pi)^2\right|_{r=R_0}.
$$

## Evolution and constraints

$$
\begin{aligned}
 a' &= -\frac{3(a^3-a)}{2J}-\frac{a^3J}{2}B(2A+3B)
        +\pi aJ(\Phi^2+\Pi^2),\\
 \dot a &= -a^2(1-\beta)A+(a\beta)',\\
 \dot B &= \beta B'+a(1-\beta)B(A+4B)
           +\frac{3(1-\beta)}{J^2}(a-a^{-1})+\frac{\beta'}{aJ},\\
 \dot\varphi &= \beta\Phi+(1-\beta)\Pi,\qquad
 \dot\Phi=(\dot\varphi)',\\
 \partial_t(J^4\Pi) &= \partial_r\!\left[J^4\bigl(\beta\Pi+(1-\beta)\Phi\bigr)\right].
\end{aligned}
$$

The radial mass ODE comes from differentiating
$m=\tfrac12 J^3(1-a^{-2}+J^2B^2)$, with $J'=1$, and using both constraints.
The terms involving $A$ cancel and give

$$
 m'=2\pi J^4\left[\frac{\Phi^2+\Pi^2}{2a^2}
                   +\frac{JB}{a}\Phi\Pi\right],
 \qquad a^{-2}=1-\frac{2m}{J^3}+(JB)^2.
$$

At the inner point, the outgoing expansion is $4(1/a-JB)/J$.
The mass solve starts at $m_h=J_h^3/2$, which enforces $Q_h=1$ on the
positive $B_h$ branch. The numerical horizon is $r=R_0$ and
$J_h=R_0+f(t)$. The geometric mass parameter $m$ is half the coefficient
$\mu$ in the Tangherlini metric. The ADM normalization for a stationary
black hole is $M_{\rm ADM}=4\pi m/3$, since the unit four-sphere has
area $8\pi^2/3$.

## Exact stationary background

Let $H=2m/J^3$. The stationary ingoing Kerr–Schild form has

$$
 a=\sqrt{1+H},\quad \beta=\frac{H}{1+H},\quad
 B=\frac{H}{Ja},\quad A=\partial_J(H/a)
    =-\frac{3H(1+H/2)}{Ja^3}.
$$

For coupled initial data the code integrates deviations from the stationary
mass and $B$, taking $A$ from this ansatz with the local $m(r)$.
The initial Gaussian vanishes near the horizon and approximately satisfies
the ingoing condition on $J^2\varphi$, giving
$\Pi=\Phi+2(1+aJB)\varphi/J$. The fixed-background option freezes
$a,B,f$ at their stationary values.

## Discretization

- The spatial grid is uniform in $r$. Finite differences are fourth order
  with one-sided closures. The mass ODE uses radial RK4 with cubic midpoint
  interpolation, including one-sided cubics on the first and last intervals.
- The scalar update uses the $J^4$-weighted flux and the term
  $-4\dot f\Pi/J$ from differentiating the volume factor. On the grid, the
  full $\varphi$ RHS, including dissipation, is differentiated with the same
  stencil used to initialize $\Phi$. This preserves the discrete reduction
  relation through the RK4 stages up to floating-point error.
- The numerical outer boundary projects the incoming characteristic using
  $(\partial_t+c_{\rm out}\partial_r)(J^2\varphi)=0$, where
  $c_{\rm out}=1-2\beta$. This is an asymptotic outgoing condition.
  Use $t<r_{\max}-J_{\rm obs}$ as a continuum cutoff and compare outer radii.
- A stationary-background residual is subtracted from the evolved gravity
  equations to balance the discrete vacuum. The raw gravity RHS can also
  be evaluated directly to measure truncation error.
- At fixed areal radius $J_{\rm obs}$, the observer samples the
  field at $r_{\rm obs}(t)=J_{\rm obs}-f(t)$. The exported observer time is
  $T=t-f(t)$.

The evolution equations follow the supplied derivation, §5.3, eqs. (112)–(131),
and the gauge follows Marsa and Choptuik. The quasi-local mass uses the
higher-dimensional normalization of Maeda and Nozawa.
[Marsa and Choptuik](https://arxiv.org/abs/gr-qc/9607034) ·
[Maeda and Nozawa](https://arxiv.org/abs/0709.1199)
