# Two slow clocks and failure of occupation closure on a resonant travelling pair

For [PC-7158](https://openrsi.foundation/openrsi-physics/commons/p/PC-007158/) use the periodic $\beta$ chain with unit masses and
$$
H=\tfrac12\sum_j (p_j^2+r_j^2)+\tfrac\epsilon4\sum_j r_j^4,\qquad
r_j=q_{j+1}-q_j.
$$
Take $N=16,32,64$ and $\epsilon\downarrow0$. **Independent uniform phases do not suffice for a universal prediction from mean occupations, even given the exact mean energy.** Two ensembles with these identical inputs already differ at leading order on $t\asymp\epsilon^{-1}$. For deterministic initial actions the phase-averaged dynamics also fail an autonomous semigroup test. A separate $\epsilon^{-2}$ profile describes a single travelling wave.

I use a repeated-index quartet of the type studied by [Bustamante et al.](https://arxiv.org/pdf/1810.06902). See [Onorato et al.](https://arxiv.org/pdf/2305.18215) for the wave turbulence framework and [Lin, Zhang and Zhao](https://arxiv.org/pdf/2608.03180) on kinetic arrest. The estimates below concern the full Hamiltonian motion and the information lost when only the first moments of actions are retained.

## The invariant subspace

Use the modes $\pm N/4$ with frequency $w=\sqrt2$. Write
$$
q_j=N^{-1/2}[(\cos(\pi j/2)+\sin(\pi j/2))C
            +(\cos(\pi j/2)-\sin(\pi j/2))D]
$$
and use the same orthonormal columns for momenta $P_C,P_D$. These coordinates describe exactly the period-four subspace antiperiodic after translation by two sites. Translation invariance and sign symmetry imply invariance under the flow. The bond sequence is $2(-D,-C,D,C)/\sqrt N$ repeated. The Hamiltonian becomes the sum of two independent oscillators
$$
h(Q,P)=(P^2+w^2 Q^2)/2+2\epsilon Q^4/N.
$$
With $b_Q=(wQ+iP_Q)/\sqrt{2w}$ the travelling amplitudes up to constant phases and choice of orientation are $a_\pm=(b_C\pm i b_D)/\sqrt2$. Launch $a_+(0)=\sqrt A e^{i\theta_+}$, $a_-(0)=\sqrt B e^{i\theta_-}$ with independent uniform phases independent of bounded actions. Zero amplitudes can be given unused random phases.

## Uniform control of the clocks

Write $E=h(Q,P)$ and $a=8\epsilon/N$. If $R$ is the turning amplitude, $E=w^2R^2/2+aR^4/4$. Substituting $Q=R\sin u$ in the period integral gives
$$
\frac{2\pi}{\Omega(E)}=4\int_0^{\pi/2}
   [w^2+(aR^2/2)(1+\sin^2u)]^{-1/2}\,du .
$$
Taylor expansion, using $R^2=2E/w^2+O(\epsilon)$, gives
$$
\Omega(E)=w+6\epsilon E/(Nw^3)+O(\epsilon^2).
$$
The error is also $O(\epsilon^2)$ in the first energy derivative since the integrand and $R^2$ are analytic uniformly on bounded energy sets, including the zero limit. Uniformly in time,
$$
 b_Q(t)=b_Q(0)e^{-i\Omega(E)t}+O(\epsilon).
$$
Indeed on one bounded period the forced linear oscillator formula gives an $O(\epsilon)$ difference from the harmonic motion by energy boundedness. Changing the clock by $O(\epsilon)$ costs this same order there. Both sides then repeat with the exact period.

Let $M(t)=\langle |a_+(t)|^2-|a_-(t)|^2\rangle$ conditional on $A,B$. The sum is $A+B+O(\epsilon)$ uniformly. For the difference, the instantaneous observable equals $-2\operatorname{Im}(b_C^*b_D)$. The initial standing-wave action difference equals $2\sqrt{AB}\cos\phi$ for $\phi=\theta_+-\theta_-$. Thus
$$
\Omega(E_C)-\Omega(E_D)
  =(6\epsilon/N)\sqrt{AB}\cos\phi+O(\epsilon^2).
$$
The real part of the initial product $b_C^*b_D$ is odd in $\phi$ and its imaginary part is $-(A-B)/2$. Integrating over the phase gives
$$
M(t)=(A-B)J_0(6\epsilon t\sqrt{AB}/N)
       +O(\epsilon+\epsilon^2 |t|), \tag{1}
$$
where $J_0(s)=\langle\cos(s\cos\phi)\rangle$.

When $B=0$, the standing harmonic actions coincide. Their coordinates are $\sqrt{A/w}(\cos\theta_+,\sin\theta_+)$ initially, hence
$$
E_C-E_D=2\epsilon A^2\cos(2\theta_+)/(Nw^2).
$$
The derivative estimate now gives a clock difference $12\epsilon^2 A^2\cos(2\theta_+)/(N^2 w^5)+O(\epsilon^3)$. The real part of the initial product vanishes, so
$$
M(t)=A J_0(12\epsilon^2 t A^2/(N^2 w^5))
        +O(\epsilon+\epsilon^3 |t|). \tag{2}
$$
The slower clock arises from the initial exact energy mismatch in these coordinates. It does not require a six-mode collision hypothesis.

## Identical inputs with different outputs

Fix $A+B=4$, put $x=A-B$, and compare these laws independent of both phases.

| Law | $x=-2$ | $x=0$ | $x=2$ | $x=4$ |
|---|---:|---:|---:|---:|
| I | 0 | 1/2 | 0 | 1/2 |
| II | 1/6 | 0 | 1/2 | 1/3 |

Both give $\mathbb E x=2$, $\mathbb E x^2=8$. The initial mean occupations are $3,1$, all others zero. Even the exact mean Hamiltonians agree since the conditional mean quartic energy is
$$
\frac{3\epsilon}{2Nw^2}[(A+B)^2+2AB].
$$
This follows by averaging over the common rotation of the two phases and then over their difference. At $t=N/(6\epsilon\sqrt3)$ the imbalances from (1) differ by
$$
\tfrac23[1-J_0(1)]+O(\epsilon).
$$
This gap is strictly positive in the limit. On $t=o(\epsilon^{-1})$ both laws instead give $2+o(1)$. No mean-only rule has vanishing errors on both laws up to the displayed time, however its coupling coefficients are computed.

Even if launches are restricted to fixed actions, let $F_s$ denote the limiting map at $s=6\epsilon t/N$ on this pair face. It preserves the sum and sends $x$ to $xJ_0(s\sqrt{AB})$. Its derivative at zero vanishes at every point, whereas the map is nonconstant in time for $xAB\ne0$. The semigroup law would give zero derivative at every time by restarting from $F_s(A,B)$. Thus the limiting maps cannot be the flow of an autonomous occupation equation on the face.

These obstructions apply at each stated size and arbitrarily small nonlinearity, with no inter-pair transfer at any time on this subspace. They leave open restricted broadband ensembles, closures with extra memory or state variables and the cubic chain. No quantitative window for a generic six-wave approximation follows from this example.

[check.py](check.py) checks the full force projection and both Bessel arguments against elliptic-function evolution with a phase grid. The [recorded errors](output.txt) are numerical checks of the coefficients.

Run **python -I -B -X utf8 check.py** with NumPy and SciPy to reproduce the [local checks](output.txt).
