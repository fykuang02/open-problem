# PC-6785 · A necessary change of confinement on heating two electrons

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006785/) · Partial result in dimensions 2 and 3

Take kinetic energy $-\kappa\Delta$, $\kappa>0$, two spin states, and pair potential $\lambda/|x-y|$. The chemical potential is included in $v$. For each $0<a<2$ there is a smooth trap growing as $c|x|^a$ with a unique interacting grand-canonical ground state of exactly two electrons. Its density $\rho$ is strictly positive with $\sqrt\rho\in H^1$. Yet **every positive-temperature representation**, even with a different interaction strength, requires the following growth in every direction. Set $p=1+a/2$. For each normalized smooth bump $\phi$ supported in the unit ball,

$$
\liminf_{|z|\to\infty}
\frac{\int v(z+y)|\phi(y)|^2\,dy}{|z|^p}
\ \ge\ \frac{2\tau}{p}\sqrt{\frac c\kappa}.
\tag{1}
$$

Here and below we require ordinary semibounded Schrödinger forms admitting the bumps and finite grand partition function at the chosen temperature. In particular **no path exists** within potentials whose positive part is form bounded by $-\Delta+1+|x|^b$ for any fixed $a\le b<p$, even allowing the bound and $b$ to vary from point to point. This covers a common trap plus form-bounded changes of the potential. The problem allows a choice of confinement. This obstruction leaves faster new confining potentials open.

## 1. Select a genuinely interacting ground state

Let $\langle x\rangle=(1+|x|^2)^{1/2}$ and let $e_0<e_1$ be the two lowest distinct spatial eigenvalues of $h=-\kappa\Delta+\langle x\rangle^a$. The form embedding is compact by local Rellich compactness and the tail bound from the potential. The ground orbital $u$ is simple and positive. Take

$$
v_0(x)=L^{-2}\left(\langle x/L\rangle^a-\frac{e_0+e_1}{2}\right),
\qquad c=L^{-2-a}.
$$

In units $L^{-2}$, after scaling positions by $L$, we have one-body levels $-g,-g$ followed by levels at least $g$, where $g=(e_1-e_0)/2$. Repulsion at $\lambda=1$ becomes $L/|x-y|$. The vacuum and one-electron energies in these units are $0$ and $-g$. Every sector $N\ge3$ has bottom at least $-2g+(N-2)g$. In the two-electron sector the trial product $u(x)u(y)$ times a spin singlet gives at most

$$
-2g+L\iint \frac{|u(x)|^2|u(y)|^2}{|x-y|}\,dx\,dy<-g
$$

for $L$ small. Finiteness follows by Sobolev embedding and local integrability of the Coulomb kernel in $L^{3/2}$ in both dimensions. The same trap also admits Gibbs states at every positive temperature. The free partition product converges by the one-body heat trace bound from Golden–Thompson, and the repulsion can only decrease the trace in each sector by min-max.

The scalar two-body ground state is simple and strictly positive. Indeed, the Feynman–Kac kernel is positivity improving. Along a bridge of duration $t$, the expected inverse distance at time $s$ is at most $C[s(t-s)/t]^{-1/2}$, by integrating a translated Gaussian in dimension at least two. Thus the path integral of the repulsion is finite almost surely. The smooth trap is bounded along each path. This argument also applies to simplicity of the one-body ground state. By exchange symmetry the scalar ground state is symmetric, and tensoring with the unique spin singlet gives the unique fermionic ground state. The kernel gives a positive representative, hence a strictly positive marginal. Cauchy–Schwarz applied to the derivative of its marginal norm gives $\int|\nabla\sqrt\rho|^2\le \sum_i\|\nabla_i\Psi\|_2^2$ for the normalized ground state $\Psi$.

## 2. A density test against all thermal representations

For any density, put $m(z)=\int_{B(z,1)}\rho$. If it has a Gibbs representation with grand partition function $\mathcal Z$, keeping just one spin in the one-particle sector and testing on $\phi_z=\phi(\cdot-z)$ gives

$$
\mathcal Z m(z)\ge
\langle\phi_z,e^{-(-\kappa\Delta+v)/\tau}\phi_z\rangle
\ge \exp\left(-\frac{\kappa\|\nabla\phi\|_2^2+\int v|\phi_z|^2}{\tau}\right).
\tag{2}
$$

The first inequality uses the positive ball number operator, whose one-particle restriction dominates the rank-one projector. The second is spectral Jensen. Neither step assumes small interaction or any continuity of the path.

For the ground state above, take $F=s\min\{R,\sum_i\langle x_i\rangle^p\}$ in physical coordinates, $s<\sqrt{c/\kappa}/p$, $s>0$. Its gradient satisfies $\sum_i|\nabla_i F|^2\le s^2p^2\sum_i\langle x_i\rangle^a$. Test the eigenvalue equation at energy $E$ against $e^{2F}\Psi$. Completing the square gives

$$
0=\kappa\sum_i\|\nabla_i(e^F\Psi)\|_2^2+
\int \left(\sum_i v_0(x_i)+|x_1-x_2|^{-1}-E
-\kappa\sum_i|\nabla_iF|^2\right)e^{2F}|\Psi|^2 .
$$

For each cutoff this uses a bounded Lipschitz multiplier. The bracket is at least one off a fixed compact set, since $c>\kappa s^2p^2$, and is bounded below everywhere independently of $R$. On the compact set the weight is uniformly bounded. Letting $R\to\infty$ gives $\int e^{2s\langle x\rangle^p}\rho(x)\,dx<\infty$. Hence $m(z)\le C_s e^{-2s(|z|-1)^p}$ for $|z|\ge1$. Taking logarithms in (2), then sending $s$ up to its upper endpoint, proves (1). The stated form bound gives at most $O(1+|z|^b)$ on these translates, a contradiction.

## Context and check

[Matz, Graf, Penz and Schilling](https://arxiv.org/pdf/2610.22284) motivate the thermal connection. [Sutter et al.](https://arxiv.org/pdf/2508.07784) work at fixed particle number on a one-dimensional torus. The obstruction here uses both an unbounded spatial domain and the one-particle sector of the grand ensemble. It does not transfer to that setting.

[Check](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py`. The finite model tests (2) with spin and interaction, independently of the continuum tail estimate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
