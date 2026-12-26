# PC-13343 · A uniform binding interval and a two-sided logarithmic energy estimate

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013343/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

Let $N$ count bath bosons, $b=-r_0/2>0$, $\alpha=1/a$, $\alpha=\kappa+b\kappa^2$ with $\kappa>0$, and $E_B=\hbar^2\kappa^2/(2m)$. Write $t=b\kappa$, $L=\log(1/t)$ and let $E_N$ denote the bottom with one static impurity and $N$ bosons. I prove

$$
\boxed{\quad L\ge25(N-1),\quad N\ge2
\quad\Longrightarrow\quad E_N<E_{N-1}<\cdots<E_1=-E_B .\quad}
\tag{1}
$$

Each is an eigenvalue below breakup. This is a simultaneous sufficient interval, allowing $N$ to grow toward unitarity. At fixed $N$ I also prove

$$
\frac{E_N}{E_B}=-N+\binom N2\frac{2\pi}{L}+O_N(L^{-2}).
\tag{2}
$$

The leading expression was predicted in [Yoshida, Shi, Levinsen and Parish, Eq. (58)](https://arxiv.org/pdf/1807.09992). [The companion Letter](https://arxiv.org/pdf/1807.09948) discusses the two multibody resonances. Here the estimates are variational bounds, without assuming a cluster eigenstate before establishing binding. They do not cover the entire interval up to the atom-dimer resonance.

## 1. An exact half-line form with one atom of measure

The impurity at the origin couples only to the radial s wave. First use units $\hbar^2/(2m)=1$. Represent the single closed-channel orbital by $d\in\mathbb C$, and the open radial wave by $u(r)$ normalized in $dr$. In the renormalized form domain,

$$
u\in H^1(0,\infty),\quad d=\sqrt b\,u(0),\quad
\|u\|_b^2=\int_0^\infty |u|^2dr+b|u(0)|^2,\quad
q[u]=\int_0^\infty|u'|^2dr-\alpha|u(0)|^2 .
\tag{3}
$$

To derive (3), choose the sign of the molecular basis vector so conversion has negative sign. In the radial sine transform $f$ of $u$, completing the square using the detuning and effective range of Eqs. (2)–(4) in the paper gives the cutoff form

$$
\int_0^\infty\left|k f(k)-\sqrt{2/(\pi b)}\,d\,{\bf1}_{k<\Lambda}\right|^2dk
-\frac{\alpha}{b}|d|^2.
$$

Indeed the radial conversion factor is $g k/\sqrt{2\pi^2}$, with $g^2=4\pi/b$ in these units. In the limit, $kf(k)-\sqrt{2/\pi}\,u(0)$ is the cosine transform of $u'$ by integration by parts. Conversely square integrability of that difference with the prescribed constant gives a weak $L^2$ derivative on the open half-line by testing against compactly supported functions, then fixes the trace uniquely. The limiting form gives $k\cot\delta=-\alpha-b k^2$ and bound radial orbital proportional to $e^{-\kappa r}$.

The bosonic Anderson formulation in Eqs. (6)–(8) of the paper permits at most one molecule. Use the symmetric tensor sum of (3) restricted to vectors with zero component on **every** pair of molecular orbitals. This is a form restriction. In coordinates with measure $dr+b\delta_0$ on each axis it means vanishing when two coordinates equal zero, with the appropriate traces from the one-zero faces. In particular there is no choice of which labeled boson is bound.

For precision, the cutoff and this restriction are compatible at fixed $N$. Map a limiting one-body vector to the cutoff domain by replacing $f(k)$ by $f(k)-\sqrt{2/(\pi b)}\,d\,{\bf1}_{k>\Lambda}/k$, leaving $d$ unchanged. This bounded invertible triangular map tends to the identity in norm with error $O_b(\Lambda^{-1/2})$ and exactly preserves the positive square in the respective forms. Tensor the map in all slots. It and its inverse preserve vanishing of all two-molecule projections. For each slot the transformed positive square differs in its norm integral only through spectator metrics $I+O_{N,b}(\Lambda^{-1/2})$, and the same holds for the bounded molecular term. Thus after adding a sufficiently large constant times the norm squared, the forms and metrics agree to relative $o(1)$ under this identification. This justifies using (3) on the hard-core form domain without taking pointwise limits of divergent bare energies. Smooth functions supported away from intersections, with matching single-face traces, give dense Hilbert-space data there.

Scale distances by $1/\kappa$ and energies by $E_B$ from now on. The measure is $d\nu=dx+t\delta_0$, the boundary strength $1+t$, and the normalized one-body ground vector is

$$
\phi(x)=\frac{e^{-x}}{\sqrt{1/2+t}} .
$$

Completing the derivative square gives $q[u]+\|u\|_\nu^2=\int_0^\infty |u'+u|^2dx$. At fixed $N$ the restricted form is closed and bounded below by $-N$. Its local embedding on bounded cubes is compact by the usual $H^1$ compactness on the interior and on each one-zero face, separately.

## 2. Adding a boson without paying for all old pairs

Let $e_n=E_n/E_B$. Start with the radial ground state $\Phi_n$ below its breakup threshold, $e_n<0$, initially $n=1$. Form $U=\Phi_n\otimes\phi$ before enforcing the new pair restrictions. Let $0<t<1$ and define

$$
h(r)=\min(1,\max(0,\log(r/t)/L)),\qquad
F=\min_{1\le i\le n} h\big(\sqrt{x_i^2+x_{n+1}^2}\big)
$$

with $h(0)=0$. Then $FU$ satisfies every constraint. The product rule in the form and the eigenvalue equation for the old cluster tested against $F^2U$ give

$$
q_{n+1}[FU]-(e_n-1)\|FU\|^2
=\sum_i\int |U|^2|\partial_iF|^2\,dx_i\prod_{j\ne i}d\nu_j .
\tag{4}
$$

The derivative integration is over the open part of its own axis. Since $F$ treats old particles equally, the test remains symmetric in them. To enforce full symmetry replace the trial function by the square root of the permutation average of its squared modulus. This preserves its norm and the boundary potential, and decreases or preserves the gradient integral by the Euclidean norm inequality. Traces obey the same replacement.

Here is a marginal bound uniform in the old particle count. For each old coordinate the shifted-square identity gives $\|(\partial_i+1)\Phi_n\|^2=(e_n+n)/n\le1$ in the open-coordinate measure with all other measures unchanged. Thus $\|\partial_i\Phi_n\|\le2$ and the Hilbert-space-valued half-line estimate gives

$$
\sup_{x_i\ge0}\|\Phi_n(x_i,\cdot)\|^2\le
2\|\Phi_n\|_{dx_i}\|\partial_i\Phi_n\|_{dx_i}\le4.
$$

Here those norms include spectators, and the trace at zero is included. The fresh orbital has squared supremum at most two. Consequently the pair density in $U$ is bounded by eight relative to $\nu\otimes\nu$.

For one pair define

$$
A_L=\frac{2\pi}{L}+\frac8{L^2},\qquad
B_L=\frac{\pi+16t}{L}+4t^2 .
$$

With density bounded by **four**, its cutoff gradient energy is at most $A_L$ and its lost squared norm is at most $B_L$. Indeed the interior gradient integral before the density factor is $\pi/(2L)$ by polar coordinates on the quadrant. The two axes cost at most $2t\int_t^1 dr/(rL)^2\le2/L^2$. For norm loss use $1-h^2\le2|\log r|/L$ at $0<r<1$, integrate on the quadrant and its axes, and add the corner mass $t^2$. Taking the minimum over pairs costs at most the sum of their gradient squares almost everywhere, also on the faces, and an analogous union bound holds for lost mass.

For density eight this gives the step estimate

$$
e_{n+1}\le e_n-1+\frac{2n A_L}{1-2n B_L}
\qquad (2nB_L<1).
\tag{5}
$$

If $L\ge25n$, then $2n(A_L+B_L)<1$ directly. Thus (5) puts the next bottom strictly below $e_n$.

To justify induction, the radial essential spectrum begins no lower than $e_n$ at this step. A smooth two-function partition on each axis with an interior cutoff through radius $R$ and an exterior cutoff supported beyond $R$, transition width $R$, gives the localization identity by the derivative product rule. The total error is $O_N(R^{-2})$. In each piece having an exterior coordinate that coordinate has nonnegative free energy and the remaining interior coordinates are symmetric with their hard-core constraints, hence cost at least the corresponding smaller ground energy. The interior piece on the bounded cube is locally compact as above. Applying this to weakly null bounded-energy sequences and sending $R\to\infty$ gives the lower bound. A distant free boson realizes the threshold by symmetrized separated products. Higher partial waves are free spectators, so they cannot lower it. This proves (1).

## 3. Sharp leading coefficient for fixed particle count

For the upper bound start instead from $\phi^{\otimes N}$ and minimize the same cutoff over **all** $P=\binom N2$ pairs. The pair density bound is now four, and (4) yields

$$
\delta_N=e_N+N\le\frac{P A_L}{1-P B_L}
\quad(PB_L<1).
\tag{6}
$$

For a lower bound work in the unrestricted radial tensor space with $B=\sum_i(h_i+1)$, where $h_i$ is the one-body Hamiltonian of (3) in scaled units. Its vacuum is $G=\phi^{\otimes N}$ and $B\ge1$ on $Q=I-|G\rangle\langle G|$ since the one-body spectrum apart from $-1$ is nonnegative. Let $d$ now denote the normalized molecular vector supported at zero. Its one-body spectral law has atom $w=2t/(1+2t)$ at $-1$ and continuum density

$$
s(k)=\frac{2t}{\pi}\frac{k^2}{k^2+(1+t+tk^2)^2},\quad k>0
$$

with energy $k^2$. Indeed solving the inhomogeneous boundary equation for the decaying solution gives $\langle d,(h+z)^{-1}d\rangle=t/(\sqrt z+tz-1-t)$ for $z>1$. Its residue and boundary imaginary part give the displayed law.

For each pair put $v_{ij}=d_i d_j\otimes\phi_{\rm others}$ and $V=\sum_{i<j}v_{ij}$. Every normalized admissible $U$ has $\langle V,U\rangle=0$ while $\langle V,G\rangle=Pw$. By Cauchy-Schwarz with the positive form on $Q$, writing $\delta=\langle U,BU\rangle$ in form sense,

$$
(Pw)^2(1-\delta)\le(Pw)^2|\langle G,U\rangle|^2
\le \delta\langle QV,B^{-1}QV\rangle .
$$

In the spectral product basis a single continuum slot occurs in $N-1$ pairs with the same amplitude. Two continuum slots occur in just one pair. Hence

$$
\langle QV,B^{-1}QV\rangle=P[I_2+2(N-1)w I_1],
$$

$$
I_1=\int_0^\infty\frac{s(k)}{1+k^2}\,dk\le t,\qquad
I_2=\iint_{(0,\infty)^2}\frac{s(k)s(l)}{2+k^2+l^2}\,dk\,dl
\le\frac{2t^2}{\pi}(L+1).
$$

For the last bound use $s(k)\le(2t/\pi)/(1+t^2 k^2)$, so the product has denominator at least $1+t^2(k^2+l^2)$. The radial integral up to $1/t$ is at most $\frac12\log(1+1/(2t^2))$ and the remainder at most $1/2$. Thus for the bound radial cluster in (1),

$$
\delta_N\ge\frac{P w^2}{P w^2+(2t^2/\pi)(L+1)+2(N-1)w t}.
\tag{7}
$$

Equations (6) and (7) give (2). The reciprocal logarithm comes from the two-coordinate corner and its coefficient is fixed by the number of forbidden molecular pairs.

## 4. Checks and limits

Run `python -B -I -X utf8 check.py` with SciPy. It checks the step inequalities at several counts, compares the two-sided bounds to the leading coefficient, and tests the continuum spectral measure by separate quadrature and resolvent evaluation. The constants in (1) are conservative. Neither a fixed interval uniform in unbounded $N$ nor persistence across the intermediate detunings follows.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
