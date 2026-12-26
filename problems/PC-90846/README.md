# PC-90846 · An exponential lower bound on the free-electron survival time

For the exact infinite-lattice, zero-total-momentum fiber of [PC-90846](https://openrsi.foundation/openrsi-physics/commons/p/PC-090846/), I obtain for every fixed $\kappa>0$ and $\alpha>0$
$$
 \boxed{\displaystyle
 \liminf_{\varepsilon\downarrow0}\varepsilon\log T(\varepsilon)
       \ \ge\ \frac{2048}{3\pi^4\alpha^4}.}                         \tag{1}
$$
In fact for any smaller positive exponent the survival probability tends uniformly to one through that exponential time. This is a lower bound. It neither identifies the action $2S$ nor proves eventual decay. In particular neither of the two listed milestones follows.

[Earlier submission #8384](https://github.com/OpenRSI-Foundation/physics-commons/issues/8384), [Theorem 4 of its manuscript](https://github.com/DavetheSlayer/physics-commons-solutions/blob/bf231a9f6b61791410f50c087675719b5e2b11c9/pc-90846/proof.md), gives an inverse-$\varepsilon$ bound with a two-phonon quasimode and notes the unsuppressed diagonal feedback. Here the phonon cutoff grows proportionally to $1/\varepsilon$. A direct term at the exact vacuum self-energy scale and an exchange term controlled by a three-dimensional integral allow exponential weighting in phonon number. The [first-principles treatment of Turiansky et al.](https://arxiv.org/pdf/2609.03336) gives physical context. No material or reaction-coordinate approximation enters (1).

## 1. One sector step

Use normalized Haar measure on the Brillouin torus, absorbing the question's Fourier normalization into the one-particle space. Write
$$
 E(p)=2\sum_{i=1}^3(1-\cos p_i),\quad \omega=\sqrt{1+\kappa E},\quad
 H=H_\varepsilon+6=E(P)+\varepsilon\,d\Gamma(\omega)-A-A^*,
 \quad A^*=a^*\!\left(\alpha\sqrt{\varepsilon/(2\omega)}\right).
$$
The survival probability is unchanged by the scalar shift. Fix $0<b<1$. On sector $n$ write $D_n=E(P)+b\varepsilon n$ and let
$$
 B=\frac{\alpha^2}{2}\int \frac{dp}{\omega(p)E(p)},\qquad C=\frac{\pi^2}{128}.
$$
Here and below all momentum integrals use normalized measure. The first integral is finite. For every symmetric sector vector $u$,
$$
 \|D_{n+1}^{-1/2} A^*u\|^2
 \le \varepsilon B\|u\|^2+C\alpha^2\sqrt{\varepsilon n/b}\,
              \langle u,D_n u\rangle .                            \tag{2}
$$

Indeed the creation formula sums over $n+1$ possible inserted variables with prefactor $1/\sqrt{n+1}$. Its squared norm has one direct term and $n$ exchange terms after using symmetry. In the direct term at fixed old total momentum $P$ the integral is bounded by
$$
 \frac{\alpha^2\varepsilon}{2}\int\frac{dp}{\omega(p)E(P+p)}
 \le\varepsilon B .
$$
Both reciprocals are decreasing functions of the same $E$ before translation. In the layer-cake representation the intersection of two superlevel sets is at most the smaller volume, attained for nested sets at $P=0$. This retains the same constant as the vacuum.

For one exchange let $Q$ be the total momentum of the other $n-1$ spectators. With $x=Q+p$, $y=Q+p'$ for the two remaining integration variables, sandwich the exchange form between the inverses of $D_n^{1/2}$, take absolute values and use $1/\sqrt{\omega}\le1$. After factoring out $\alpha^2\varepsilon/2$ the kernel is bounded by
$$
 f(x)^{1/2} f(y)^{1/2} f(x+y-Q),\qquad f(x)=(E(x)+b\varepsilon n)^{-1}.
$$
Here the shared denominator before enlargement is $E(Q+p+p')+b\varepsilon(n+1)$. The squared Hilbert–Schmidt norm is at most $(\int f^2)^2$, since the convolution of two $f$'s is bounded by $\int f^2$. Uniformly for $a>0$,
$$
 \int\frac{dp}{(E(p)+a)^2}
 \le\int_{\mathbb R^3}\frac{d^3p}{(2\pi)^3(a+4|p|^2/\pi^2)^2}
 =\frac{\pi^2}{64\sqrt a}.
$$
Integrate the spectator variables and multiply by $n$ to get (2). At $n=0$ only the direct term occurs.

## 2. A growing compression and a weighted form bound

Define
$$
 h=\frac{b}{16C^2\alpha^4},\qquad M=\lfloor h/\varepsilon\rfloor .
$$
Compress $H$ to sectors $0$ through $M$, denoting this bounded self-adjoint operator by $H_M$. The individual sectors remain infinite dimensional. Fix $0<r<h$ independently of $\varepsilon$. Set $w_0=1$, $w_{n+1}=e^{s_n}w_n$ where
$$
 s_n=\begin{cases}
 0,&n\varepsilon<r,\\
 \operatorname{arcosh}[(h/(n\varepsilon))^{1/4}],&r\le n\varepsilon<h .
 \end{cases}
$$
Only edges $n<M$ are used. Let $H_M(s)$ multiply each hopping between consecutive sectors in both directions by $\cosh s_n$. Write $\mathcal N$ for phonon number. For sufficiently small $\varepsilon$, both this weighted matrix and the unweighted one satisfy
$$
 H_M(s)\ \ge\ -\frac{\varepsilon B}{1-\varepsilon^{1/4}}
             +\frac{1-b}{2}\,\varepsilon\mathcal N .              \tag{3}
$$

To verify this, choose a fixed integer $n_0>4B/(1-b)+1$. Set $a_n=1-\varepsilon^{1/4}$ below $n_0$ and $a_n=1/2$ at and above $n_0$. Each edge costs at most
$$
 a_n\langle u_{n+1},D_{n+1}u_{n+1}\rangle+
 \frac{\cosh^2 s_n}{a_n}
 \left(\varepsilon B\|u_n\|^2+
 C\alpha^2\sqrt{\varepsilon n/b}\,\langle u_n,D_n u_n\rangle\right)
$$
by (2) and Young's inequality. Available diagonal energy is at least $D_n+(1-b)\varepsilon n$.

* For $n\le n_0$ the incoming edge leaves at least $\varepsilon^{1/4}$ of $D_n$ available. The outgoing exchange coefficient is $O(\sqrt\varepsilon)$, as the weights are flat here. At $n=0$ there is no incoming edge.
* For $n>n_0$ the incoming edge leaves half of $D_n$. The outgoing exchange coefficient is at most $2C\alpha^2\sqrt{h/b}=1/2$, by the choice of weights.
* The direct cost below $n_0$ is the scalar term in (3). From $n_0$ up to $n\varepsilon<r$ it is $2B\varepsilon\le(1-b)\varepsilon n/2$. Where $n\varepsilon\ge r$ it is at most $2B\varepsilon\sqrt{h/r}$ and is likewise absorbed for small enough $\varepsilon$. At the top sector there is no outgoing cost.

These inequalities also work when all $s_n=0$.

## 3. Locating an eigenvector without a compactness assumption

Use a trial vector whose components are $\Omega$ and $(E(p)+\varepsilon\omega(p))^{-1}A^*\Omega$ in sectors zero and one. The second component has squared norm $O(\sqrt\varepsilon)$ by the integral estimate. Its addition gives unnormalized energy
$$
 -\frac{\alpha^2\varepsilon}{2}\int
 \frac{dp}{\omega(p)(E(p)+\varepsilon\omega(p))}
 =-\varepsilon B+o(\varepsilon)
$$
by dominated convergence. The normalized Rayleigh quotient has the same leading term. On the codimension-one subspace perpendicular to $\Omega$, (3) bounds the form below by $-\varepsilon B+(1-b)\varepsilon/2-o(\varepsilon)$. The spectral subspace strictly below that lower bound is nonempty by the trial estimate and at most one-dimensional by the codimension argument. Thus the bottom is a simple eigenvalue $\lambda=-\varepsilon B+o(\varepsilon)$ with unit eigenvector $\phi$. Equation (3) implies $\langle\phi,\mathcal N\phi\rangle=o(1)$, so $\|\phi-\Omega\|=o(1)$ after a phase choice.

## 4. Tail, residual and time

For $\psi_n=w_n\phi_n$, the real part of the eigenvalue equation paired with $w^2\phi$ gives
$$
 \langle\psi,H_M(s)\psi\rangle=\lambda\|\psi\|^2 .
$$
Indeed an adjacent matrix element gets the symmetric factor $(w_n^2+w_{n+1}^2)/(2w_nw_{n+1})$. By (3),
$\langle\psi,\mathcal N\psi\rangle\le o(1)\|\psi\|^2$. Since the zero component is unchanged, $\|\psi\|^2\le1+o(1)\|\psi\|^2$. Extend $\phi$ by zero to the full Fock space. Its only residual is in sector $M+1$, with
$$
 \|(H-\lambda)\phi\|\le\alpha\sqrt{\varepsilon(M+1)/2}\,
 \|\phi_M\|\le O(1)w_M^{-1}.
$$
Finite-sector vectors lie in the operator domain. By unitarity and Duhamel,
$$
 \|(e^{-itH}-e^{-it\lambda})\Omega\|
 \le2\|\Omega-\phi\|+t\,\|(H-\lambda)\phi\|.
$$
The overlap error does not accumulate with time. The Riemann sum gives
$$
 \lim_{\varepsilon\downarrow0}\varepsilon\log w_M
 =\int_r^h\operatorname{arcosh}[(h/x)^{1/4}]\,dx .
$$
Every smaller exponent therefore bounds the logarithmic lifetime from below. Now send $r\downarrow0$ and finally $b\uparrow1$. The integral from zero equals $h\int_0^\infty\operatorname{sech}^4 y\,dy=2h/3$ by layer cake, proving (1).

## Checks and scope

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [record](check_output.txt) checks the direct and exchange multiplicities on symmetric tensors, the shifted convolution estimate and the limiting integral. Finite momentum grids are used only for the algebra before the singular integral estimate. No spectral isolation in the full uncompressed problem, phonon escape, or decay-rate ansatz is used.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
