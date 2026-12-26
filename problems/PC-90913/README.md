# PC-90913 · A linear lower time scale for destruction of the Langevin polaron

**Partial theorem.** In the precise [open-chain benchmark](https://openrsi.foundation/openrsi-physics/commons/p/PC-090913/), with $\eta=0.456$, $\chi=1$, $\omega=0.5$, $\gamma=1.5$, put $\epsilon=\kappa_0 x/N$. For each fixed $x>0$, for all sufficiently large $N$ and all $t\ge1$,

$$
 \mathbb P(\tau_{\rm dest}\le t)
 \le C \exp\{-c/(\epsilon t)\},\qquad
 \liminf_{N\to\infty}\frac{\kappa_0 x}{N}\bar\tau(N,x/N)\ge c_*>0. \tag{1}
$$

Constants can be chosen independently of $x$, with the threshold on $N$ depending on $x$. In fact the bound applies to loss of a small fixed neighbourhood of the initial electronic state modulo phase, before applying any dwell condition. Hence sublinear algebraic lifetimes are impossible. The theorem gives no upper bound on the mean, and does not distinguish exponential, stretched-exponential or at-least-linear algebraic times.

The model and benchmark come from [Fialko and Lakhno, Sec. 2 and Fig. 4](https://arxiv.org/pdf/2007.02049). [The equilibrium energy comparison](https://arxiv.org/abs/1402.1129) alone does not estimate the probability in (1). The difficulty in a direct energy argument is the Ito injection $N\gamma\epsilon$, of order one. Below, two functions of the instantaneous noise and cold state reduce the drift cost to order $\epsilon$ plus a cubic remainder without an extensive trace factor.

## 1. A uniform well for the zero-temperature flow

Write $p_j=|b_j|^2$, $A$ for the open hopping matrix with nearest-neighbour entries $\eta$, and
$$
 E(b)=b^*A b-2\|p\|_2^2,\quad
 H(b,q,v)= E(b)+\tfrac12\|v\|_2^2+
             \tfrac{\omega^2}{2}\|q+4p\|_2^2 .
$$
For now $q,v$ are the cold lattice displacement and velocity with no Langevin force. The cold dynamics dissipates $H$ at rate $-\gamma\|v\|^2$. Take any global electronic minimizer $\phi$ on the complex unit sphere. Our argument does not require uniqueness or a centering convention. Its equilibrium in the phase quotient has $q=-4p(\phi),v=0$.

Let $P=\max p_j(\phi)$. A trial vector on two adjacent sites with opposite signs and $2|\phi_1\phi_2|=\eta/2$ gives $E_0\le-2-\eta^2/4$ for the minimum. Therefore $P\ge(2+\eta^2/4-2\eta)/2>0.57$. For $a_j=|\phi_j|$, extended by zero, telescope $a_j^2$ up to a maximum and down from it. Cauchy–Schwarz on all differences gives
$$
 2P\le\|a-Sa\|_2\|a+Sa\|_2=2\sqrt{1-\langle a,Sa\rangle^2}
$$
for the shift $S$. Consequently
$$
 2+\eta^2/4\le 2(P^2+(1-P)^2)+2\eta\sqrt{1-P^2}.
$$
On $[0.57,0.9]$ the right side has maximum at an endpoint (its derivative is concave, negative on the left endpoint and positive on the right). Both endpoints violate the inequality. Thus $P>0.9$.

Use $b(z)=\sqrt{1-\|z\|^2}\phi+z$ in the gauge $\phi^*b>0$, with $\phi^*z=0$. For the multiplier $\mu=E_0-2\sum p_j(\phi)^2<-3.62$, the quadratic coefficient of $E-E_0$ is
$$
 z^*(A-\mu)z-4\sum_j p_j(\phi)|z_j|^2
 -8\sum_j(\operatorname{Re}\overline{\phi_j}z_j)^2.
$$
The peak component of $z$ has squared modulus at most $(1-P)\|z\|^2$, by projecting its coordinate vector. Thus the weighted sum with weights $p_j(\phi)$ is at most $2(1-P)\|z\|^2$. The quadratic coefficient is at least $(3.62-0.912-2.4)\|z\|^2$. Completing the square in $H$ retains uniform coercivity, since $\|Dp(\phi)\|\le2$ and the resulting linear shear and its inverse have bounded norms.

In the real Euclidean variables $Y=(z,q+4p(\phi),v)$ let $F$ be the cold vector field, $h=H-E_0$ and $Q$ the Hessian of $h$ at zero. Uniformly in $N$ we have $cI\le Q\le CI$ and $DF(0)^TQ+QDF(0)\le0$ by cold dissipation. All derivatives of fixed order needed below are uniformly bounded on a small fixed ball. Indeed $A$ has norm $\le 2\eta$, pointwise products satisfy $\|ab\|_2\le\|a\|_2\|b\|_2$, and gauge fixing a tangent vector $w$ at $b$ subtracts $ib\,\operatorname{Im}(\phi^*w)/(\phi^*b)$ before projection off $\phi$. Its denominator stays bounded away from zero.

For any small fixed $\alpha>0$ shrink the ball until the symmetric part of $DF$ in the $Q$ metric is bounded above by $\alpha I$ in orthonormal metric coordinates. There is a cold invariant well $U$ given by the component of $\{h<h_*\}$ about zero inside the ball, with $h_*>0$ independent of $N$ by coercivity. On its closure the peak stays above $1/4$. For the cold flow $\Psi_s$,
$$
 \|D\Psi_s\|\le C e^{\alpha s},\qquad
 \|D^2\Psi_s\|\le C_\alpha e^{2\alpha s} .                  \tag{2}
$$
These follow by differentiating the flow once and then using variation of constants with the bounded second derivative of $F$. We can use a slightly larger well in obtaining these bounds, to include the stopping boundary.

## 2. Separating the bulk thermal energy

Write the actual displacement and velocity as $(q,v)+(a,r)$ with independent unforced-by-charge oscillators
$$
 da=r\,dt,\qquad dr=(-\omega^2 a-\gamma r)\,dt+\sqrt{2\gamma\epsilon}\,dW.
$$
Here $Z=(a,r)$ starts in the stationary product Gaussian, exactly the initial perturbations in the question. The cold coordinates $(q,v)$ now respond to the **actual** $p$, starting at cold equilibrium. Thus $Y(0)=0$ and, up to leaving the well,
$$
 \dot Y=F(Y)+G(Y)Z,\qquad
 \dot h=-\gamma\|v\|^2+f(Y,Z),\qquad f=-\chi\,a\cdot j(b),
$$
where $GZ$ is the gauge projection of $-i\chi\,a\odot b$ into the electronic coordinates, and $j_i=2\operatorname{Im}(\bar b_i(Ab)_i)=\dot p_i$. The diagonal term does not affect $j$. The displayed power follows by differentiating $H$, or by removing the thermal potential $\chi a\cdot p$ from the electronic energy.

Write $|Z|_\infty$ for the largest absolute component and $\|\cdot\|_{\rm HS}$ for Hilbert–Schmidt norm over real coordinates. Uniform bounds needed below are
$$
 \|j\|_1+\|Dj\|_{2\to1}+\|D^2 j\|_{2,2\to1}
 +\|Dj\|_{\rm HS}+\|G\|_{\rm HS}\le C,\qquad
 \|GZ\|_2+\|(DG)Z\|_{2\to2}\le C|Z|_\infty .              \tag{3}
$$
Here $j$ denotes also its composition with the chart. For the first bounds use Cauchy–Schwarz on products of two square summable vectors. The derivative of $j$ is a sum of multiplication by $Ab$ and multiplication by $b$ after $A$, up to conjugations, projection and fixed factors. The squared Hilbert–Schmidt norm of a diagonal multiplication is the squared Euclidean norm of its diagonal. The same estimate applies to the thermal coupling before the bounded gauge projection. No factor of $N$ is needed.

## 3. Two deterministic correctors

Let $B_s$ be the deterministic oscillator flow on $Z$. It acts site by site and has norms on both $\ell^2$ and $\ell^\infty$ at most $C e^{-\lambda s}$ for some $\lambda>0$, since $\omega,\gamma>0$. Choose $0<4\alpha<\lambda$ in (2). Denote the derivative along $(\Psi_s,B_s)$ by $L_0$ and write $L_1=(GZ)\cdot D_Y$. The full generator is $L_0+L_1+\gamma\epsilon\Delta_r$.

Define the linear and quadratic functions of $Z$
$$
 P_1(Y,Z)=\int_0^\infty f(\Psi_sY,B_sZ)\,ds,\qquad
 P_2(Y,Z)=\int_0^\infty (L_1P_1)(\Psi_sY,B_sZ)\,ds.
$$
By shifting the integration limits $L_0P_1=-f$ and $L_0P_2=-L_1P_1$. Equations (2)–(3) bound $P_1$ and its first two $Y$ derivatives by $C|Z|_\infty$ since the integrands cost at most $C e^{(2\alpha-\lambda)s}|Z|_\infty$. Similarly $P_2$ and its first $Y$ derivative are bounded by $C|Z|_\infty^2$. These give the regularity needed for Ito's formula, with finite variation in $Y$. By polarization of the quadratic form and duality between $\ell^\infty$ and $\ell^1$,
$$
 \|\nabla_r(P_1+P_2)\|_2\le C(1+|Z|_\infty).
$$

The trace estimate requires more. Write $P_1=\langle T(Y),Z\rangle$. Then
$$
 \|DT\|_{\rm HS}\le C\int_0^\infty e^{-\lambda s}\|Dj(\Psi_sY)\|_{\rm HS}
                              \|D\Psi_s\|\,ds\le C.
$$
The matrix of $L_1P_1$ is $DT(Y)G(Y)$, with trace norm bounded by the product of the Hilbert–Schmidt norms. Integrating its conjugation by $B_s^T$ and $B_s$ gives a uniform trace norm bound for the matrix of $P_2$. In particular $|\Delta_r P_2|\le C$, including after restricting to the velocity variables. The corrected drift therefore satisfies
$$
 (L_0+L_1+\gamma\epsilon\Delta_r)(h+P_1+P_2)
 \le -\gamma\|v\|^2+C(|Z|_\infty^3+\epsilon).             \tag{4}
$$

## 4. Exit probability

For $1\le t\le a_0/\epsilon$ stop at the first well exit or the first $|Z|\!_\infty$ exceeding $b_0 t^{-1/3}$, or at $t$. On paths with no thermal threshold crossing, the endpoint corrections cost at most $C(b_0+b_0^2)$ and the positive drift costs at most $C(b_0^3+a_0)$. Choose $b_0,a_0$ small compared with $h_*$. If the well is exited, the stopped Ito martingale must then exceed $h_*/2$. Its quadratic variation is at most $C\epsilon t$ (zero on an immediate thermal stop). The exponential martingale bound costs at most $\exp[-c/(\epsilon t)]$.

Over each unit interval, variation of constants expresses a single thermal pair as $B_s$ times its Gaussian initial value plus $B_s$ times a Gaussian martingale with quadratic variation at most $C\epsilon$ per component, using $B_{-s}$ only for $0\le s\le1$. A union bound over sites and unit intervals bounds the thermal stop probability by
$$
 C N(t+1)\exp[-c/(\epsilon t^{2/3})].
$$
Uniformly up to $a_0/\epsilon$, the exponent is at least a constant times $\epsilon^{-1/3}$. At fixed $x$ this absorbs $\log[N(t+1)]$ for large $N$, and $t^{-2/3}\ge t^{-1}$. This proves (1) in the stated time interval, and a larger prefactor extends it trivially to later times. Survival inside the well prevents destruction even without the required dwell. For the expectation take a sufficiently small fixed multiple of $1/\epsilon$ so that survival is at least one half. No finite-horizon approximation to the SDE entered the proof.

## Reproduction

Run `python -B -I -X utf8 check.py`. The [script](check.py) checks the well inequality, the projected linear dissipation and the two corrector equations in a finite quadratic expansion. It does not estimate a mean waiting time. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
