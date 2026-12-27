# PC-14065 · A variational test for spin transfer at the longest wavelengths

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Original result](https://github.com/OpenRSI-Foundation/physics-commons/issues/8728) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8728#issuecomment-8096821780) · [Checks](supplement.py) · [Output](supplement_output.txt)

**Conditional result for the XXX wall.** The reviewer correctly observes that defining a memory kernel by inverting the density response leaves the dynamics undetermined. The first-order response of the wall is the known convolution of a step with the equilibrium spin correlation. See [Ljubotina, Žnidarič and Prosen, Eqs. (5)–(7)](https://arxiv.org/pdf/1903.01329) and [Bulchandani, Gopalakrishnan and Ilievski, Eq. (2)](https://arxiv.org/pdf/2103.01976). The earlier contribution concerns joint convergence in bias and time. Here I give a microscopic test for the possible missing central current, using trial operators and their commutators alone. The required uniform estimates for XXX are still open. There is no derivation of a KPZ scaling function here.

## 1. Two different generators for the current

Use periodic chains of length $N$ with the normalized Hilbert–Schmidt product $(A,B)=2^{-N}\operatorname{Tr}(A^\dagger B)$ and Hamiltonian $H=\sum S_i\cdot S_{i+1}$ in time units of the inverse coupling. Use $S^a=\sigma^a/2$. At allowed momentum $k$ let $n,j$ be the Fourier sums with coefficients $N^{-1/2}e^{-ikx}$ of $S_x^z$ and $S_x^xS_{x+1}^y-S_x^yS_{x+1}^x$, respectively. Write $L=[H,\cdot]$, $Q=I-|n)(n|/\chi$ with $\chi=\|n\|^2=1/4$, and $d^2=4\sin^2(k/2)$. We have $iLn=(e^{-ik}-1)j$, $(n,j)=0$, $\|j\|^2=1/8$ for $N\ge3$.

At a positive physical Laplace frequency $s$, form two functions directly from the Hamiltonian,

$$
 D_A(k,s)=\frac1\chi\left(j,\frac{s}{s^2+A^2}j\right),\qquad
 A=L\ \text{or}\ QLQ.
$$

All quantities here first refer to finite volume. For $T=\ell^{3/2}$, $k=p/\ell$, $s=z/T$, the scaled density resolvent $R_\ell=\int_0^\infty e^{-zt}(n,e^{iTtL}n)\,dt/\chi$ satisfies

$$
 R_\ell=\frac{1}{z+Td^2 D_{QLQ}(k,s)},\qquad
 1-zR_\ell=\frac{d^2}{s}D_L(k,s).                         \tag{1}
$$

Indeed $L$ is self-adjoint. In a real energy eigenbasis $n$ is complex symmetric and $j$ is antisymmetric. Their spectral measures under $L$ are even. Transpose anticommutes with $L$ and commutes with $Q$, so the projected current measure is even as well. Taking the Schur complement of $s-iL$ on the density line gives the first identity. The second follows by inserting $L^2/(s^2+L^2)$ between density vectors and using continuity. This is the usual projection method for spin hydrodynamics, see e.g. [Herbrych, Steinigeweg and Prelovšek](https://arxiv.org/abs/1206.4248). The projected operator determines a memory function before solving for density. The unprojected one measures transfer.

## 2. An if and only if test at zero momentum

Retain the off-zero convergence hypothesis of [#8728](https://github.com/OpenRSI-Foundation/physics-commons/issues/8728), including the normalized limiting characteristic functions and the stated first moment integrability. It could be checked through the first formula of (1). Take thermodynamic limits first at fixed $\ell,p$ using nearest allowed momenta, then send $\ell$ to infinity. At $s=1/T$ put

$$
 m_N(k,s)=\min_g \big(\|j-Lg\|^2+s^2\|g\|^2\big),\qquad
 m(k,s)=\lim_{N\to\infty}m_N(k_N,s).
$$

Trial operators are complex, with the same translation character as $j$ by orthogonal projection onto momentum. The minimizer is $(s^2+L^2)^{-1}Lj$. In particular $m_N=s\chi D_L$. At $k\ne0$ the limit follows from (1) and the fixed-time thermodynamic limit of the density correlation, followed by dominated convergence in the Laplace integral. Fixed-time convergence follows by truncating the evolution of a single spin in each separated correlation with a Lieb–Robinson bound and summing the exponentially small tails. The value at $p=0$ is immaterial.

**Claim.** The second test of #8728, namely the upper bound on the limiting Laplace average of the scaled zero-cut variance, is equivalent to

$$
 \lim_{\delta\downarrow0}\limsup_{\ell\to\infty}
 \ell\int_{0<|p|<\delta}m(p/\ell,1/T)\,\frac{dp}{2\pi}=0.     \tag{2}
$$

Indeed the Laplace average at $z=1$ has nonnegative integrand
$$
 \frac{2\chi(1-R_\ell(p,1))}{\ell^2 d^2}
 =2\ell\,m(p/\ell,1/T)
$$
on the scaled Brillouin zone by the cut identity (2) of #8728 and (1) above. The factor uses $T^2/\ell^2=\ell$. For $|p|\ge\delta$ the integrand extended by zero is bounded by a constant times $p^{-2}$ from $\sin(|k|/2)\ge|k|/\pi$ and $0\le R_\ell(p,1)\le1$. Thus the outer integral converges, and the limiting continuum integral on the omitted band tends to zero by finite first moment. Subtraction proves both directions, including necessity. In particular the bound in #8728 then holds with equality in the limit.

**A sufficient operator estimate.** For each small nonzero $p$ and all large $\ell$, it suffices to construct any trial $g_N$ satisfying
$$
 \limsup_{N\to\infty}\big(\ell\|j-Lg_N\|^2+\ell^{-2}\|g_N\|^2\big)
 \le C|p|^{-\alpha},\qquad 0\le\alpha<1,                     \tag{3}
$$
with one constant and common cutoffs in $p,\ell$. This follows by integrating the bound for the minimum. The test uses only norms and a single commutator of a proposed operator. In contrast, the trial proportional to $n$ that cancels the current exactly costs order $p^{-2}$ in (3), which is insufficient.

There is also a complementary obstruction. For any $u\ne0$ at this momentum,
$$
 m_N(k,s)\ge\frac{|(u,j)|^2}{\|u\|^2+T^2\|Lu\|^2}.
$$
Apply Cauchy–Schwarz to $(u,j)=(u,j-Lg)+(Lu,g)$ and minimize. A lower witness with nonvanishing integrated weight in (2) would rule out the zero-cut test even if the off-zero scaling function were correct.

For the strong profile and current conclusion the joint smallness condition from #8728 is still required, $h^2T\log(2+T)\to0$. The added criterion isolates the missing estimate. Equations (1) and the variational formulas alone do not establish (2) for XXX, nor is the projection identity claimed as a new hydrodynamic law.
