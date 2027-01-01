# Testing quadratic Majorana correlations of arbitrary states with bounded blocks

## Result

Write $B_{ab}=i c_ac_b$ for $a<b$ and $\Gamma(\sigma)_{ab}=\operatorname{Tr}(\sigma B_{ab})$. All norms on skew matrices are Euclidean on their **strict upper triangles**. Given two i.i.d. sources of arbitrary states on $m\ge2$ fermionic modes, consider the promise
$$
 \Gamma(\sigma)=\Gamma(\tau)
 \quad\text{or}\quad
 |\Gamma(\sigma)-\Gamma(\tau)|\ge s,\qquad 0<s\le 2\sqrt m .
$$
There is a nonadaptive test with error at most $1/3$ on every promised input using blocks of size at most $k\in[1,m]$ with
$$
 O\!\left(k+\frac{m^{3/2}}{\sqrt{k}\,s^2}\right)
$$
total copies. Each block uses just one of the two sources. The null need not be Gaussian, there is no small perturbation assumption and no Wick factorization is used. If $k\ge2$ and one can mix the two sources within a block, an alternative cost is
$$
 O\!\left(\frac{m}{s^2}+\frac{m^2}{k s^4}\right).
$$
In the joint model for $2\le k\le m$ one therefore has the combined bound
$$
 O\!\left(\frac{m}{s^2}\min\left\{\sqrt{m/k},1+\frac{m}{ks^2}\right\}\right).
$$
Indeed for $s^2\le\sqrt{m/k}$ the first bound absorbs $k$ and for larger $s^2$ the second is at most twice the square-root rate. In particular $s^2\ge m/k$ permits $O(m/s^2)$ copies. A known reference can simply be supplied locally. These are tests of quadratic correlations only. Arbitrary distinct states can have identical quadratic data.

This includes [PC-91701, proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17959). With one source maximally mixed, the canonical form of the quadratic Gibbs generator has coefficients $x_j$ on commuting disjoint pairs. Their eigenvalue signs are independent and uniform under normalized trace, since every nonconstant product is traceless. Consequently $|\Gamma|^2=\sum_j\tanh^2 x_j\ge (\tanh 1)^2r^2$ if $r^2=\sum_jx_j^2\le1$. For these Gibbs tests the additive $k$ is absorbed in the first rate, including radii up to one.

**Credit.** [Rubin, Conjecture 7.1 and Appendix I](https://arxiv.org/pdf/2612.19191v2) proposes the group measurement. [Denis Titov #18126](https://github.com/OpenRSI-Foundation/physics-commons/issues/18126) gives a proposed solution at the requested radius, also with resets. I use the grouping, random projection and independent batch statistic in [his proof, §§2,4,5](https://github.com/DTitovAI/physics-commons-research/blob/90c223b78d67476c30a23fb1d0c06a0504f5cc99/pc-91701/proof.md). I use [Rubin's Weyl-shift readout, Theorem 2.3, §§6 and 10](https://arxiv.org/pdf/2611.13428v4). The additional step is a directional **second** moment formula for that readout, followed by an averaged covariance-square bound valid even with arbitrary fourth-order correlations. The two-sample and larger-radius results follow without using the earlier block likelihood argument. No computational complexity bound is intended.

## 1. Directional noise of the shifted estimator

Consider $t$ copies of $d$ modes and $G(M)=\sum_{a<b} M_{ab}\sum_{\ell=1}^t B_{ab}^{(\ell)}$. For the unscaled Weyl-shift outcome in direction $M$, the first moment operator is $G(M)$ and its second moment operator satisfies
$$
 G(M)^2\ \preceq\ \mathsf M_2(M)\ \preceq\
 G(M)^2+2(t+4d)|M|^2 I. \tag{1}
$$

Here are details using the Lie algebra normalization of Rubin §6. Take $T_j$ the real skew coordinate of pair $(2j-1,2j)$, with $+1$ above the diagonal. Use the scaled bracket $[X,Y]_* = 2i(XY-YX)$ so $[G(X),G(Y)]=G([X,Y]_*)$, by the Majorana relations. Extend the inner product bilinearly over the complex numbers. The compact group acts on skew matrices by $\operatorname{Ad}_h M=hMh^T$ and on the tensor product by conjugation with $U_h$ of infinitesimal generator $-i G(Y)/2$ for $h=\exp(vY)$, differentiating in $v$. The spin lift's scalar ambiguity drops out.

It suffices to work on each irreducible summand separately. I use the standard highest-weight decomposition as stated in Rubin §6. Positive roots are $\beta=2(e_i\pm e_j)$ for $i<j$. Choose root vectors satisfying $E_{-\beta}=\overline{E_\beta}$ and $\langle E_\beta,E_{-\beta}\rangle=1$. Thus $[T_j,E_\beta]_*=\beta_j E_\beta$, and invariance gives $[E_\beta,E_{-\beta}]_*=\sum_j\beta_j T_j$. Let $v$ be a unit highest vector of weight $\lambda$, annihilated by the raising operators. Here $|\lambda_j|\le t$ since each $G(T_j)$ is a sum of $t$ signs. Set
$$
 l=\lambda+\sum_{\beta>0}\beta=\lambda+4(d-1,d-2,\ldots,0),\qquad
 P_h=U_h|v\rangle\langle v|U_h^\dagger .
$$
On an irreducible of dimension $n$, Schur averaging gives the POVM $n P_h\,dh$ with normalized Haar measure. Write $\mathcal Q(f)=n\int f(h)P_h\,dh$, $M_h=\operatorname{Ad}_{h^{-1}}M$, $m_j(h)=\langle T_j,M_h\rangle$, $y=l\cdot m(h)$ and $b_\beta=\langle E_\beta,M_h\rangle$. The readout is $y$, before division by $t$.

Let $L_Y$ be $2i$ times differentiation along $h\exp(vY)$, extended complex linearly. Then
$$
 L_Y M_h=[M_h,Y]_*,\quad L_Y P_h=U_h[G(Y),P_1]U_h^\dagger .
$$
Since $P_1G(E_{-\beta})=0$, applying $G(M)$ on the left of $P_h$ gives $(\lambda\cdot m)P_h+\sum_{\beta>0} b_\beta L_{E_{-\beta}}P_h$. Invariance yields
$$
 L_{E_{-\beta}} b_\beta=-\beta\cdot m,\qquad
 L_{E_{-\beta}} y=(\beta\cdot l)\overline{b_\beta}.
$$
Integrating by parts against Haar measure therefore gives, for any smooth scalar $f$,
$$
 G(M)\mathcal Q(f)=\mathcal Q\left(y f-
          \sum_{\beta>0}b_\beta L_{E_{-\beta}} f\right).
$$
Applying this first to $1$, then to $y$, recovers Rubin's first moment and gives
$$
 \mathcal Q(y^2)-G(M)^2
  =\mathcal Q\left(\sum_{\beta>0}(\beta\cdot l)|b_\beta|^2\right).
$$
Dominance gives $0\le\beta\cdot l\le4(t+4d)$ and the sum of positive-root squared coefficients is at most $|M|^2/2$ for real $M$. This proves (1), also for $d=1$ with the empty root sum. Multiplicity summands can be chosen within the simultaneous copy parity sectors because the generators commute with each copy's parity. This makes all group effects even in each copy.

## 2. A covariance bound without Gaussianity

Use the real symmetric uncentered moment matrix $C_{ef}=\operatorname{Re}\operatorname{Tr}(\sigma B_e B_f)$ on all $p=m(2m-1)$ pairs. It is positive semidefinite, has diagonal one, and vanishes on distinct pairs sharing one index. On disjoint pairs its entries are fourth-degree expectations up to signs. For a subset $S$ of Majorana indices let $c_S$ be the ordered product. We use the Leone–Bittel generating inequality as presented by Rubin in Lemma E.2 of [the testing paper](https://arxiv.org/pdf/2612.19191v2). To see directly the part needed here, the real part of
$$
 \operatorname{Tr}\!\left[\sigma^{\otimes2}\prod_{a=1}^{2m}
       (I+i\sqrt z\, c_a\otimes c_a)\right]
 =\sum_{S}(i\sqrt z)^{|S|}\operatorname{Tr}(\sigma c_S)^2
$$
is the series of nonnegative even-degree squared correlations with powers $z^{|S|/2}$. Odd terms have zero real part because ordered products are Hermitian or anti-Hermitian. Each factor has norm $\sqrt{1+z}$. At $z=1/m$ this gives
$$
 \sum_{|S|=4}|\operatorname{Tr}(\sigma c_S)|^2\le e m^2.
$$
The argument applies in every orthogonal frame.

Choose a Haar frame on the $2m$ Majoranas. Put $t=k$, partition into $\lfloor m/t\rfloor$ groups of $2t$ Majoranas and ignore the leftover modes. Let $P$ select within-group pairs in this frame and put $D=\lfloor m/t\rfloor t(2t-1)$. We have $mt\le D\le2mt$ by $m\le\lfloor m/t\rfloor(2t-1)$. Write $C_P$ for the compression in that frame. Then
$$
 \mathbb E_{\rm frame}\operatorname{tr} C_P^2\le D+6(D/p)e m^2\le12D. \tag{2}
$$
Indeed the six ordered pairings of each four-set give all off-diagonal squares. After a random permutation of the frame, the probability that both specified pairs survive is at most the probability $D/p$ that the first survives. Such permutation preserves the frame law. One can use signed permutations of determinant one as well.

Measure the groups by the product of the above POVMs with $d=t$, recording all Weyl-shift coordinates divided by $t$ as a vector $Z$. The group effects act on separate mode factors in group order by copywise evenness. This is one legitimate POVM even when groups of the input are correlated. For a fixed frame
$$
 \mathbb E Z=P\Gamma(\sigma),\qquad
 0\preceq\Sigma_\sigma=\operatorname{Cov}Z\preceq(C_P+10 I)/t .
$$
Indeed the cross-group second moment operators are products of the corresponding first moment operators. For a directional sum the extra noise in (1) is at most $10t$ times the squared direction norm before normalization. The physical variance of the summed generator on $t$ independent copies is $t$ times the one-copy variance, bounded by the uncentered moment. Consequently (2) implies
$$
 \mathbb E_{\rm frame}\operatorname{tr}\Sigma_\sigma^2\le132D/t^2.
$$
Here eigenvalue monotonicity suffices, without a matrix-square order assumption.

## 3. A two-sample test

In one frame independently measure one block from each source, forming the difference of their $Z$ vectors. Its mean is $\mu=P(\Gamma(\sigma)-\Gamma(\tau))$ in frame coordinates and its covariance $\Sigma$ satisfies $\mathbb E_{\rm frame}\operatorname{tr}\Sigma^2\le528D/t^2$ by the Frobenius triangle inequality squared. Put $M_0=Ds^2/(2p)$. Under the alternative the squared mean $h=|\mu|^2$ exceeds or equals $M_0$ with probability at least $1/36$. For clarity the frame average is $(D/p)|\Gamma(\sigma)-\Gamma(\tau)|^2$. Each coordinate has fourth moment at most nine times its second moment squared: write it as $u^T A v$ for the fixed skew difference and a Haar orthonormal pair. Conditional on $u$, $v$ is uniform in its orthogonal complement containing $A^T u$, giving a moment ratio at most three. The second factor of three follows from $\mathbb E(u^T H u)^2\le3(\mathbb E u^T H u)^2$ for $H=AA^T$ by spherical fourth moments. Cauchy–Schwarz for the coordinate squares and Paley–Zygmund give the stated probability, as in Titov §4.

Markov shows that $\operatorname{tr}\Sigma^2\le 40000 D/t^2$ fails with probability at most $528/40000<1/72$. Thus the alternative has probability at least $1/72$ of a frame with both properties. Take two independent batches of
$$
 b=\left\lceil10^5\sqrt D/(tM_0)\right\rceil
$$
differences each in that same frame. Their mean vectors have inner product $T$ with conditional expectation $h$ and variance $2\mu^T\Sigma\mu/b+\operatorname{tr}\Sigma^2/b^2$, by independence. Reject equality at $T\ge M_0/2$.

At the null $h=0$, averaging conditional Chebyshev over the frame bounds rejection by $4\cdot528/10^{10}$. On a good alternative frame $\|\Sigma\|_{\rm op}\le200\sqrt D/t$, so the conditional miss probability is at most $8\cdot200/10^5+4\cdot40000/10^{10}<0.02$. Preselect 256 independent frames and reject on any rejection. The union bound at the null and $(1-0.98/72)^{256}<1/3$ under the alternative give the required guarantee. Total copies are $1024tb=O(k+p/(\sqrt D s^2))$.

## 4. Larger signals with a joint block

For $k\ge4$ put $u=\min(\lfloor k/4\rfloor,\lceil m/s^2\rceil)$. In $2u$ copies, $u$ per source, let $A_e$ be the difference of empirical means of the operators $B_e$ between sources. Use two independent such sets of copies to measure the single Hermitian operator $\sum_e A_e\otimes A_e$ spectrally. Its mean is $h_0=|\Gamma(\sigma)-\Gamma(\tau)|^2$.

The complex one-copy covariance matrix $\mathcal C_{ef}=\operatorname{Tr}(\sigma B_e B_f)-\Gamma_e\Gamma_f$ has Frobenius norm $O(m)$. Its real part is bounded by the uncompressed fourth-moment calculation and $|\Gamma|^2\le m$ (diagonalize the skew matrix, each canonical correlation has modulus at most one). For the imaginary part, only distinct pairs sharing an index contribute. Each remaining pair correlation appears squared $2(2m-2)$ times in the sum. Thus the complex covariance $H$ of the $A_e$ satisfies $\|H\|_F=O(m/u)$. Writing $\Delta=\Gamma(\sigma)-\Gamma(\tau)$, the variance is
$$
 2\Delta^T H\Delta+\sum_{e,f}H_{ef}^2
 \le 2h_0\|H\|_F+\|H\|_F^2.
$$
This follows by multiplying the two independent factors in the observable's square, preserving operator order. No simultaneous readout of the $B_e$ is needed. Averaging $\lceil C(m^2/(u^2 s^4)+m/(u s^2))\rceil$ blocks at threshold $s^2/2$ gives the second bound by Chebyshev for sufficiently large absolute $C$, since $m/s^2\ge1/4$ and $\lfloor k/4\rfloor\ge k/7$.

For $k=2,3$, independently measure $\sum_e B_e\otimes B_e$ on three two-copy blocks of respective types $(\sigma,\sigma),(\tau,\tau),(\sigma,\tau)$. Combine their readings with weights $1,1,-2$ for mean $h_0$. Each block has second moment $O(m^2)$ by Cauchy–Schwarz on the two complex **uncentered** moment matrices, each of Frobenius norm $O(m)$ by the previous bounds. Thus $O(\lceil m^2/s^4\rceil)$ repetitions suffice, consistent with the stated rate for these two values of $k$. The two ranges are upper bounds only. I have no general optimality result for larger signals or for the two-unknown-source model.

## Research record

[PC-91701](https://openrsi.foundation/openrsi-physics/commons/p/PC-091701/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks 152 Spin(4) polar weight integrals, fourth moments on two to five modes, the variance of a four-copy observable, and scalar probability estimates. These finite tests do not certify the general representation identity.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
