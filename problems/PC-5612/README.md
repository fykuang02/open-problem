# Concentration of nonlinear mesoscopic count statistics in embedded fermionic ensembles

**Partial result for PC-5612.** Fix $1<k<m$ with $2k>m$. Write $r=m-k$, $a=2k-m>0$, $N=\binom{\ell}{m}$. The result covers both the orthogonal and unitary ensembles, including the two-body, three-fermion case. Let $F(x)$ be the ensemble-mean number of eigenvalues up to $x$ in the normalization below. Thus $F$ is the ensemble unfolding. Put
$$
 C_x=\#\{j:x<E_j\le x+h\},\qquad L_x=F(x+h)-F(x).
$$
Use $h=\ell^{-\beta}$ with $0<\beta<2a/3$. Slide the starting energy uniformly over an interval $I$ of length $w$ in a fixed compact subset of $(-2,2)$. For any 1-Lipschitz test $f$, define
$$
 T_f=\frac1w\int_I f\left(\frac{C_x-L_x}{\sqrt{L_x}}\right)\,dx .
$$
These are counts on unfolded windows $(F(x),F(x+h)]$ with exact expected counts $L_x$, which can vary with $x$. Then uniformly in these energies
$$
 L_x=(1+o(1))Nh\,\frac{\sqrt{4-x^2}}{2\pi},\qquad
 {\rm Var}(T_f)\le C\,\ell^{-a+\beta}/w^2. \tag{1}
$$
In particular $T_f-E T_f\to0$ in probability if $w\gg\ell^{-(a-\beta)/2}$. For three fermions and two-body interactions one can take $h=\ell^{-1/2}$ and $w=\ell^{-1/8}$, giving variance $O(\ell^{-1/4})$. The square-root scale tests count **fluctuations**, without assuming that it is the true standard deviation.

This does not prove convergence of nearest-neighbor gap frequencies, count laws on windows of fixed unfolded length, or self-averaging at a finer fluctuation scale. Sampling starts uniformly in original energy is part of the statement. Compare [Kota's bivariate moment analysis](https://arxiv.org/abs/2208.11312), the [embedded ensemble review](https://arxiv.org/abs/cond-mat/0207656) and the [shell-model review](https://arxiv.org/abs/2606.29210). The estimates here use a low-rank covariance map, with a separate bound for the orthogonal correction, rather than truncating a moment expansion.

## 1. Two embedding estimates

For size-$j$ subsets $A,B$ use increasing wedge bases. Let $\Phi_j$ embed a matrix $X$ on the $j$-fermion space into the $m$-fermion space:
$$
 (\Phi_j X)_{IJ}=\sum_{\substack{S\subset I\cap J\\|S|=m-j}}
 \epsilon(I\setminus S,S)\epsilon(J\setminus S,S)
 X_{I\setminus S,J\setminus S}.
$$
Here $\epsilon(A,S)$ is the sorting sign of the concatenation. For the Hilbert–Schmidt norm we have
$$
 \|\Phi_j\|_{HS\to HS}^2\le b_j:=\binom mj\binom{\ell-j}{m-j}.
$$
Indeed each entry has at most $\binom mj$ summands, and each input entry occurs at most $\binom{\ell-j}{m-j}$ times. Equality follows by taking the identity.

Take $H=b_r^{-1/2}\Phi_k X$, with $X$ standard GUE (off-diagonal complex variance one, diagonal variance one) or GOE (off-diagonal real variance one, diagonal variance two). As a map of independent standard real Gaussians into Hilbert–Schmidt space its squared Lipschitz constant is at most $2 b_k/b_r=O(\ell^{-a})$.

Write $\mathcal S[T]=E(HTH)$ for deterministic $T$. In the unitary case,
$$
 \mathcal S_0=b_r^{-1}\Phi_r\Phi_r^* .
$$
Indeed in $H_{IU}T_{UV}H_{VJ}$ a nonzero covariance requires
$I=A\cup S,\ U=B\cup S,\ V=B\cup S',\ J=A\cup S'$
with disjoint unions of a $k$-set and an $r$-set. The four wedge signs are unchanged if the order of the two sets is reversed in all four, giving precisely the stated composition. Thus $\mathcal S_0$ is a positive semidefinite Hilbert–Schmidt contraction, fixes the identity by equality above, and has rank at most $\binom{\ell}{r}^2$.

The real law adds a pairing $\mathcal R$ with
$I=A\cup S,\ U=B\cup S,\ V=A\cup S',\ J=B\cup S'$.
For fixed $I,J$ there are at most $\binom mr^2$ choices for $S,S'$, and likewise for fixed $U,V$. Row and column sums of absolute coefficients show that
$\|\mathcal R\|_{HS\to HS}\le\binom mr^2/b_r=O(\ell^{-k})$.
Use $\mathcal R=0$ in the complex case.

## 2. A mesoscopic mean law

Set $G=(H-z)^{-1}$, $\eta=\Im z>0$, $s=E\,{\rm Tr}(G)/N$. Signed orbital permutations imply $E G=sI$: flipping one orbital kills each off-diagonal expectation with different occupations there. The same symmetry and the resolvent identity give $E G^*G=I\Im s/\eta$. Gaussian integration by parts applied to $HG=I+zG$ yields
$$
 1+zs=-N^{-1}E\,{\rm Tr}((\mathcal S_0+\mathcal R)[G]G).
$$
Indeed differentiating $G$ in a Gaussian direction with matrix $D$ gives $-GDG$ and the sum of maps $T\mapsto DTD$ is $\mathcal S$.

For deterministic $\|Q\|_{HS}=1$, Gaussian Poincaré and the first embedding estimate give
$$
 E|{\rm Tr}(Q^*(G-sI))|^2
 \le C\ell^{-a} E\|GQ^*G\|_{HS}^2
 \le C\ell^{-a}\eta^{-3}\Im s .
$$
The bound applies to real and imaginary parts with an absolute constant. Expand the $\mathcal S_0$ term around $sI$. Its quadratic remainder is bounded by summing this variance over an orthonormal Hermitian eigenbasis of its range, each eigenvalue at most one. The $\mathcal R$ term costs at most $C\ell^{-k}E\|G\|_{HS}^2/N$. Consequently
$$
 |1+zs+s^2|\le C(\ell^{-2a}\eta^{-3}+\ell^{-k}\eta^{-1})\,\Im s, \tag{2}
$$
using $\ell^{-a}\ell^{2r}/N=O(\ell^{-2a})$.

Choose $\beta<\gamma<2a/3$, $\eta=\ell^{-\gamma}$. The coefficient in (2) tends to zero, so $s$ stays bounded by quadratic dominance. On any compact bulk interval the two limiting roots are separated and have opposite imaginary parts. Hence $\Im s(x+i\eta)$ converges uniformly to $\sqrt{4-x^2}/2$ there.

For clarity, let $\nu$ be the expected empirical probability measure. The bound on $\Im s$ gives $\nu([y-\eta,y+\eta])\le C\eta$ for $y$ in a slightly larger compact bulk interval. Integrating the Poisson-smoothed density $\Im s/\pi$ on $(x,x+h]$ instead of the unsmoothed measure costs at most $C\eta\log(1/\eta)$. Indeed the error kernel at distance $t$ from the nearer endpoint is bounded by $\min(1,C\eta/t)$ by the Cauchy tail. Each dyadic shell from $\eta$ to a small constant has mass $O(t)$ by covering, the innermost has mass $O(\eta)$, and farther points cost $O(\eta)$ in total. Since this error is $o(h)$, the first part of (1) follows.

## 3. Sliding-count concentration

For two spectra with ordered eigenvalues $E_j,E'_j$, the contribution of level $j$ to the count as a function of $x$ is the indicator of an interval of length $h$. Its change has integral at most $2|E_j-E'_j|$. Thus, using (1)'s deterministic first estimate and Hoffman–Wielandt,
$$
 |T_f(H)-T_f(H')|\le
 \frac{C}{w\sqrt{Nh}}\sum_j |E_j-E'_j|
 \le \frac{C}{w\sqrt h}\|H-H'\|_{HS}.
$$
Compose with the Gaussian embedding and apply Poincaré to this Lipschitz function. This proves the variance bound. More generally replacing $\sqrt{L_x}$ by any deterministic $q_x\ge q_*>0$ gives variance at most $C\ell^{2r}/(w^2q_*^2)$. For a bounded test one obtains the same convergence by fixed Lipschitz approximation if the expected empirical laws have asymptotically negligible mass in shrinking neighborhoods of the test's discontinuities and the test is piecewise Lipschitz with finitely many jumps. In particular the argument alone does not justify indicators at a persistent atom.

## Research record

[PC-5612](https://openrsi.foundation/openrsi-physics/commons/p/PC-005612/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy compares the two covariance pairings and the spectator embedding in three finite models, then checks the integrated count inequality on 200 synthetic pairs. This tests finite algebra, not microscopic universality.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
