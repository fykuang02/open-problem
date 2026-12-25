# Fixed-shape Ising partition functions from the decaying plane interaction

This appendix reproduces our companion argument for [Physics Commons PC-12295](https://openrsi.foundation/openrsi-physics/commons/p/PC-012295/) to cover the torus subproblem of PC-12293. The new parts of the present work are the smooth-domain counterexample and the cylinder calculation.

## Result and external input

Yes on the massless critical branch, using a specific preprint result described below. Write $V=\ell L$, $N=\min(\ell,L)$ and $u=L/\ell$. For the critical perturbed spin partition function define $R_\lambda=\log Z_\lambda-Vp_\lambda$ with the thermodynamic log pressure at the same parameters. There is $\delta>0$ such that for all sufficiently small real $\lambda$ and sufficiently large $N$
$$
 |R_\lambda-R_0|\le C|\lambda|\,\frac{V}{N^2}\,N^{-\delta}.
 \tag{7}
$$
Here the constants and the coupling interval are independent of the aspect ratio. For $u$ in a compact subinterval of $(0,\infty)$ this gives
$$
 R_\lambda=
 \log\frac{\theta_2(q)+\theta_3(q)+\theta_4(q)}
              {(4\theta_2(q)\theta_3(q)\theta_4(q))^{1/3}}
 +O\big(N^{-2}+|\lambda|N^{-\delta}\big),\qquad q=e^{-\pi u}.
 \tag{8}
$$
In particular the proposed answer holds along **every** sequence with $u\to\xi\in(0,\infty)$. Neither period has a parity constraint.

**Dependence on prior work.** We use Proposition 6.2 (p. 38, in particular (6.5)) of the OpenAI preprint [Conformal universality of bulk Ising correlations under weak interactions, 23 September 2026](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf). Theorem 1.1 there identifies the branch by massless spin and energy correlations, in particular a nonzero plane spin amplitude with power $-1/4$ in the state obtained with periodic squares. These are preprint inputs. See the [repository's caveat](https://github.com/openai/math/blob/main/README.md). We have not independently verified the full radial estimates leading to Proposition 6.2 or the correlation theorem. Equation (7) below is proved as an implication from the plane estimate alone. This leaves a specific dependency to check if that preprint is under review. We make no claim of uniqueness of a thermodynamic phase boundary among all temperatures for general signed potentials.

The new step is to recover the finite constant in the **unnormalized** partition function. Knowledge of normalized local correlations would lose this information. We retain the scalar at each change of interaction. Its error per site gains the inverse block area as well as the spatial tail. The last scale contributes a vanishing amount even after summing every remaining term over the torus. The argument adapts the local comparison in Section 6.3 of the cited paper. Its Proposition 6.4 is about square tori and is not needed as a black box.

## Precise plane hypothesis

Let $J>0$ and let $v(A)$ be fixed, real, finitely supported in diameter, translation and square-symmetry invariant, and zero on odd sets. The sum is over nonempty sets, each once. An added constant per site cancels exactly. Take periodic images of the interactions, unambiguous for the periods considered. Relative to the critical nearest-neighbor reference with coupling $K_c=\frac12\log(1+\sqrt2)$ the change in the exponent is
$$
 H_{\rm mic}=(\beta_c J-K_c)\sum_{\langle x,y\rangle}\sigma_x\sigma_y
       +\beta_c\lambda\sum_A v(A)\prod_{x\in A}\sigma_x .
 \tag{9}
$$
The first sum is over unordered bonds. $\beta_c=\beta_c(\lambda)$ is real analytic near zero, with $\beta_c(0)=K_c/J$. Thus $Z_\lambda/Z_0=\mathbb E_0\exp(H_{\rm mic})$. All references to $Z_0$ in this proof mean the critical spin partition function.

Use the transformation and norm (1) of [local.md](local.md). Assign each term in (9) a fixed finite connected carrier and anchor, splitting over equivalent choices to preserve the symmetries. Use its two-site carrier for each bond of the first sum and split its coefficient equally between the two endpoints. Use the same convention as in the proof of Proposition 6.2 for the branch and the lists. The preliminary step goes to a fixed large integer radius $r_0$ greater than all the chosen microscopic carrier diameters, then $r_j=r_0b^j$ with the large integer $b$ denoted by $L$ in the preprint. The preprint gives the following plane input, with all scalar entries removed at each step,
$$
 h_0=\mathcal R_{\rm pre}(H_{\rm mic}),\qquad
 h_{j+1}=\mathcal R_j(h_j),\qquad
 \|h_j\|_{r_j}\le C|\lambda|\gamma^j,\qquad 0<\gamma<1 .
 \tag{10}
$$
Here $\mathcal R_j$ goes from radius $r_j$ to $r_{j+1}$ and the microscopic argument denotes its finite-shape list. We use $\gamma$ equal to or slightly larger than the rate $\gamma_0$ in (6.5). This is an infinite-plane statement with no finite-size normalization.

Let $s_{-1}$ be the preliminary scalar per anchor of the plane and $s_j$ that from transforming $h_j$. By (5)–(6) and the absolute estimates in the local note,
$$
 |s_{-1}|\le C|\lambda|r_0^{-2},\qquad
 |s_j|\le C|\lambda|\gamma^j r_{j+1}^{-2},\qquad
 S=\sum_{j=-1}^{\infty}s_j .
 \tag{11}
$$
In particular $S$ is absolutely convergent.

## Keeping the errors local

Stop the torus iteration at the largest $k$ with $r_k\le\vartheta N$, with $\vartheta$ fixed sufficiently small. Take $N$ large enough for the preliminary scale. Use $h_j^T,s_j^T$ for its lists and scalar densities, with the actual translation symmetry of a rectangle. The reference measure is periodic at every step. Write $\Pi h$ for the torus list obtained by choosing one plane lift of each anchor and taking just the entries there of diameter $<N/100$, mapped down with their coefficients. No additional sum over translations is performed. By locality the definition does not depend on the chosen lift. The projection is bounded in (1) uniformly at every retained scale. Indeed any retained carrier hitting a given block has a unique lift meeting the lifted block and has the same thickened area in either geometry.

Consider transforming $\Pi h_j$ once and put $R=r_{j+1}$. In comparing to the plane transformation, all connected tuples with test union of diameter $<N/200$ match in both directions. Fixing a lift of one output anchor removes any overall period choice. The whole union is in a chart isometric on the needed boxes. Input coefficients, contact graphs, conditional means given the cutting spins, anchor splitting and independent-spin scalar projections agree. No equality of periodic and plane spin marginals is required. The argument includes the linear step since the auxiliary test union contains the actual output. In particular, a missing input, a missing output or winding cannot occur in that class. The estimates on the remaining tuples can be made separately in each geometry. With $s_j^T(h)$ denoting the scalar density at input $h$, (5) and (6) give
$$
 \begin{aligned}
 \|\mathcal R_j^T(\Pi h_j)-\Pi h_{j+1}\|_R
       &\le C|\lambda|\gamma^j e^{-cN/R},\\
 |s_j^T(\Pi h_j)-s_j|
       &\le C|\lambda|\gamma^j R^{-2} e^{-cN/R}.
 \end{aligned} \tag{12}
$$
For the projected plane tail in the first line one can first bound the tail list in the plane and then apply the bounded projection to it. The preliminary step has the same estimates with $R=r_0$ and no $\gamma^j$.

Let $E_j=\|h_j^T-\Pi h_j\|_{r_j}$. Uniform Lipschitz continuity on the small ball gives
$$
 E_0\le C|\lambda| e^{-cN/r_0},\qquad
 E_{j+1}\le K E_j+C|\lambda|\gamma^j e^{-cN/r_{j+1}} .
$$
For $x=N/r_j\ge1/\vartheta$,
$$
 \sum_{m\ge0}(K/\gamma)^m e^{-cxb^m}
 \le e^{-cx/2}\sum_{m\ge0}(K/\gamma)^m e^{-cb^m/(2\vartheta)}
 \le C e^{-cx/2}.
$$
Iteration, including the initial term, therefore yields
$$
 E_j\le C|\lambda|\gamma^j e^{-c'N/r_j},\qquad
 \|h_j^T\|_{r_j}\le C|\lambda|\gamma^j .                    \tag{13}
$$
This closes the small-ball induction by decreasing the coupling threshold once. Applying the scalar Lipschitz estimate with (6) and using (12) now gives
$$
 |s_j^T-s_j|\le C|\lambda|\gamma^j r_{j+1}^{-2}e^{-c'N/r_{j+1}}
 \quad(0\le j<k).
 \tag{14}
$$
The preliminary analogue was obtained directly.

## Extracting the constant

Let $H_k^T$ denote the sum of all entries of $h_k^T$. Translation invariance, (6) and (13) give
$$
 \|H_k^T\|_\infty\le C|\lambda| V r_k^{-2}\gamma^k .
$$
For real couplings the same bound holds on $|\log\mathbb E_0 e^{H_k^T}|$ by positivity. Iterating (2) exactly gives
$$
 \log Z_\lambda-\log Z_0-V S
 = V\sum_{j=-1}^{k-1}(s_j^T-s_j)
       -V\sum_{j\ge k}s_j+\log\mathbb E_0 e^{H_k^T}.
 \tag{15}
$$
The second sum is bounded after multiplication by $V$ by $C|\lambda| V r_k^{-2}\gamma^k$. For the first sum set $m=k-j-1$ in (14). After taking out the same factor the bound is at most a constant times
$$
 1+\sum_{m\ge0}(b^2/\gamma)^m e^{-c'b^m/\vartheta}<\infty ,
$$
where the fixed preliminary scale is included using $m=k$. Thus all three terms have the same sufficient bound. Since $\vartheta N/b<r_k\le\vartheta N$, take $\delta=-\log\gamma/\log b>0$. Dividing by $V$ and taking both periods to infinity identifies $S=p_\lambda-p_0$, independently of their ratio. The existence and value of $p_0$ are also given in [free.md](free.md). This proves (7).

In particular, the pressure subtraction includes all the accumulated scalar shifts. At fixed shape the surviving normalization is precisely that of the free critical reference. The direct [sign calculation](signs.md) and [free-sector products](free.md), especially (F10), give (8) with the theta conventions in the question. The periodic-periodic fermion zero occurs only in the calculation of this reference. No estimate of an interacting fermion integral divided by a zero partition function is used.

### Derivatives along the critical curve

There is also a perturbative consequence. The construction in the proof of the preprint's Lemma 6.1 and Proposition 6.2 uses a complex analytic contraction in a weighted sequence norm followed by an analytic implicit function theorem. Thus (10) holds on a sufficiently small complex disk along the analytic continuation of the branch. All preceding estimates up to the last logarithm use absolute values. At bounded aspect ratios (13) makes $\|H_k^T\|_\infty=o(1)$ uniformly on the disk, so $|\mathbb E_0 e^{H_k^T}-1|\le e^{\|H_k^T\|_\infty}-1$ permits an analytic log bounded by twice that sup norm for large $N$. The series (11) is normally convergent and continues the pressure difference. Cauchy's estimates now give $O_m(N^{-\delta})$ for every fixed positive-order derivative at zero of the bulk-subtracted log along the critical curve. This concerns total derivatives including the temperature shift.
