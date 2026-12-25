# From finite tests to the infinite lattice

Here are the analytic steps used with the two numerical certificates. They follow [Qiu, §§2 and 6](https://arxiv.org/html/2611.31872v1). They are included so that the dependence on earlier work is explicit. We use the standard ferromagnetic GKS correlation inequalities, FKG boundary monotonicity, the GHS concavity of magnetization in a nonnegative uniform field and the boundary-independent pressure limit for a finite-range model as in that paper's Lemma 2.1. These results are analytic inputs.

## Two thermodynamic tests

Write $V=L^3$, $M=V^{-1}\sum_x\sigma_x$ and $p_L(h)=V^{-1}\log Z_L(K,h)$ in field $h$ on an even periodic torus. At zero field $q_L=\langle M^2\rangle=\chi_L/V$. The infinite-volume plus magnetization is $m_+(K,h)$, with $m_+(K)=m_+(K,0)$. It is nondecreasing in $K$ at zero field by GKS, using finite boxes with plus boundary. For $h>0$,

$$h m_+(K)\le p(h)-p(0)\le h m_+(K,h).$$

Indeed the pressure derivative in a finite plus box is its mean magnetization, increasing in the field. At either fixed field the spatial average converges to the plus magnetization. Each term dominates the infinite-volume value and, away from the boundary by distance $R$, is bounded above by the value at the centre of a plus box of radius $R$. First let the box size and then $R$ tend to infinity. The same comparison gives right continuity at zero by first holding $R$ fixed and using continuity on a finite box.

If $\chi_L\le C$ uniformly for large even $L$, GHS and spin reversal imply $p_L'(h)\le h\chi_L$. Integrating and taking the limit gives $hm_+(K)\le Ch^2/2$, hence zero magnetization. The lower certificate works on a right neighbourhood of its endpoint.

Conversely take a subsequential limit $q>0$ of $q_L$. For any $0<a<\sqrt q$, spin reversal and $M^2\le1$ imply $\Pr(M\ge a)\ge(q_L-a^2)/(2(1-a^2))$ along that subsequence. Tilting by $e^{hVM}$ and using this event gives $p(h)-p(0)\ge ha$. Let $h\downarrow0$ and then $a\uparrow\sqrt q$. Thus $m_+(K)^2\ge q$. Positive order at the upper endpoint suffices for the non-strict inequality in $r$.

## The infrared inequality

Set $\cos(2\alpha)=e^{-2K}$ with $0<\alpha<\pi/4$. The bond weight divided by $e^K$ equals the inner product of two unit vectors of angles $\alpha\sigma_x$ and $\alpha\sigma_y$. Rotate each site's vector by $a_x$ and write $Z(a)$ for the partition sum with these inner products.

For any prescribed field of angles, maximize $|Z|$ over fields taking values from that finite set of angles. Among maximizers take one with the fewest unequal adjacent angles. If a disagreeing bond exists, cut the torus at its midpoint and the opposite parallel plane. Expanding every crossing inner product in components expresses $Z$ as a scalar product of two arrays, one per half. Squared norms are the two partition sums obtained by doubling one half by reflection. Cauchy–Schwarz forces both doubled fields also to maximize $|Z|$. Across the cuts the new angles match. The mean number of disagreements in the two doubled fields therefore drops by at least one, a contradiction. The maximum is attained by a constant field, giving $|Z(a)|\le Z(0)$.

Differentiate twice at zero along $a_x=t h_x$. An individual log bond derivative is $-\tfrac12\tan(2\alpha)(\sigma_x-\sigma_y)(h_x-h_y)$, and the negative second log derivative is $[1+\tfrac12\tan^2(2\alpha)(1-\sigma_x\sigma_y)]\,(h_x-h_y)^2$. The second derivative of $Z$ is nonpositive. Summing, using discrete summation by parts and $g=G(e_1)$, gives

$$\left\langle\left(\sum_x\sigma_x(-\Delta h)_x\right)^2\right\rangle
\le \left(2+\frac4{r^2-1}-2g\right)\sum_{\{x,y\}}(h_x-h_y)^2.$$

Apply this to the real and imaginary parts of a Fourier mode to obtain $\lambda(k)\widehat G(k)\le c_0-2g$ for $k\ne0$, where $\widehat G(k)=\sum_xG(x)e^{ik\cdot x}$ and $\lambda(k)=2\sum_j(1-\cos k_j)$. This derivation uses reflection positivity of the actual lattice interaction.

For a nonnegative test polynomial $P$ of the cosines, isolate the zero mode in $V^{-1}\sum_k P\widehat G$. Its term is $P(1,1,1)q_L$. The others are bounded by $(c_0-2g)V^{-1}\sum_{k\ne0}P/\lambda$. These sums converge to the corresponding integral. At frequencies $k=2\pi j/L$ with $\|j\|_\infty=m\le L/2$, $\lambda(k)\ge16m^2/L^2$, and there are at most $24m^2+2$ such points. The normalized part with $0<m\le\delta L$ is $O(\delta+L^{-1})$, while away from zero ordinary Riemann convergence applies. The integral itself has an integrable inverse-square singularity. The [Green check](upper/green.md) encloses those integrals. This proves the limiting inequality used in the [upper certificate](upper/proof.md).
