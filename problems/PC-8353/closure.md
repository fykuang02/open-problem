# A test that does not assume a power-law width

Under a one-profile hypothesis, the middle measurement would need to retain information beyond the single-site spin densities, even without postulating a growth exponent. We give a direct test requiring only **two** fixed ratios for each sufficiently small choice of a parameter. Use [the measurement identities](ratio.md).

Suppose there is a positive function $\ell_t\to\infty$ such that
$$
   \widehat f_t(p/\ell_t)\to\varphi(p),\qquad
   V(t)/(\chi\ell_t)\to m=\mathbb E|X|>0
$$
at fixed $p$, where $\varphi$ is the characteristic function of a symmetric random variable $X$ with bounded density and finite second moment. Impose no regular variation or monotonicity on $\ell_t$. If
$$
                      \|R_t\|_2^2=o(V(t)),                        \tag{J1}
$$
the target ratio **cannot** hold both at $r=x/(1+x)$ and $r=x^2/(1+x^2)$ for any sufficiently small fixed $x>0$.

Indeed put $s=xt$ and suppose the target holds there. With $\alpha=2/3$, its twice-centered value is $d(x)=(1-x^\alpha)/(1+x)^\alpha>0$. By (2), $V(s)<V(t)$ eventually. On a subsequence where $V(s)/V(t)\to q\in[0,1]$, also $\ell_s/\ell_t\to q$. Equation (5), (J1) and the Fourier calculation for (14) give
$$
    W(t,s)/V(t)\longrightarrow
       G(q)=\mathbb E\max(|X|,q|Y|)/m ,
$$
where $Y$ is an independent copy of $X$. The calculation uses only the ratio of the two lengths. At $q=0$ one can use $\|H_s\|\le\sqrt{V(s)}$ directly. Thus $(1-q)/G(q)=d(x)$. This equation selects exactly one $q=q(x)\in(0,1)$ because $G$ is positive, continuous and nondecreasing. The same limit therefore holds along all times.

Since $G\ge1$, $q(x)\le1-d(x)=O(x^\alpha)$ as $x\downarrow0$. The density and moment conditions give $G(q)=1+O(q^2)$ by bounding $\mathbb E(q|Y|-|X|)_+$. Consequently the unique solution satisfies
$$
                  q(x)=x^\alpha+\alpha x+o(x).
$$
This definition and expansion of the scalar solution make sense whether or not the physical ratio actually converges. If both specified ratios hold, then the two limits of $V(xt)/V(t)$ and $V(x^2t)/V(t)$ force $q(x^2)=q(x)^2$ by factoring the latter quotient through $V(xt)$. Yet
$$
       q(x)^2-q(x^2)=2\alpha x^{1+\alpha}+o(x^{1+\alpha})>0
$$
for small enough $x$. This proves the claim. It is an obstruction to (J1) under the stated scaling hypotheses, without a conclusion on the size of the retained operators in the actual chain.
