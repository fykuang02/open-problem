# A quantitative local bound for finitely many cells

In the [bridge proof](bridge.md), keep the number of cells fixed. Put $\epsilon=r/R$ and $a$ as in (S). The joint local limit there, with masses multiplied by $(\sqrt v/2)^m$, has a **uniform absolute** error $O_n(\epsilon^a\log(e/\epsilon))$. The same order holds after conditioning, for masses of the first $m-1$ cells multiplied by $(\sqrt v/2)^{m-1}$. This estimate is for rescaled masses. It gives no uniform relative estimate in Gaussian tails.

Let $D_R(z)$ in this paragraph denote the normalized analytic difference on the left of (13). We first bound its **gradient** on a fixed positive real rectangle containing all common tilts in its interior. In fact
$$
 \partial_iD_R(z)=
 \frac{E_z M_i-m^{-1}\sum_{j=1}^m E_{z_i\mathbf1}M_j}{V s_r},
$$
where the vector in the expectation specifies the marked fields after division by $s_r$. For each pair of cells in this comparison take a common translated observation cube of side $L=\lfloor R/n\rfloor$ inside each cell. Their marked fields agree by construction. Condition on the exteriors of their respective 3D blocks and use the boundary mean comparison in §1 of the lattice proof, summed over the observed marks. This compares the two means with error $O(s_L)$ regardless of all other fields. Unused strip sites cost at most $O_n(R^{d-1})$ by boundedness. Hence
$$
 |\partial_i D_R(z)|\le C_n\frac{s_L+R^{d-1}}{V s_r}
 \le C_n\epsilon^a ,
$$
since $s_L/(V s_r)=O_n(\epsilon^a)$ and $R^{d-1}/(Vs_r)\le C r^b/R\le C\epsilon$.

The analytic bounds in §1 of the bridge proof give a uniform complex bound for each derivative on a fixed small complex neighborhood of the tilt interval by Cauchy's formula. Restrict $\partial_i D_R$ to the $j$th coordinate line through a common tilt $z_0$, writing $g(y)=\partial_iD_R(z_0+\rho y e_j)$ with a fixed $\rho>0$ small enough that $|g|\le C_n$ on $|y|\le2$ and $|g|\le C_n\epsilon^a$ for real $|y|\le1$. For $N=\lceil\log_2(2/\epsilon^a)\rceil$ the Taylor polynomial $P_N$ at zero has uniform error $O_n(2^{-N})$ on $[-1,1]$ and matches the derivative at zero. Thus $|g'(0)|\le C_n N\epsilon^a$ by Bernstein's inequality. For a direct proof put $Q(w)=w^NP_N((w+w^{-1})/2)$, a polynomial of degree at most $2N$. The maximum modulus principle applied to $Q$ and its reversed polynomial bounds $|Q(w)|$ by $\|P_N\|_{[-1,1]}\max(1,|w|^{2N})$. Cauchy's estimate on the circle about $i=\sqrt{-1}$ of radius $1/N$ then bounds $|Q'(i)|$ by $C N\|P_N\|_{[-1,1]}$. Differentiating the defining identity at $i$ gives the same bound for $|P_N'(0)|$.

After division by $\rho$ this controls all Hessian entries. Using $v\asymp V s_r^2$ gives
$$
 \left\| v^{-1}\operatorname{Cov}_h((M_j)_j)-\operatorname{diag}(w)\right\|
 \le C_n\epsilon^a\log(e/\epsilon).
$$

For Fourier vectors $\|t\|\le V^{1/12}$ the centered log characteristic function equals $-t^\top Q t/2+O_n(V^{-1/2}\|t\|^3)$, with $Q$ the actual normalized covariance, by uniform Taylor expansion. The eigenvalues of $Q$ are bounded away from zero for large $V$. Comparing first with that Gaussian and then with the diagonal one gives the integrable error bound
$$
 C_n e^{-c_n\|t\|^2}
 \big(V^{-1/2}\|t\|^3+\epsilon^a\log(e/\epsilon)\|t\|^2\big).
$$
Outside this ball the integrated error is smaller than any inverse power of $V$ by the Fourier bound in the bridge proof and Gaussian decay. This proves the unconditional tilted estimate by inversion, since $V^{-1/2}=\epsilon^{d/2}$. For the conditioned estimate use the scalar denominator from (1), whose rescaled value is $\varphi_1(0)+O(V^{-1})$.
