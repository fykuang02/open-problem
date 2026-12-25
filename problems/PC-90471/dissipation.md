# Singular-value dissipation under occupation monitoring

Use the notation and equation (2) of [frames.md](frames.md). Fix $s>0$ and put
$$
 \Phi_s=\log\det(I+M^TM/s),\quad r=(sI+M^TM)^{-1},
 \qquad {\cal N}_s={\rm Tr}(rM^TM).
$$
We compute at an arbitrary frame point in left and right singular coordinates, so $M={\rm diag}(z_i)$, $\lambda_i=z_i^2$ and $r_i=(s+\lambda_i)^{-1}$. No differentiation of singular vectors is involved. At site $j$ write
$$
 A=\sum_i\lambda_i r_i u_i^2,\qquad
 B=\sum_i\lambda_i r_i v_i^2,\qquad
 C=\sum_i z_i r_i u_i v_i .
$$
Here $\sum_j A_j=\sum_j B_j={\cal N}_s$. Also put
$$
 \alpha=\sum_i z_i r_i u_i y_i,\quad
 \beta=\sum_i z_i r_i x_i v_i,\quad
 \delta=\sum_i\lambda_i r_i(v_i y_i+u_i x_i).
$$

## D1. Local calculation

For a matrix $W$ write $H_W=M^TW+W^TM$. Abbreviate $R_j$ by $R$. The Itô drift of $\Phi_s$ is
$$
 2{\rm Tr}(rM^TU^TB_0V)+\gamma\sum_j(L_0+L_1+L_2)
$$
with
$$
\begin{aligned}
 L_0&=2{\rm Tr}(rM^TD)+{\rm Tr}(r Z^T Z)-\tfrac12{\rm Tr}(rH_ZrH_Z),\\
 L_1&=2{\rm Tr}(rM^TT)+2{\rm Tr}(r Z^T R)-{\rm Tr}(rH_Z rH_R),\\
 L_2&={\rm Tr}(r R^T R)-\tfrac12{\rm Tr}(r H_R r H_R).
\end{aligned}
$$
The diffusion at site $j$ is $2\sqrt\gamma\,(B-A+\alpha-\beta)$.

We claim the identities
$$
 L_0=-2(A^2+B^2+2s C^2),\qquad
 L_1=\alpha-\beta+4(A\alpha+B\beta-C\delta). \tag{4}
$$
For the first, let $S=\sum_l z_l u_l v_l$. The diagonal entry $i$ of $M^TD+D^TM+Z^TZ$ is
$$
 \sum_l(\lambda_l-\lambda_i)v_i^2v_l^2-4z_i u_i v_i S,
 \qquad (H_Z)_{il}=(\lambda_i+\lambda_l)v_i v_l-2z_i z_l u_i u_l.
$$
Symmetrize over $i,l$ using $r_i-r_l=(\lambda_l-\lambda_i)r_i r_l$. Including the Hessian term, the pure $v$ part uses
$((\lambda_l-\lambda_i)^2-(\lambda_l+\lambda_i)^2)/2=-2\lambda_i\lambda_l$, the pure $u$ part is $-2A^2$, and the mixed coefficient multiplying $z_i z_l u_i v_i u_l v_l$ is $-2(r_i+r_l)+2(\lambda_i+\lambda_l)r_i r_l=-4s r_i r_l$.

For the second identity put $E=\sum_i z_i x_i v_i$. The three terms in $L_1$ in order are
$$
\begin{aligned}
 &(1+2\rho)\alpha+(1-2\rho)\beta,\\
 &2S\sum_i r_i v_i y_i-2E\sum_i r_i v_i^2-2\rho\alpha+2(u^Tx)C,\\
 &-2(S-sC)\sum_i r_i v_i y_i-2C\sum_i\lambda_i r_i v_i y_i\\
 &\qquad+2(E-s\beta)\sum_i r_i v_i^2+2\beta B+4\alpha A
      -4C\sum_i\lambda_i r_i u_i x_i .
\end{aligned}
$$
Collect using $s r_i=1-\lambda_i r_i$ and $u^Tx+v^Ty=0$. This proves (4). Crucially, after summing over sites,
$$
 \sum_j(\alpha_j-\beta_j)={\rm Tr}\big(r M^T\sum_j R_j\big)=0 .
$$

## D2. Drift and exponential moments

The bounds $|\alpha|,|\beta|\le\|t_j\|/(2\sqrt s)$ and $|\delta|\le\|t_j\|$ follow by Cauchy–Schwarz. Thus the last three products in (4) with their factor four are bounded above by $A^2+B^2+2sC^2+C_*\|t_j\|^2/s$ for a numerical constant $C_*$. Also $L_2\le \|R\|_{\rm HS}^2/s\le 2\|t_j\|^2/s$ and $2\|Mr\|_{\rm op}\le 1/\sqrt s$.

Write $\tau=\gamma t$, ${\cal D}=\sum_j(A_j^2+B_j^2)$. For a scale $n$ window, (3) now gives for $0<s\le1$
$$
 {\rm drift}_\tau\,\Phi_s\le C_1/(ns)-{\cal D},
 \qquad d[\Phi_s]/d\tau\le C_2({\cal D}+1/(ns)). \tag{5}
$$
The second bound follows by squaring the diffusion coefficients and summing. Constants are uniform at fixed window regularity and $J/\gamma$.

For fixed sufficiently small $\theta>0$ put
$$
 y(s,\tau)=\theta^{-1}\log \mathbb E e^{\theta\Phi_s},\quad
 \mathbb E_\theta Z=\frac{\mathbb E(Z e^{\theta\Phi_s})}{\mathbb E e^{\theta\Phi_s}} .
$$
For each fixed finite $L,s$ the Stiefel frame space is compact and all coefficients here are bounded, justifying the martingale and differentiation steps. Itô applied to the exponential and (5) give
$$
 \partial_\tau y\le C_3/(ns)-\tfrac12\mathbb E_\theta{\cal D},
 \qquad -s\partial_s y=\mathbb E_\theta{\cal N}_s. \tag{6}
$$
The same formulas with ordinary expectation hold at $\theta=0$ by continuity.
