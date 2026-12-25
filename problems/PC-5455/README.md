# The even SSH chain has the proposed polarization drift

[PC-5455](https://openrsi.foundation/openrsi-physics/commons/p/PC-005455/) · The open chain and end-site damping here are exactly those in the question. [Yang, Zelenayova, Molignini and Bergholtz](https://arxiv.org/pdf/2506.16308), the even-site discussion around Fig. 6, give the numerical motivation. I obtain the ordered limits analytically. In particular the oscillating reference requires control of a **mean of normalized polarizations**.

Write
$$
a=\sqrt{t_1^2-\eta_1^2},\quad b=\sqrt{t_2^2-\eta_2^2},
\quad q_i=\sqrt{(t_i-\eta_i)/(t_i+\eta_i)},\quad r=q_1q_2,\quad d=a/b.
$$
Then $0<r<1$, $|r_L^*r_R|=d^2$ and $|r_L|=d/r$. For fixed parameters as in the question with $d\ne 1,r$ I find
$$
\lim_{N\to\infty}\lim_{T\to\infty}\frac1T\int_0^T D_N(t)\,dt
=-{\bf1}_{d<r}.
$$
This equals the sign formula in the question. All constants below can depend on the fixed parameters.

## 1. Gauge and singular modes

The scalar damping and $x$ cancel from each ratio. Let $D_{A_j}=r^{j-1},\ D_{B_j}=q_1 r^{j-1}$ define a diagonal matrix in the given site order. For imbalance $h=0$ or $\eta$ the propagator after scalar removal is $D W D^{-1}$, where, grouping the sublattices,
$$
W=\exp(tG),\quad
G=\begin{pmatrix}h I&-i B\\-i B^T&-h I\end{pmatrix},
\quad B=aI+bS,\qquad S_{j+1,j}=1
$$
with the other entries of $S$ zero. The probability of a site $\ell$ is proportional to the squared norm of **column** $\ell$. For each real orthonormal singular pair $Bv=su,\ B^Tu=sv$, $G$ gives the two by two block with diagonal $h,-h$ and off-diagonals $-is$. Its square is $(h^2-s^2)I$. Singular values are positive and simple by bidiagonal invertibility and the nonzero off-diagonal recurrence of $B^TB$. Reversing $v$ gives $u$ up to sign.

Denote the least and greatest singular values by $s_-,s_+$. If $h>s_-$ there is a unique largest exponential rate $g=\sqrt{h^2-s_-^2}$. In that case $e^{-gt}W$ converges to a rank-one matrix, including when a slower block has a Jordan degeneracy. Since $G$ is complex symmetric, the limiting column weights after normalization are proportional to
$$
r^{-2(j-1)}|u_j|^2,\qquad
q_1^{-2}r^{-2(j-1)}\frac{s_-^2}{(h+g)^2}|v_j|^2
\tag{1}
$$
on $A_j,B_j$ for the least pair. This follows by taking the transpose left vector of the mode $(u,-is_-v/(h+g))$ and multiplying by $D^{-1}$. If $h=s_-$ the same projective limit holds with $g=0$, by dividing $W$ by $t$ and retaining the nonzero nilpotent block. When $h<s_-$ all blocks oscillate and the existence of the mean follows below.

## 2. The oscillating case

We need $h=0$ for either ordering of $a,b$, and $0<h\le a-b$ for $a>b$. In both cases $\|W\|\le M_N$ uniformly in time with $M_N=O(1+N)$. At zero imbalance it is unitary. For $a>b$, expand
$$
\|Bv\|^2-(a-b)^2\|v\|^2
=ab\sum_{j<N}|v_j+v_{j+1}|^2+ab|v_1|^2+b(a-b)|v_N|^2 .
$$
This bounds the form below by $2b(a-b)(1-\cos(\pi/(N+1)))\|v\|^2$, using the alternating-sign Dirichlet sine basis. For $a>b$ and $h\le a-b$, even at equality, all frequencies $\omega_s=\sqrt{s^2-h^2}$ are therefore at least a constant times $1/N$. When $a<b$ and $h=0$ no frequency lower bound is needed. Use $\cos(\omega_s t)I+\sin(\omega_st)G_s/\omega_s$ on each block.

Let $F(t)=W_{A_1,B_N}(t)$. By this formula it is a finite exponential sum with **largest** frequency $\omega_{s_+}$ of coefficient modulus
$$
c=\frac{s_+}{2\omega_{s_+}}|u_1 v_N|\ \ge\ \frac{a^2}{2(a+b)^2N^3}.
$$
Here and only here use the greatest singular pair. For $N\ge 2$, $s_+^2$ lies strictly between $(a-b)^2$ and $(a+b)^2$ by a diagonal trial vector and the strict finite-shift upper bound. The recurrence with $v_0=0$ gives $v_j\propto\sin(j\theta)$ for a real angle. Thus $|v_1|\ge N^{-3/2}$ by $|\sin(j\theta)|\le j|\sin\theta|$. The last equation gives $|v_N|=(a/s_+)|u_N|=(a/s_+)|v_1|$. We use only $c\ge c_0 N^{-3}$ for fixed $c_0>0$.

**Logarithmic estimate.** Express the finitely many frequencies in an integer basis of their additive group in $\mathbb R$. The corresponding torus translation averages continuous functions to Haar measure, first for characters by elementary integration and then by uniform approximation. On this torus the blocks are invertible for every phase, so the polarization is continuous. Regard $F$ as a Laurent polynomial. Its greatest physical frequency has a unique exponent maximizing a linear functional. Approximate this functional by a rational one preserving the strict inequalities and rescale to an integer vector $w$. Restrict the torus polynomial to $\theta+wz$ for a real angle $z$. After shifting exponents it is an ordinary polynomial in $e^{iz}$ with leading coefficient of modulus $c$ independent of $\theta$. Factoring it and using the circle mean of $\log|e^{iz}-\alpha|$, equal to $\log\max(1,|\alpha|)$ by the power series and the integrable logarithmic singularity, gives a mean at least $\log c$. By Haar invariance the torus mean obeys
$$
\int\log |F| \ge \log c .
$$
One can apply Tonelli to $\log M_N-\log|F|$. This argument handles all exact frequency relations. Only continuous polarization averages are taken along the actual time orbit.

Write $p_\ell$ for normalized column weights, $m_\ell=2N-\ell$ and $\lambda=-\log r$. The denominator dominates $D_{B_N}^{-2}|F|^2$. Also $e^{\lambda m_\ell} (D_{B_N}/D_\ell)^2$ is bounded by a fixed constant $K$ on both sublattices. Since $\|D\|\le1$, Jensen gives almost everywhere on the torus
$$
\lambda\sum_\ell p_\ell m_\ell
\le \log\sum_\ell p_\ell e^{\lambda m_\ell}
\le \log(2KN M_N^2)-2\log |F|.
$$
The mean distance to the right end is therefore $O(\log N)$. In particular the mean of $P_0$ tends to one even when a mode splitting is exponentially small. The same holds for the indicated positive imbalances.

## 3. Mode selection at positive imbalance

For $a>b$ the alternating constant trial vector together with the lower bound above gives $s_-\to a-b$. When $h>a-b$, eventually (1) applies. The least singular vector has a real sine angle as well, by the strict lower bound. Its last entry has modulus at least $(a/(a+b))N^{-3/2}$ by the same reversal identity. Therefore $A_N$ has weight at least a constant times $r^{-2(N-1)}N^{-3}$ before normalization. The total weight at $j\le(1-\epsilon)N$ is at most a constant times $r^{-2(1-\epsilon)N}$ for every fixed $\epsilon>0$. Thus $P_h$ tends to one in the prescribed order.

For $a<b$ the trial vector $u_j=(-d)^{j-1}$ in $B^T$ gives $s_-\le b d^N$. Eventually (1) applies and the least eigenvalue of $B^TB$ is below $(b-a)^2$. Write
$$
s_-^2=a^2+b^2-ab(z+1/z),\qquad 0<z<1 .
$$
Then $z=d+O(d^{2N})$ by the nonvanishing derivative at $d$. The recurrence and reversal give exactly
$$
\frac{|u_j|}{|u_1|}=\frac{|v_{N+1-j}|}{|v_N|}
=z^{j-1}\frac{1-z^{2(N+1-j)}}{1-z^{2N}} .
$$
Normalization shows $|u_1|$ is bounded below, and $|u_j|$ is comparable to $d^{j-1}$ uniformly over the chain because $N|\log(z/d)|\to0$. Thus the first weights in (1) are comparable to $(d/r)^{2(j-1)}$. The total second weight is at most a constant times $d^{2N}r^{-2(N-1)}$. For $d<r$ the distribution stays within bounded mean distance of the left end and $P_h\to0$. For $d>r$, the second weight restricted to $j\le(1-\epsilon)N$ is bounded by a constant times $d^{2N}r^{-2(1-\epsilon)N}$. Both sublattices therefore have negligible mass there compared with the first weight at $N$, and $P_h\to1$. Subtracting the reference proves the claim. No interchange of the large-length and long-time limits is used.

## Reproduction

Run `python -I -B -X utf8 check.py` with NumPy and SciPy for [finite checks](output.txt). The code verifies the gauge and compares (1) to finite-time matrix exponentials. Its random-phase sample checks an inequality on a test torus only. The limit and treatment of resonances rely on the proof above.
