# PC-7510 · A sorted-threshold SK gap bound through 0.50013 and mixing for unbounded deterministic fields

**Partial theorem.** For every fixed $1/2\le\beta\le 0.50013$ and every sequence of fields $h\in\mathbb R^n$ chosen independently of the interaction, the random-scan heat-bath gap is at least $10^{-6}/n$ with probability tending to one. The worst-start mixing time at TV distance $1/4$ is $O(n^{5/2})$ on the same high-probability event, without a bound on the field entries. This does not address the rest of the interval to one.

Use the [Randomstrasse convention](https://randomstrasse101.math.ethz.ch/posts/SKModel-Glauber/) with the diagonal erased. Thus $W_{ij}=W_{ji}$ for $i<j$ are independent $N(0,1/n)$ entries and the exponent is $\beta\sigma^\top W\sigma/2+h^\top\sigma$. The probability estimate is uniform in the choice of deterministic sequence. The event itself can depend on the sequence. The distinction is essential in Section 2.

[Boban, Li and Oveis Gharan, v1](https://arxiv.org/pdf/2609.13138v1) already give the simultaneous local-field count for arbitrary fixed fields (Lemma 2.14), a spectral penalty without prescribed sites (Lemma 2.10), and a two-spin estimate uniform in its fields (Theorem 3.1). Although Theorem 1.5 is stated at zero field, their Section 3 argument appears to extend to deterministic fields for $\beta<1/2+5\times10^{-5}$. The Hamiltonian and update conventions must be matched when comparing gap constants. Here I combine **several sorted thresholds** with [Wang's two-spin Lemma 3.4 and Section 3.1](https://arxiv.org/pdf/2608.22159) to reach $\beta=0.50013$, then handle unbounded fields by clipping and coupling. Wang obtains better mixing order below $1/2$.

## 1. Retaining the local penalty

For a real test function $f$, let $D_i f$ be $f$ minus its conditional mean given all spins except $i$, and $d_i f$ half the difference between setting site $i$ to plus and minus. Write
$$
 l_i=h_i+\beta(W\sigma)_i,\quad m_i=\tanh l_i,\quad v_i=1-m_i^2,
 \quad A_i=v_i d_i f,\quad B_i=m_i A_i,\quad
 Q=\sum_i A_i^2/v_i .
$$
Then $\mathbb E_\pi Q=\sum_i\|D_i f\|_2^2$. Set $T_{ij}=\tanh(\beta W_{ij})$. Applying Wang's two-site lemma at each fixed configuration of the other spins and summing over ordered pairs gives
$$
 \left\|\sum_i D_i f\right\|_2^2
 \ge (1-Cr_3)\mathbb E_\pi Q
 -\mathbb E_\pi\left[A^\top TA+2 B^\top (T\circ T) B\right],
 \quad r_3=\max_i\sum_j |T_{ij}|^3 . \tag{1}
$$
Here $\circ$ is entrywise multiplication. The cited lemma requires uniformly small individual entries and is uniform in the two fields. These are the only small-coupling conditions used in (1).

With probability tending to one the maximum entry of $W$ in absolute value is $o(1)$ and the maximum row sum of squares is at most $1+o(1)$ by Gaussian and chi-square tails and union bounds. Thus $r_3=o(1)$, $\|T-\beta W\|_{\rm op}=o(1)$ by the absolute row sum of the cubic remainders, and $\|T\circ T\|_{\rm op}\le0.501^2$. It suffices to bound
$$
 R=\beta A^\top W A+2(0.501)^2\sum_i m_i^2 A_i^2 .
$$
For $c_0=10^{-6}$, using $\sinh^2 x\ge x^2$ and $\tanh^2 x\le x^2$ gives the pointwise estimate
$$
 (1-c_0)Q-R
 \ge (1-c_0)\|A\|^2-\beta A^\top W A
    +0.497\sum_i l_i^2 A_i^2 . \tag{2}
$$
The numerical slack uses $1-c_0-2(0.501)^2>0.497$. Below we prove a margin larger than $10^{-5}$ in units of $\|A\|^2$ before subtracting the $c_0$ term. To absorb the $o(1)Q$ in (1) without comparing $Q$ from above by $\|A\|^2$, use (2) with $2c_0$ instead of $c_0$ throughout. The same inequality on the constants holds.

## 2. An empirical constraint valid for all spin configurations

This is a version of the counting step in Boban, Li and Oveis Gharan, Lemma 2.14. Applying it at a finite list of thresholds supplies the input to Section 3.

For each fixed $\sigma$, the Gaussian vector with coordinates $\sigma_i(W\sigma)_i$ has diagonal covariance $(n-1)/n$ and off-diagonal covariance $1/n$. Thus its law is
$$
 \sqrt{1-2/n}\,g_i+g_0/\sqrt n
$$
with $g_0,g_1,\ldots,g_n$ independent standard normals. Conditional on $g_0$, the events $|l_i|\le t$ are independent and each has probability at most
$$
 \frac{\sqrt{2/\pi}\ t}{\beta\sqrt{1-2/n}}\le 1.601t
$$
for sufficiently large $n$. The density maximum allows arbitrary shifts $\sigma_i h_i$.

Take $t_j=j/500$, $1\le j\le110$, $p_j=1.601 t_j$. Let $q_j=k_j/200$ be the smallest such grid point strictly above $p_j$ with
$$
 q_j^{k_j}(1-q_j)^{200-k_j}
 > 2^{200}p_j^{k_j}(1-p_j)^{200-k_j}. \tag{3}
$$
The grid choices exist, are nondecreasing, and end at $183/200$. They can be checked by integer arithmetic. Equation (3) says that the Bernoulli relative entropy $D(q_j\|p_j)$ exceeds $\log 2$. The exponential Markov bound for the count, using the binomial moment generating function with parameter $p_j$, gives probability at most $e^{-nD(q_j\|p_j)}$ of at least $nq_j$ small fields at this threshold. The strict inequality pays for all $2^n$ configurations. A union bound over the fixed 110 thresholds now shows that with high probability **every** configuration has at least $\lfloor(1-q_j)n\rfloor$ coordinates with $|l_i|>t_j$, for every $j$.

## 3. A Gaussian comparison with sorted penalties

The use of a penalty whose location is free is already present in Boban, Li and Oveis Gharan, Lemma 2.10. The quantitative comparison below tracks several ordered levels together.

Put $z_j=0.497t_j^2$, $z_0=0$ and $\theta_j=1-q_j$. Let $\mathcal P$ be all permutations of the penalty vector with $\lfloor\theta_j n\rfloor$ coordinates at least $z_j$, obtained by adding successive increments $z_j-z_{j-1}$ on nested initial segments of those lengths. Thus Section 2 implies that for each configuration some $p\in\mathcal P$ satisfies $0.497l_i^2\ge p_i$ at every site.

We need an estimate on
$$
 X=\sup_{\|u\|=1,\ p\in\mathcal P}
 \left[\beta u^\top W u-\sum_i p_i u_i^2\right] .
$$
This is a deterministic index set. There is no conditioning on the local fields. For unit $u,v$, the variance of the difference of the two quadratic forms before scaling by $\beta$ is at most
$$
 (4/n)(1-(u^\top v)^2)\le(4/n)\|u-v\|^2 ,
$$
by adding independent diagonal Gaussians of variance $2/n$. Gaussian comparison therefore upper bounds $\mathbb E X$ by the expected supremum with $u^\top W u$ replaced by $2g^\top u/\sqrt n$ for independent standard Gaussian coordinates $g_i$.

For completeness, on a finite net replace the maximum by the log of the sum of exponentials divided by the inverse smoothing scale $s>0$, with exponent $s$ times each penalized value. Interpolate from the first centered process to the second with independent copies and coefficients $\sqrt{1-t},\sqrt t$, keeping the deterministic penalties unchanged. Gaussian integration by parts gives derivative $s/4$ times the expected sum over pairs of the two softmax weights multiplied by the increase in increment variance, hence nonnegative. Send $s$ to infinity then refine the net by continuity and integrable domination. Also $X$ has variance at most $2\beta^2/n$ by Gaussian Poincaré, since as a function of the independent standard normals it is a supremum of affine functions with slopes of norm at most $\beta\sqrt{2/n}$. The Gaussian inequality follows by expanding in orthonormal Hermite polynomials, where the squared gradient weights each nonconstant coefficient by its degree, and approximation for Lipschitz functions.

Complete squares in the linear comparison:
$$
 \frac{2\beta}{\sqrt n}g^\top u-\sum_i p_i u_i^2
 \le \beta+\frac{\beta}{n}\sum_i g_i^2
 -\frac1n\sum_i F(p_i)g_i^2,\qquad F(z)=\frac{z}{1+2z}.
$$
Indeed the exact subtracted coefficient is $\beta z/(\beta+z)\ge F(z)$. The worst permutation pairs the largest penalties with the smallest squares. For $0\le\theta\le1$, the expected sum of the smallest $\lfloor n\theta\rfloor$ squares divided by $n$ has lower limit at least $\theta^3/1.92$. To see this, integrate the positive part of $\lfloor n\theta\rfloor/n$ minus the empirical fraction with $|g_i|\le x$ against $2x\,dx$. Jensen's inequality and $\Pr(|g_i|\le x)\le0.8x$ give the bound by integration to $\theta/0.8$.

Consequently
$$
 \limsup_n\mathbb E X
 \le 2\beta-\sum_{j=1}^{110}
 [F(z_j)-F(z_{j-1})]\theta_j^3/1.92
 <2\beta-0.000272 .
$$
The strict final bound is a finite rational inequality, certified in [check.py](check.py). By the variance estimate, with probability tending to one $X<1-0.000010$ even at the stated upper endpoint. Combining (2) with $2c_0$ and (1) yields
$$
 \left\|\sum_iD_i f\right\|_2^2\ge c_0\sum_i\|D_i f\|_2^2 .
$$
Apply to an eigenfunction of $\sum_iD_i=n(I-P)$, using that each $D_i$ is an orthogonal projection. This proves the gap claim. The heat-bath matrix is an average of positive semidefinite projections, so no negative end of the spectrum needs to be controlled.

## 4. Unbounded fields

For the mixing argument first clip fields to $[-4\sqrt n,4\sqrt n]$. They are still chosen independently of $W$, so apply the above result to both vectors. On the row-square event, $\max_{i,\sigma}|\beta(W\sigma)_i|\le\sqrt n$ for large $n$. At every clipped site the chance of sampling the disfavored sign under either rule is at most $e^{-6\sqrt n}$. A coupling with identical site choices and uniforms therefore differs with probability at most $t e^{-6\sqrt n}$ by step $t$. The two stationary laws conditioned on all clipped sites having their favored signs are identical, and each failure probability is at most $n e^{-6\sqrt n}$. For the clipped chain every energy exponent has magnitude $O(n^{3/2})$ by the same row bound. Thus $\log(1/\pi_{\min})=O(n^{3/2})$. Starting from any state, the TV distance is at most $\pi_{\min}^{-1/2} e^{-c_0 t/n}/2$ by centered $L^2$ contraction. A sufficiently large constant times $n^{5/2}$ steps gives the claimed result for the original chain as well.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy. The numerical certificate for the interval uses integers and fractions only. A separate finite heat-bath matrix checks the half-difference, conditional variance and random-scan conventions in (1) and (2). See the [output](check_output.txt). This test does not replace Wang's lemma or establish the remaining range of temperatures.
