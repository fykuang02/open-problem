# Periodic and ground-state slabs under a neutral heat trace bound

**Feng-Yuan Kuang** · Huazhong University of Science and Technology

[Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · YM-E8 · Partial result

## 1. Statement

How much can the law on a short slab of a periodic path differ from its stationary ground-state law when the *neutral* excitations are suppressed but electric charges can have very small energies? [Ge, #15497, §§1–3](https://github.com/OpenRSI-Foundation/physics-commons/issues/15497) proved a total variation bound of order $(s+h\log(M/h))/M$. We keep the heat trace hypothesis and replace the logarithm by $\log(M/h)/\log\log(M/h)$. We also determine the leading worst-case constant for fixed stride in a class of abstract transfers.

**Setting.** Let $P$ be a reversible Markov operator on a compact metric probability space $(X,\pi)$ with full support. Assume a continuous strictly positive transition density relative to $\pi$, and nonnegative operator spectrum. Finite positive-entry reversible matrices with nonnegative spectrum are included. A finite abelian group $\Gamma$ of order $D$ acts continuously by measure-preserving symmetries commuting with $P$. The fixed subspace is called neutral. Write

$$
 Z(j)=\operatorname{Tr} P^j,\qquad H(j)=\operatorname{Tr}_{\rm neutral} P^j,\qquad j\ge 2 .
$$

The ground law $V_s$ starts at $\pi$ and takes $s$ transitions. The periodic law on $M$ labeled sites weights product $\pi$ by the product of the transition densities around the cycle, divided by $Z(M)$. Its restriction to sites $0,\ldots,s$ is $W_s$. The distance $d_s=\sup_A|W_s(A)-V_s(A)|$ includes the two endpoints, with one site for $s=0$. The same extra conditional data may be sampled on the observed transitions in both laws. Keeping the endpoints then leaves the distance unchanged.

Assume integers $M\ge4$, $s\ge0$ and $2\le h<t=M-s$, with

$$
 H(h)\le 1+q,\qquad 0<q<1. \tag{1}
$$

Fix $D,q$. For asymptotics put $x=M/h$, $\ell=\log x$, $L=\log\ell$ and take $x\to\infty$, $s=o(M)$. Define

$$
 G=\frac{s+h\ell/L}{M},\qquad C_D e^{C_D}=(D-1)/e,\quad C_D\ge0 .
$$

**Theorem.** Uniformly over the stated transfers,

$$
 d_s\le (C_D+o(1))G . \tag{2}
$$

For every fixed abelian group with $D\ge2$, the supremum of $d_s$ in this class is of order $G$ for all allowed asymptotic strides. If $h=o(L)$, including fixed $h$, then

$$
 \sup d_s=(C_D+o(1))G . \tag{3}
$$

The lower bounds already hold with finite state spaces that can depend on $M,h$. The proof of (2) and a finite bound follow below. [The matching construction](examples.md) proves (3) and the general lower bound. The upper bound applies to Wilson transfer under (1). The examples establish sharpness in the abstract class only.

## 2. Trace and endpoint identities

Here are details of the transfer argument used by Ge. The continuous kernel is Hilbert–Schmidt. Positivity improvement makes the eigenvalue 1 simple, and the constants lie in the neutral space. Choose an orthonormal eigenbasis of character vectors for the positive eigenvalues $r_i$ of $P$. Write $P f_i=r_i f_i$ and use the continuous versions of these functions. For $j\ge2$ the transition density satisfies

$$
 K_j(y,x)=\sum_i r_i^j f_i(y)\overline{f_i(x)}.
$$

Indeed, pair the two one-step kernel sections through $P^{j-2}$ and expand in the eigenbasis. The one-step sections are orthogonal to the kernel of $P$ by continuity and full support. Cauchy–Schwarz gives absolute convergence even on the diagonal. In particular integrating the diagonal gives $Z(j)$. If $U_g$ acts by the symmetry $g$, the trace of $U_g P^h$ is a shifted diagonal integral and is nonnegative. Averaging over the group, including the identity, gives $Z(h)\le D H(h)$. More generally the character projection weights these same traces by complex numbers of modulus one before averaging. Therefore

$$
 \operatorname{Tr}_{\chi}P^h\le H(h)\quad\text{for every character }\chi. \tag{4}
$$

Integrating out the complementary path gives $dW_s/dV_s=K_t(X_s,X_0)/Z(M)$. For a normalized mode $f$ of eigenvalue $r$ write $Y_f=\operatorname{Re}(f(X_s)\overline{f(X_0)})$. Under $V_s$ its mean is $r^s$. Stationarity bounds the first absolute moment of each endpoint product by one. Thus summation under the expectation is justified by $Z(t)<\infty$ and

$$
 d_s\le\frac{1}{2Z(M)}\sum_i r_i^t\,\mathbb E_{V_s}|Y_{f_i}-r_i^s|. \tag{5}
$$

## 3. Filtering the modulus

For one mode put $u=|f|$, $m=\pi u$, $v=1-m^2$ and $A=P^h$. Since $f$ transforms by a character, $u$ is neutral. By kernel positivity $P^j u\ge r^j u$. The difference $u-P^j u$ has mean zero and its positive part is bounded by $(1-r^j)u$. Also $A$ has norm at most $q$ on centered neutral functions by (1). These facts give

$$
 \|u-P^j u\|_1\le 2j(1-r)m,\qquad
 r^h\le \langle u,Au\rangle\le m^2+qv,\qquad
 v\le \frac{h(1-r)}{1-q}. \tag{6}
$$

The one-sided estimate in (6) and the use of the real endpoint product below come from [#15497, §3](https://github.com/OpenRSI-Foundation/physics-commons/issues/15497). The next step uses the *sum* of the neutral eigenvalues to accelerate the approximation to the constant function.

Let $\lambda_i$ denote the eigenvalues of $A$ on centered neutral functions in nonincreasing order, counting multiplicities, with zero padding if necessary. For $k\ge1$ set

$$
 F_k(z)=\prod_{i=1}^k\frac{z-\lambda_i}{1-\lambda_i}
       =\sum_{j=0}^k c_j z^j,\qquad
 B=\frac{1+q}{1-q},\qquad R_k=\frac{(q/k)^k}{1-q}.
$$

The filter preserves constants. It vanishes at the first $k$ eigenvalues. At each remaining spectral point the numerator has magnitude at most $\prod_{i\le k}\lambda_i\le(q/k)^k$. The denominator is at least $1-\sum_{i\le k}\lambda_i\ge1-q$. Thus $\|F_k(A)(u-m)\|_2\le R_k\sqrt v$.

The coefficients alternate in sign, allowing zero coefficients. Their absolute generating polynomial is $\prod_{i\le k}(z+\lambda_i)/(1-\lambda_i)$. Consequently

$$
 \sum_j |c_j|\le B,\qquad
 \sum_j (k-j)|c_j|=\left(\sum_j|c_j|\right)
                   \sum_{i\le k}\frac{\lambda_i}{1+\lambda_i}\le Bq . \tag{7}
$$

The first inequality follows by successively replacing two arguments $a,b$ in the product of $(1+a)/(1-a)$ and $(1+b)/(1-b)$ by $(a+b)/(1+ab)\le a+b$. The second follows by differentiation at 1.

Using (6) directly on $\sum_j c_j(u-A^j u)$ costs a factor $Bk$. For the leading constant, use instead

$$
 u-F_k(A)u=u-A^k u+\sum_j c_j A^j(A^{k-j}u-u).
$$

By $L^1$ contraction, (6) and (7), the cost is now $k+Bq$. Taking the better of the two estimates yields

$$
 \|u-m\|_1\le 2h(1-r)b_k+R_k\sqrt v,\qquad
 b_k=\min(Bk,k+Bq). \tag{8}
$$

The polynomial is a proof device. Evaluating the bound needs only the trace cap, with no reconstruction of the individual eigenvalues.

## 4. A finite inequality

Expanding around $m$ gives $\|u^2-1\|_1\le 2m\|u-m\|_1+2v$. The identity

$$
 2Y_f=u(X_s)^2+u(X_0)^2-|f(X_s)-f(X_0)|^2
$$

has a last squared term of mean $2(1-r^s)$. Its centered first absolute moment is at most twice that mean. Hence $\mathbb E|Y_f-r^s|\le\|u^2-1\|_1+2s(1-r)$. Put

$$
 J=\frac{\sum_i r_i^t(1-r_i)}{Z(M)},\quad
 U=\frac{\sum_i r_i^t\sqrt{v_i}}{Z(M)},\quad
 A_k=s+2hb_k+\frac h{1-q}.
$$

Equations (5)–(8) imply $d_s\le A_k J + R_k U$. Since $r^{t-h}(1-r)\le 1/(t-h)$ by the geometric sum, $Z(M)\ge1$ and $Z(h)\le D(1+q)$, we have

$$
 J\le\frac{D(1+q)}{t-h},\qquad
 U\le D(1+q)\min\left(1,\sqrt{\frac{h}{(1-q)(t-h)}}\right).
$$

For the square root use (6) and Cauchy–Schwarz in the weighted sum. In particular every integer $k\ge1$ gives the computable estimate

$$
 d_s\le D(1+q)\left[\frac{A_k}{t-h}
 + R_k\min\left(1,\sqrt{\frac{h}{(1-q)(t-h)}}\right)\right]. \tag{9}
$$

Replacing $b_k$ by $Bk$ and the minimum multiplying $R_k$ by 1 is valid but weaker. The trivial bound 1 is always available.

## 5. The leading constant

Let $\rho=(1+q)/2<1$. By (4) each nontrivial character has at most one eigenvalue with $r^h>\rho$. In the neutral sector only the constant qualifies. The contribution from all $r^h\le\rho$ to $MJ$ is at most

$$
 D(1+q)\frac{2M}{t-h}\rho^{(t-h)/(2h)}=o(1).
$$

Indeed split $r^{t-h}$ in half and use $r^a(1-r)\le1/a$ for $a>0$, which follows from $1-r\le-\log r$. For the remaining nonconstant modes put $y_i=-M\log r_i$. Uniformly for $y\ge0$, $ye^{-(1-s/M)y}=ye^{-y}+o(1)$ by the mean value theorem with bounded $y^2e^{-y/2}$. Since $M(1-r_i)\le y_i$, retaining only these modes and the vacuum in the denominator gives

$$
 MJ\le \frac{\sum_i y_i e^{-y_i}}{1+\sum_i e^{-y_i}}+o(1)\le C_D+o(1).
$$

There are at most $D-1$ terms. The last step uses $(y-C_D)e^{-y}\le e^{-1-C_D}$ and $(D-1)e^{-1-C_D}=C_D$. Equality in this scalar optimization occurs for $D-1$ arguments equal to $1+C_D$.

For large $x$, choose $k=\lceil\ell/[2(L-2\log L)]\rceil$. Then $k\sim\ell/(2L)$ and $\log(k/q)\ge L-2\log L$ eventually. Thus $R_k\le x^{-1/2}/(1-q)$, while $U=O_{D,q}(x^{-1/2})$. This is why it suffices to filter roughly half as many levels as a bound using only $U=O(1)$ would suggest. We obtain $R_k U=O(1/x)=o(G)$ and $A_k=(1+o(1))(s+h\ell/L)$. Applying the weighted estimate before (9) proves (2). All asymptotic errors are independent of the kernel and the state-space size.
