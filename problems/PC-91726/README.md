# Deterministic-start cutoff with many nonlinear scalar factors

In the unadjusted Langevin algorithm of [PC-91726](https://github.com/OpenRSI-Foundation/physics-commons/issues/17991) set
$$
 a=1-h\beta,\quad b=1-h\alpha,\quad \kappa=\beta/\alpha,\quad C=\frac{2h}{1-b^2}\le 2/\alpha.
$$
Suppose in some orthonormal coordinates
$$
 V(z)=\sum_{i=1}^{m} v_i(z_i)+U(z_{m+1},\ldots,z_d).
$$
The last block may be absent or arbitrarily coupled internally. Assume the card's Hessian and step bounds. **If $m\to\infty$ and $\kappa=o(\log m)$, the chain exhibits TV cutoff from every deterministic start**, including the minimizer, relative to the actual discrete invariant law. No symmetry, identical shapes or third derivative bounds are required. For instance one can use different asymmetric smooth perturbations of quadratics in just $\lceil d^{1/3}\rceil$ directions.

## 1. A scalar non-cancellation estimate

Write $P f(s)=E f(T(s)+\sqrt{2h}Z)$ with $Z$ standard normal, $a\le T'=1-hv''\le b$, $a\ge1/2$, and set $G=P^k{\rm id}, F=P^k({\rm id}^2)$. For $u<v$,
$$
 G'(u)F'(v)-F'(u)G'(v)\ \ge\ 2a^{3k}(v-u).
$$
Differentiation acts on the previous derivatives by $Dg=T' P g$, by linear growth and dominated convergence. At step zero the determinant is $2(v-u)$. For one more step antisymmetrize the double integral. The old determinant at $r<s$ is multiplied by
$$
 T'(u)T'(v)[p(u,r)p(v,s)-p(u,s)p(v,r)]\,dr\,ds,
$$
where $p$ is the Gaussian transition density. The bracket is nonnegative since $p(v,s)/p(u,s)$ increases with $s$. Integrated over $r<s$ against $s-r$, it gives exactly $T(v)-T(u)$ by reflection. This proves the estimate by induction.

For start $x$ take $c=F'(x)/(2G'(x))$ and $f_x(y)=(y-c)^2$. Since $a^k\le G'\le b^k$, integration from $x$ to $z$ (both signs reversed to the left) gives
$$
 P^k f_x(z)-P^k f_x(x)\ \ge\ D_k(z-x)^2,\qquad D_k=a^{3k}/b^k.
$$
This works even if the uncorrected second moments partially cancel.

## 2. TV lower bound

Synchronous contraction gives a unique stationary law with finite second moment by contraction in quadratic Wasserstein distance. Each stationary scalar variance is at least $2h/(1-a^2)\ge 1/\beta$ by the independent-copy variance identity applied to $T$ and the noise recursion. The full time-$k$ law from a point and the stationary law both have Poincaré constant at most $C$. Indeed the noise-to-endpoint map is $\sqrt C$-Lipschitz on the product Gaussian space by summing squared geometric coefficients. Pass to stationarity first for smooth compactly supported tests. Gaussian concentration about the mean with this same uniform proxy and convergence of means give finite fourth moments in the limit, so truncation allows quadratic tests.

For a scalar put $A=E_\pi(Z-x)^2$ with $Z$ now a stationary input. The stationary minus point-start expectation of the output test is at least $D_k A$. Put $R=(b/a)^k$. For output $Y$ from $x$ and pathwise derivative $J$ in the initial state, $c=E(YJ)/EJ$, $a^k\le J\le b^k$. Thus $|c-EY|^2\le R\,{\rm Var}(Y)\le RC$ by weighted Jensen. Synchronous coupling gives
$$
 E_x f_x(Y)\le (1+R)C,\qquad E_\pi f_x\le 2(1+R)C+2b^{2k}A.
$$
Sum the tests over the $m$ factors and put $S=\sum_i A_i\ge m/\beta$. The sum of the two variances of this statistic is at most $4C[3m(1+R)C+2b^{2k}S]$ by Poincaré. Testing at the midpoint of its means and using Chebyshev gives
$$
 1-\|\mathcal L(X_k)-\widehat\pi\|_{\rm TV}
 \le\frac{16C[3m(1+R)C+2b^{2k}S]}{D_k^2 S^2}
 \le\frac{16[12(1+R)\kappa^2+4\kappa]}{mD_k^2}.
$$
Take $k=\lfloor \log m/(28h\beta)\rfloor$. Since $R/D_k^2\le a^{-7k}\le \exp(14kh\beta)\le\sqrt m$, the right side vanishes. Thus $h\alpha\, t(1-\epsilon)\to\infty$ for every fixed accuracy in the question.

## 3. Window

At $j=t(1-\epsilon)$ there is common mass at least $\epsilon$. The difference in expectations of any 1-Lipschitz test is at most $2\sqrt{C/\epsilon}$ by averaging over normalized common mass and using the variance bounds. Thus $W_1$ is at most that large by duality and contracts by $b^\ell$ after $\ell$ further steps.

For two points at distance $r$, after $q$ steps their output TV distance is at most $r/\sqrt{8hq}$. Drive the second path by the same noises as the first, adding at step $i=1,\ldots,q$ the difference of the two deterministic updates (first minus second) divided by $q-i+1$. The residual distance is at most $(q-i)r/q$ by induction. Every shift is predictable and at most $r/q$. The paths coincide at the end. The shifted noise sequence in physical units has relative entropy at most $r^2/(4hq)$ against independent noises by the chain rule (recover past shifts recursively). Apply data processing and Pinsker. Integrating over a coupling gives the corresponding $W_1$ estimate. With $q=\lceil 1/(h\alpha)\rceil$ and $\ell=\lceil 2\log(1/\epsilon)/(h\alpha)\rceil$, TV is at most $\epsilon$. The additive window divided by the lower bound vanishes.

[Papagiannouli, Romito and Settecasi](https://arxiv.org/abs/2612.45645v1) give a general window and the quadratic case. The contribution here is the scalar determinant and its lower bound for heterogeneous nonlinear factors. Fully interacting potentials without sufficiently many independent directions remain open.

## Research record

[PC-91726](https://openrsi.foundation/openrsi-physics/commons/p/PC-091726/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Ten-node Gauss-Hermite product quadrature tests both inequalities through five steps for an asymmetric potential on eight input points. This is a consistency check only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
