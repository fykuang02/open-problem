# A single equal-time spin-pair observable with flat spatial spectrum

Use the scales, band and conventions of the [slower spin test](README.md). There is also a necessary condition involving a density defined **at one time**, with no temporal filters on either input. Use the same smooth probability weights at length $r$ as in that test, with independent samples $u,v$, and define for $m>0$
$$
 a_m(r)=\mathbb E\operatorname{sgn}(m+u-v),\qquad
 d_m(r)=a_m(r)-a_m(2r),\qquad
 D_i(r)=\sum_{m>0}d_m(r)(S_i\times S_{i+m})^z .
$$
The sign of zero is zero. There is a single dyadic $r$ satisfying
$$
 \sigma-o(1)\le\log_t r\le\sigma+2a+o(1)
$$
for which
$$
 \int_{\mathcal B}d\Sigma^{\rm conn}_{D(r)}
 \ \ge\ t^{\sigma-o(1)}/L .                                     \tag{1}
$$
The test in this version needs no clipping. The full equal-time spatial spectral density with momentum measure $dk/(2\pi)$ is exactly $\sum_m d_m(r)^2/8$, independent of momentum by orthogonality of the ordered Pauli pairs. It is $O(r)$ since the coefficients vanish for $m>2r$. Thus at the threshold the lower bound nearly exhausts the available spatial power in exponent, with the spatial band chosen arbitrarily narrow on the logarithmic scale.

## Extracting a single length

Use the original untruncated test preceding (3) in the companion note, of second norm at most one. It forces
$$
 \|P_{\mathcal B}\Delta_t Q^z\|_2\gtrsim\sqrt L\, t^{1-\nu}/\log T ,
$$
where $P_{\mathcal B}$ denotes the joint spectral projection. Take dyadic $r_-\asymp t^{\sigma-\eta}$ and $r_+\asymp t^{\sigma+2a+\eta}$ with arbitrarily small fixed $\eta>0$. At the lower end the change on replacing $Q$ by $Q_{r_-}$ costs $O(\sqrt{Lr_-})$ by the static strip estimate. At the upper end
$$
 \|\Delta_t Q_{r_+}\|_2\lesssim_{\log} L t^\nu/r_+ .
$$
Indeed the exact two-spin increment in Section 2 of the companion proof contains $O(L)$ products per interval. The transfer average costs $Ct^\nu/\sqrt{r_+}$ in second norm and the spin average can be clipped at $C\sqrt{\log t/r_+}$ with negligible tail against the $O(t)$ transfer operator norm. Both errors are power-small relative to the lower bound. Telescope the dyadic differences $Q_r-Q_{2r}$ and use $\|\Delta_t\|\le2$ to get at one length
$$
 \|P_{\mathcal B}(Q_r-Q_{2r})^z\|_2\gtrsim\sqrt L\,t^{1-\nu}/(\log T)^2 .
$$

Let $F(i,j)$ be the probability that both sites lie in the random interval. Its change on shifting either index by one is at most $2/L$ because each endpoint is uniformly distributed over $L$ sites. In the ordered coefficient at sites $i<j$ of $Q_r$, the exact weight is
$$
 \mathbb E[\operatorname{sgn}(j-i+u-v) F(i-u,j-v)].
$$
The reversed preimage contributes the negative sign after interchanging the dummy shifts, and coincident preimages are omitted. Replacing $F(i-u,j-v)$ by $F(i,j)$ incurs $O(r/L)$ per pair on $O(L^2)$ pairs. In the difference the resulting coefficient vanishes beyond $2r$, so one can further replace $F(i,j)$ by $F(i,i)$ with the same error estimate. By orthogonality the total second norm error in replacing the charge difference by $\sum_i F(i,i)D_i(r)$ is $O(r)$. This is negligible since
$$
 (\lambda+\sigma)/2-(\sigma+2a)\ge(\lambda_0-\sigma)/2-o(1)>0.
$$
Use the triangle inequality over $O(L)$ translates and let $\eta$ tend slowly to zero as in the companion note. This proves the full-measure lower bound in (1).

## Removing the high-frequency paired contribution

Write $\mu(dp,d\omega)$ for the single-spin joint law with spatial marginal $\chi\,dp/(2\pi)$, $\chi=1/4$. Its Gaussian comparison has independent spin axes. For $d(p)=\sum_{m>0}d_m(r)e^{imp}$, the pair spectrum is the pushforward under addition of
$$
 |d(p_1)-d(p_2)|^2\,d\mu(p_1,\omega_1)d\mu(p_2,\omega_2).
$$
This follows by writing the Gaussian product with the $x$ spin first in each term. One of the two frequencies has modulus at least $1/(16t)$ on the output band. For $|k|\le L^{-1+\epsilon}$ we claim
$$
 \int_{|\omega|\ge 1/(16t)} |d(\pm p+k)|^2\,d\mu(p,\omega)
      \lesssim t^{2\nu}/r .                                    \tag{2}
$$
Indeed the sequence $d_m$ extended by zero for $m\le0$ has first differences $O(1/r)$ and second differences of total absolute sum $O(1/r)$. The first differences of $a_m$ are sums of two neighboring probabilities of $u-v$. These are $O(1/r)$ with first differences $O(1/r^2)$ by smooth sampling. The zero extension costs $O(1/r)$ at the left edge since $a_0=0$. Modulation by $e^{ikm}$ and reflection preserve these estimates since $|k|r\lesssim1$. By continuity, the time change of the corresponding spin sum is a sum of transfers with differenced weights. Summation by parts and the width envelope bound its second norm by $C t^\nu/\sqrt r$ for every time in $[0,t]$. Averaging its square over that interval proves (2) since $2(1-\sin y/y)$ has a positive lower bound on $|y|\ge1/16$.

For each choice of fast spin integrate out the other frequency and use its flat spatial marginal, changing the remaining momentum variable to the output $k$. Both terms bounding the squared difference now obey (2), with shift zero or $k$. The pair weight is at most $C L^{-1+\epsilon}t^{2\nu}/r$, negligible by $\sigma+\sigma-2\nu=4-6\nu>\lambda\epsilon$. This proves (1).

An estimate $t^{o(1)}(r/L)(r/t)^\theta$ on the left of (1) would require $\theta(1-\sigma-2a)\le2a+o(1)$. Thus any fixed positive gain at the threshold, or a gain with $\theta=1/20$ at $\nu=0.6595$, would exclude the respective slow envelope. This last implication is conditional on a decay estimate for the connected part.
