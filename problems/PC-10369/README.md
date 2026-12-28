# An entropy bound on the empty-start threshold of the square torus sandpile

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-10369](https://openrsi.foundation/openrsi-physics/commons/p/PC-010369/) · Partial result

## Result

Write $N=n^2$. On the degree-four square torus, start empty, add independent uniform grains and let $M_n$ be the first nonstabilizable loading time. I obtain

$$
 \Pr\{M_n>\lfloor 2.447N\rfloor\}\le \exp(-cN)
 \quad(n\text{ sufficiently large}),\qquad
 \limsup_{n\to\infty}\mathbb E M_n/N\le 2.447                 \tag{1}
$$

for some $c>0$. This uses the known one-site wired sandpile probabilities. A version using only a determinant and the height range gives 2.63. The bounds concern the actual torus at a fixed number of insertions. The predicted separation from $17/8$ remains open, as does existence of the threshold limit.

The idea is to subtract a random, independently sampled collection of recurrent boxes from the initial loads. The difference and **one stable output** determine the subtracted configuration uniquely. At high density there are too few possible pairs of typical differences and stable outputs. The boxes need no assumptions about mixing by the additions.

## 1. The injection

Use the positive graph Laplacian. Designate one vertex $o$ as a bookkeeping sink, leaving the physical dynamics unchanged. If a configuration of counts $X$ can be stabilized to $S$ on the torus, then $X-S=\Delta u$ for integer toppling counts. Subtract $u(o)$ from all counts. Restricting off $o$ shows that $X$ and $S$ have the same class modulo the reduced Laplacian. This is only a necessary condition, which suffices here. The raw count vector after $m$ insertions has the same class as the sequentially stabilized vector on $\{M_n>m\}$.

Use the standard burning criterion and the fact that different recurrent configurations have distinct reduced-Laplacian classes (see [Levine, recurrent decomposition](https://arxiv.org/pdf/1402.3283) and [the burning bijection](https://arxiv.org/pdf/1405.5397)). Place disjoint $L\times L$ boxes between single rows and columns of separating sites. Use $\lfloor n/(L+1)\rfloor$ boxes per direction, filling any unused space with more separating sites. Choose the origin on their connected grid. An auxiliary vector $Y$ has height 3 on every separating site, including $o$, and on each box an arbitrary recurrent configuration with all exterior sites wired. All such $Y$ are distinct in the quotient off $o$. Indeed burn $o$ and then the connected grid of 3s, which need just one burnt neighbor each. The remaining boxes now burn separately. The height assigned at $o$ is a fixed convention and has no effect on this argument.

For each pair $(X,Y)$ that admits a stable output $S$ in the class of $X$ with the required total mass, choose one such output by any fixed tie rule. Then

$$
                (X,Y)\longmapsto (X-Y,S)
$$

is injective: subtract $X-Y$ from $S$ to find the class of $Y$. That determines $Y$ and hence $X$. The use of an ordinary integer difference in the first coordinate is important.

## 2. A test in terms of entropies

In this section $X$ has independent Poisson entries of mean $\rho$. Independently, let $Y$ have independent uniformly recurrent wired boxes. Let $P$ denote one Poisson variable, $J$ an independent height in the infinite wired sandpile, and $H$ discrete entropy in nats. Put

$$
 a=\frac{4}{\pi}\sum_{k\ge0}\frac{(-1)^k}{(2k+1)^2},
 \qquad b(\rho,y)=\log(1+y+y^2+y^3)-\rho\log y.
$$

For any $y>1$ a sufficient condition for an exponential threshold upper tail at $\lfloor\rho N\rfloor$ is

$$
          a+H(P)-H(P-J)>b(\rho,y).                          \tag{2}
$$

Here is a proof keeping the limits in order. Let $Y_L$ be one box, $X_L$ its independent load vector and $a_L=H(Y_L)/L^2$. By the reduced determinant count,

$$
 a_L=\frac1{L^2}\sum_{i,j=1}^L
 \log\!\left(4-2\cos\frac{i\pi}{L+1}-2\cos\frac{j\pi}{L+1}\right)
 \longrightarrow a.
$$

The logarithmic singularity at the origin is integrable, with the corresponding Riemann sums controlled by summing dyadic annuli using the quadratic bounds there. Integrating the second angle first gives $\pi^{-1}\int_0^\pi\operatorname{arcosh}(2-\cos x)\,dx=(4/\pi)\int_0^{\pi/2}\operatorname{arsinh}(\sin t)\,dt$. Replacing $\sin t$ by $z\sin t$ and differentiating the integral gives $\arctan(z)/z$, yielding the series.

Entropy subadditivity gives

$$
 L^{-2}H(X_L-Y_L)\le L^{-2}\sum_i H(P-Y_L(i)).
$$

For a uniform site in the box the height law converges to the infinite wired law by bulk convergence along exhaustions ([Gamlin and Járai](https://arxiv.org/abs/1405.5397)). Equivalently, distances to the boundary tend to infinity in probability and any sequence of sites deep in the boxes has a translated exhausting subsequence. By concavity the right side is bounded above by the entropy for the mixed site law, which tends to $H(P-J)$. Continuity here follows from the uniform factorial Poisson tail with shifts in $\{0,1,2,3\}$.

Fix $L$ sufficiently large, independently of $n$. The fraction in boxes tends to $p_L=L^2/(L+1)^2$. The remaining sites have deterministic $Y$ and hence difference entropy $H(P)$ each. Consequently

$$
 \lim_{n\to\infty}\frac{H(X,Y)-H(X-Y)}N
 =p_L\left[H(P)+a_L-L^{-2}H(X_L-Y_L)\right].
$$

By (2), for this choice of $L$ the limit exceeds $b(\rho,y)$ by a fixed positive margin.

For clarity, an entropy inequality for averages alone would not imply (1). The joint law of $(X,Y)$ and the marginal law of $X-Y$ each factor across boxes and individual separating sites. For any fixed small $\epsilon>0$, outside an event of probability $\exp(-\Omega_L(N))$,

* the realized input pair has probability at most $\exp[-H(X,Y)+\epsilon N]$,
* the realized difference lies in a set of at most $\exp[H(X-Y)+\epsilon N]$ values.

Indeed apply exponential concentration to the sums of negative log probabilities under each law, in the lower and upper directions respectively. For any fixed box law $p$ the needed positive exponential moment is $\sum p^{1-\delta}<\infty$ for $0<\delta<1$. This follows from the finite mixture of translated product Poisson laws and subadditivity of the fractional power. There are only two block types at fixed $L$, so the centered log moment generating functions are bounded by constants times the squared tilt near zero. Counting outcomes of probability at least $\exp[-H(X-Y)-\epsilon N]$ gives the second assertion.

At total mass $m=\lfloor\rho N\rfloor$ the number of possible stable outputs with that mass is at most $(1+y+y^2+y^3)^N y^{-m}$. Multiplying this by the typical difference count and the maximum typical input probability, using the injection and taking $2\epsilon$ below the margin, gives an exponentially small bound on the joint event of that total and existence of a stable output. A Poisson variable of mean $\rho N$ hits $m$ with probability of order $N^{-1/2}$ by Stirling. Conditioning on that total gives exactly the multinomial distribution of raw insertion counts. Thus the upper tail is exponentially small in the required fixed-load experiment. Finally $M_n\le3N+1$ by mass conservation, giving the mean bound.

## 3. Checking the numbers

I use heights $0$ through $3$. The known square-lattice one-site probabilities in this convention are

$$
 p_0=2/\pi^2-4/\pi^3,\quad
 p_1=1/4-1/(2\pi)-3/\pi^2+12/\pi^3,\quad
 p_2=3/8+1/\pi-12/\pi^3,\quad p_3=1-p_0-p_1-p_2 .
$$

See [Exact integration of height probabilities, Eqs. (1a), (17)](https://arxiv.org/pdf/1207.6074) and [Multipoint correlators, Sec. 4](https://arxiv.org/pdf/1707.09296) with the corresponding one-unit shift. The mean check is $17/8$. No independence of different heights in a recurrent box has been assumed.

[check.py](check.py) uses rational enclosures with $\rho=2447/1000$ and $y=5/2$. Its [output](check_output.txt) gives

$$
 a\ge1.16624262,\quad H(P)\ge1.81876024,\quad
 H(P-J)\le1.99268938,\quad b\le0.99160102.
$$

The gap exceeds 0.00071. For verification, bound the Catalan series by 400 terms from below, use the alternating series for $\exp(-\rho)$ through degrees 49 and 50, and scale logarithms by powers of two to $1\le x\le2$. Sum the odd series for $2\operatorname{artanh}[(x-1)/(x+1)]$ through degree 39, with the remaining geometric majorant. The elementary brackets on $\pi$ and Euler's number in the program also follow from Machin's formula and the exponential series. For $H(P)$ keep terms 0 through 23. For $H(P-J)$ sum the convoluted probabilities at $-3,\ldots,19$. At $k\ge20$ each probability is at most $\Pr(P=k)$, and $-x\log x\le\sqrt x$ on $[0,1]$. The sum of the square roots of those Poisson probabilities is below $4\cdot10^{-6}$ by a geometric series.

There is a second check independent of the precise height probabilities. For any box site the variance of $Y_L(i)$ is at most $9/4$. Adding independent uniform noise of width one to the integer difference preserves its entropy as differential entropy and adds $1/12$ to its variance. Gaussian maximal entropy therefore bounds the difference entropy per site by $\frac12\log[2\pi\exp(1)(\rho+9/4+1/12)]$. The second calculation uses this bound directly at $\rho=2.63$, $y=3.5$, with margin above 0.011. No infinite-volume height formula or convergence is needed in this variant.

## 4. What remains

[The numerical work of Fey, Levine and Wilson](https://arxiv.org/abs/1001.3401) targets a much smaller separation. [Hough, Jerison and Levine, Theorem 1](https://arxiv.org/pdf/1703.00827) give a near-3 nonstabilization result for i.i.d. loads on the infinite lattice and discuss the unspecified constants. The present finite-torus count uses a different event. I do not infer an infinite-lattice Poisson threshold from (1).

There is a concrete limitation to this count. At density $17/8$ even the optimal unrestricted stable-output exponent $\inf_{y>1} b(17/8,y)$ exceeds $a$. The left side of (2) is at most $a$ because conditioning the difference on $J$ restores the entropy of $P$. To approach the proposed separation one must exploit more than the number of unconstrained stable arrays. No sign of the deviation from $17/8$ follows here.
