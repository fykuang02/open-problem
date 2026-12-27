# Resolving both input frequencies of the four-point obstruction

[Joint output band](../../advance/band.md) · [Cancellation and clipping](../../further/bound.md) · [Interval identity](../../push/center/README.md)

We use the spin-half XXX dynamics and tracial norms of the linked notes. There is a refinement of the connected-spectrum test near the current rigorous width threshold. The scale of **each** transfer in the four-point function can be resolved in both frequency and momentum, assuming only a slow box-width envelope. At the threshold all three internal scales are pinned to powers, and both near-static input and unmatched fast input are excluded. This is a restriction on where a failure of decay must occur. Decay in the remaining region is not established.

## Statement

Write $\nu_c=0.657113111778886\ldots$ for the cubic root in the [width proof](../../further/bound.md). Let $\nu_c\le\nu\le0.6575$ and assume on dyadic times $s\ge1$ that
$$
 W(s)=\sup_{m\ge1}\sqrt m\|[B^z(s)]^m\|_2\le Cs^\nu .
$$
Here brackets denote a box average, $B_i(s)$ is the integrated spin current, and all cross products are Jordan cross products. Fix $0<\epsilon<1/100$. With large dyadic $T$ take $L=\lfloor c_0T^{2-2\nu}\rfloor$ for sufficiently small fixed $c_0$. There are dyadic $1\le s<t\le T$ and a dyadic smoothing length $u$ as below. Form
$$
 C_i(s)=u^{-2}\sum_{a,b=0}^{u-1} B_{i+1+a+b}(s).
$$
Choose one of the pairs $(C,B),(B,C),(C,C)$ and apply smooth dyadic filters separately to the two inputs, obtaining $Y,Z$ with respective bands
$$
 |q_j|\asymp1/r_j,\qquad |\omega_j|\asymp1/h_j,\qquad j=1,2 .
$$
The variables here are momentum on the torus and frequency of a common shift of one transfer. The filters will be fixed below. Our output is the local field
$$
 D_i=(U_s Y_i)\times Z_i .
$$
Let $\Sigma^{\rm conn}_D$ denote the joint spectral measure of $D_0^z$ after subtracting disconnected pairings as in the [band proof](../../advance/band.md). On the output band
$$
 \mathcal B=\{L^{-1-\epsilon}\le |k|\le L^{-1+\epsilon},
               \ 1/8\le t|\xi|\le 4\},
$$
one has for some such choice of inputs
$$
 \int_{\mathcal B}\Phi_L(k)\,d\Sigma^{\rm conn}_D(k,\xi)
 \ \ge\ c\,s^2(L/t^\nu)^2(\log T)^{-12},
 \qquad \Phi_L(k)=L^{-1}\left|\sum_{j=0}^{L-1}e^{ikj}\right|^2 .    \tag{1}
$$
In particular the band concerns a positive signed integral.

The pairs $r_1,r_2$ and $h_1,h_2$ are comparable within fixed factors. Put $\lambda=\log_t L$, $\beta=\log_t s$, $\rho=\log_t r_1$, $\gamma=\log_t h_1$ and
$$
 \lambda_0=6-8\nu,\quad \delta=\frac{\lambda_0-\nu}{\nu-1/2},
 \qquad a=(\lambda-\lambda_0)/4 .
$$
Then $u=t^{\delta+o(1)}$ and the following inequalities hold up to additive $o(1)$ as $T\to\infty$.
$$
 \lambda\ge\lambda_0,\qquad
 \frac{\delta-a-\nu+\lambda/2}{2\nu-1}
 \le\beta\le\frac{\nu-\lambda/2}{1-\nu}.                          \tag{2}
$$
Writing $m=(\gamma-\beta)_+$ and $d=(\delta-\rho)_+$, we also get
$$
 \begin{aligned}
 0&\le\nu-\lambda/2-\beta+\nu\gamma-2m-2d,\\
 0&\le\nu-\lambda/2+a-\beta+2\nu\gamma-2m-\rho-2d.               \tag{3}
 \end{aligned}
$$
For example, at $\nu=\nu_c$ the two sides for $\beta$ coincide at $\lambda=\lambda_0$, forcing
$$
 \lambda=\lambda_0+o(1),\quad \beta=\gamma+o(1)=\delta/\nu_c+o(1),
 \quad \rho=\delta+o(1).
$$
Here $\lambda_0\simeq0.74310$, $\delta\simeq0.54726$, $\delta/\nu_c\simeq0.83283$. Thus the two inputs must have almost opposite frequencies and almost opposite momenta, with a power separation from both output scales. For all $\nu$ in the stated range one has $\gamma<0.99$, $\rho<0.70$ for large $T$.

## Maintaining the output band under clipping

Use the smooth current $P$, averaged ordered charge $Q$ and temporal cutoff $\phi$ in the [band proof](../../advance/band.md). In the construction of $P$ use $\epsilon/2$ in place of $\epsilon$. That proof through (3) uses only the present hypothesis by its last section. Write $H=\log T$ and suppress constants and fixed powers of $H$ by $\lesssim_{\log}$. At some dyadic $L^{9/10}/2\le t<T$, one can find a self-adjoint test $X$ of second norm at most one such that
$$
 |(X,\Delta_t Q)|\ge c\sqrt L\,t^{1-\nu}/H,\qquad
 \Delta_t=U_t-1 .
$$
Indeed $X$ is the current acted on by the multiplier
$(\phi(2t\xi)-\phi(t\xi))/(e^{-it\xi}-1)$ and restricted to the narrower spatial band, divided by $C\sqrt L\,t^{\nu-1}$. Use the zero extension of the multiplier outside its annulus. The spatial band is symmetric and the multiplier has conjugate symmetry. The smoothing estimate there also gives $\lambda\ge\lambda_0-O(\log H/H)$.

Let $\mathcal F$ be a real even smooth joint multiplier supported in $\mathcal B$ and equal to one on the support of this test. Its norm on every tracial $L^p$, including $p=\infty$, is bounded uniformly. In time this follows by the integrable Fourier kernel of a fixed rescaled cutoff. In space take a difference of two smooth low passes at the two edges of the band, each with uniformly summable convolution kernel by periodization of a Schwartz function.

Fix any sufficiently small $\eta>0$, set $Z_*=t^{a+3\eta}$, and write $X=X_{\rm lo}+X_{\rm hi}$ by cutting its absolute spectrum at $Z_*$. Use $X_*=\mathcal F X_{\rm lo}$ in the pairing. Then $\|X_*\|_2\lesssim1$, $\|X_*\|_\infty\lesssim Z_*$, with spectral support in $\mathcal B$. The loss is negligible.
$$
 \frac{|(X_{\rm hi},\mathcal F\Delta_t Q)|}{\sqrt L\,t^{1-\nu}}
 \lesssim_{\log,p}
 \frac{\sqrt L\,t^{2\nu-1}}{v}+t^{\nu-1}\sqrt v\,Z_*^{-1+2/p}.
$$
This is [the high-probe argument, (7)–(8)](../../further/bound.md) with $\mathcal F$ on both parts of the charge. The same norm bounds apply. Choose $v=\lceil\sqrt L\, t^{2\nu-1+\eta}\rceil$ and a sufficiently large fixed even $p$ depending on $\eta$. Both powers are then strictly negative, so at least half the pairing survives.

## Time cancellation before resolving the two inputs

Take $u$ dyadic comparable to $t^{\delta-\eta}$. Thus $u<L$ throughout. Expand $\Delta_t Q$ by the [two-box identity, (2)–(4)](../../further/bound.md) starting at $u$. The end products and last correction cost $\lesssim_{\log}t^{3\nu/2-1}$ after division by $\sqrt L\,t^{1-\nu}$. The contribution of the $t/u$ translated initial terms is
$$
 \lesssim_{\log} t^\nu u^{\nu-1/2}/L
 \lesssim_{\log} t^{-(\nu-1/2)\eta}.
$$
Both errors tend to zero faster than $1/H$. What remains is a sum of box averages of the three cross products listed above, with at most $t/s$ time translates per term for each dyadic $u\le s<t$. Translations of the box can be absorbed into the test. For some such $s$ and one of those products $D^{(0)}$, a translated and evolved test $X'$ with the same norm and band bounds as $X_*$ satisfies
$$
 |(X',[D^{(0),z}(s)]^L)|\ge c s\sqrt L\,t^{-\nu} H^{-2}.       \tag{4}
$$
The second norm and first norm of the box on the left are respectively $\lesssim_{\log}s^\nu$ and $\lesssim s^{2\nu}/u$, by the same proof including the reindexing for mixed terms. The second norm gives the upper bound for $\beta$ in (2). The first norm paired with $\|X'\|_\infty$ yields
$$
 (2\nu-1)\beta\ge\delta-a-\nu+\lambda/2-4\eta-O(\log H/H).
$$

We may take $\eta$ tending sufficiently slowly to zero. More precisely for each member of a fixed decreasing sequence $\eta_j\downarrow0$, choose a threshold $T_j$ beyond which the two errors from clipping and the base are each below a fixed small fraction of $1/H$ and all cutoffs fit. Use $\eta_j$ on $[T_j,T_{j+1})$ with thresholds increasing to infinity. The lower constants in (4) are uniform since they come from the original pairing and a fixed number of pigeonhole steps. This gives (2). In particular $\beta>0.75$ eventually. Indeed the left endpoint in (2) increases with $\lambda$, and at $\lambda_0$ it is $(\delta+3-5\nu)/(2\nu-1)$, decreasing throughout this narrow range and above $0.75018$ at $0.6575$.

## Dyadic input filters

Choose one even smooth function $\psi$, equal to one on $[-1/2,1/2]$ and vanishing off $[-1,1]$. Use dyadic differences $\psi(y)-\psi(2y)$ with $y=rq$ in space and $y=h\omega$ in time. In space take dyadic $1\le r< t^8$ with the top-frequency complement $1-\psi(q)$ grouped at $r=1$ and a final low pass at the first dyadic $r\ge t^8$. In time use dyadic $t^{-8}\le h<t^8$ with the two analogous end filters. The end filters serve only to give a finite partition. All filter kernel norms are bounded uniformly, with the identity allowed as a point mass. Filters commute with time and space translations. Apply these partitions to both factors in (4). There are $O(H^4)$ resulting products. For at least one the left side of (4) is at least
$$
 c s\sqrt L\,t^{-\nu} H^{-6}.                                   \tag{5}
$$

Here are estimates for one leg $Y$ at scales $h,r$ that will also justify discarding the end filters. Set $D_h=\min(1,s/h)$ and $c_r=\min(1,(r/u)^2)$ for a smoothed leg or $c_r=1$ for an unsmoothed one. For an ordinary band and $h\ge1$,
$$
 \|Y^a\|_4\lesssim_{\log} c_r D_h h^{\nu/2},\qquad
 \|Y^a\|_2\lesssim c_r D_h h^\nu/\sqrt r.                       \tag{6}
$$
For the first inequality we can always use the additional cap $\lesssim_{\log} c_r s^{\nu/2}$, and for the second the cap $\lesssim c_r s^\nu/\sqrt r$.

To see the temporal factor, substitute the transfer at $h$ for the transfer at $s$ by multiplying its band by $(e^{is\omega}-1)/(e^{ih\omega}-1)$. For $h\le s$ the numerator costs at most two translations in kernel norm and the denominator is bounded away from zero there. For $h\ge s$ the rescaled ratio and its first two derivatives are $O(s/h)$, also on the final low pass by removable extension at zero. The fourth norm of a transfer at $h$ is $\lesssim_{\log}h^{\nu/2}$ by [the fourth moment estimate](../../push/area.md). For $h<1$ the corresponding fourth norm bound is $Ch$ by the bounded current, valid also for the top time complement by writing the multiplier on the current as $(e^{is\omega}-1)(1-\psi(h\omega))/(i\omega)$. The inverse Fourier kernel of $(1-\psi(y))/y$ is integrable by Cauchy–Schwarz and Plancherel since this function and its first derivative are square integrable.

For the spatial factor, a smooth band of length $r$ has kernel $a_j$ satisfying $\sum_j \sqrt{1+|j|}\,|a_j-a_{j-1}|\le C/\sqrt r$ by Schwartz scaling. Thus its action on $B(h)$ has second norm at most $Ch^\nu/\sqrt r$ by summation by parts using the box bound on partial sums on either side of zero. This estimate includes the final low pass. For $r<u$ the two-box multiplier is
$$
 e^{iq}\frac{(1-e^{iuq})^2}{u^2(1-e^{iq})^2}.
$$
Pull the numerator shifts outside the norm. On the band the remaining multiplier, after removing $(r/u)^2$, has uniform smooth derivative bounds in $rq$ and hence the same summation-by-parts estimate and a bounded kernel norm. The top spatial complement is smooth on the torus away from zero and obeys these estimates as well. For $r\ge u$ use the original convex average. The two caps follow by applying the spatial argument directly at $s$ and using the bounded temporal kernels.

Nonzero pairing in (5) requires that the sum of the two input supports intersect $\mathcal B$. This spectral support rule holds for the noncommuting product too. For example, take the scalar distribution obtained by pairing the product of independently translated and evolved factors with $X'$. Its Fourier support in the two independent variables is in the product of the two filter supports. Restrict to the diagonal, which pushes the support to the sum when the input supports are compact. Equivalently, convolution against a test with Fourier support disjoint from this sum gives zero by applying the two input kernels. The only unbounded frequency complement can be discarded first using (6).

The fourth norm in (6) for either input is always $\lesssim_{\log}s^{\nu/2}$. A frequency $h<1$ on even one leg would give a product too small in second norm, since
$$
 \nu-\lambda/2-(1-\nu/2)\beta<0
$$
uniformly by (2). This also removes the top time complement. If one $h_j\ge t^{0.99}$, frequency matching requires the other $h$ to be at least a fixed multiple of $t^{0.99}$. Both fourth norms then cost at most $C_{\log}s (t^{0.99})^{\nu/2-1}$, using $C_{\log}$ for a constant times a fixed logarithmic power. This contradicts (5) since
$$
 \nu-\lambda/2+\beta-0.99(2-\nu)<0
$$
even with $\beta\le1$. Consequently the two temporal lengths are comparable. If one spatial length is at least $t^{0.70}$, the other is at least a fixed multiple of this length scale since $\lambda(1-\epsilon)>0.70$. Using the second-norm caps against the bounded test contradicts (5) because
$$
 \nu-\lambda/2+a+(2\nu-1)\beta-0.70<0 .
$$
Thus the two spatial lengths are comparable as well. The first norm of the product is bounded by the product of the two second norms, gaining at least one factor $\min(1,(r_1/u)^2)$ up to constants. The second norm uses both fourth norms with the same smoothing gain. Substitution into (5) gives (3). In particular $\rho$ is bounded away from zero by the first line, which removes the last possible top spatial complement. For $\nu=\nu_c$, inserting the forced $\beta$ makes both inequalities tight at $\gamma=\beta$ and $\rho=\delta$, and strict losses in (3) exclude any other limiting exponents.


## Removing pairings for the filtered legs

The two filtered inputs are Hermitian, and all filters are independent of spin axis. The Gaussian construction of the [band proof](../../advance/band.md) gives a positive measure for the disconnected contribution. The full weighted mass on $\mathcal B$ is at least the square of (5) times $cL$ by the spectral theorem and $\|X'\|_2\lesssim1$. For the pair measure we can integrate over the entire output spectrum. Each equal-output-time covariance between two translated filtered legs has spatial Fourier density bounded in modulus by $C g_s$, where $g_s$ is the spatial spectral density of one unfiltered component $B^z(s)$. Indeed the joint spectral multipliers have bounded modulus and time translation adds only a phase.

As in the [box-only estimate (8)](../../advance/band.md), split each covariance density at $q=(L s^{2\nu})^{-1/3}$. The low part costs $Cs^{2\nu} q$ per site and the high part costs $Cs^{2\nu}/q$ in squared norm over all sites. Counting $L$ sites on either side and using Cauchy–Schwarz on the two pair factors gives an upper bound $C L^{1/3}s^{8\nu/3}$. We use $L$ here, without invoking finite propagation for band-limited operators. Compared with the lower bound in (1), its power of $t$ is
$$
 2\nu-5\lambda/3+(8\nu/3-2)\beta<0
$$
uniformly since $\beta>0.75$ and $\lambda\ge0.74-o(1)$. Subtracting proves (1).

## Consequence for a more localized decay test

A sufficient additional estimate for excluding a given slow envelope in this narrow range is an upper bound
$$
 t^{o(1)} L s^{2\nu}(s/t)^\theta
$$
on the left of (1) for the indicated **filtered** choices, only on scales (2)–(3). Here $0\le\theta<2(1-\nu)$. Comparing powers, the necessary inequality is
$$
 0\le \nu-\lambda_0/2-(1-\nu)\beta_*-\theta(1-\beta_*)/2,
 \qquad \beta_*=\frac{\delta+3-5\nu}{2\nu-1}.
$$
Indeed the expression before substitution decreases with both $\lambda$ and $\beta$, and $\beta\ge\beta_*-o(1)$. At the cubic threshold any fixed positive $\theta$ suffices. For $\nu=0.6575$, $\theta=1/4$ suffices since the right side is strictly negative. This is a conditional test. In particular the proof does not supply that quarter power, and no higher unconditional growth exponent is claimed.

The pinning also holds in exponent form if all one knows is $W(s)\le s^{\nu_c+o(1)}$, with no uniform constant at the cubic power. Apply the theorem for each fixed $\nu_j>\nu_c$ approaching $\nu_c$ from below $0.6575$. For each $j$ choose a sufficiently large threshold so all additive errors in (2)–(3) are smaller than $1/j$ and the absolute logarithms of the fixed positive constants in $L$ and (1) are at most $\log T/j$. Take increasing thresholds tending to infinity, and on the successive ranges of dyadic $T$ use the corresponding $\nu_j$. Then $L=T^{2-2\nu_c+o(1)}$ and (1) has right side $s^2(L/t^{\nu_c})^2 t^{-o(1)}$. Every accumulation point of the exponents must satisfy the critical equalities. Thus even saturation of the cubic exponent up to subpower factors requires the specific two-input resonance described above.
