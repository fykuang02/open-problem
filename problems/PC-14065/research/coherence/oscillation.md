# Cancellation between separated internal momenta in the instantaneous angular test

[Instantaneous reduction](../resonance/drift.md) · [Lag and cell estimates](cells/README.md) · [Short current and spin packets](../iteration/band/README.md) · [Checks](check.py)

We obtain a power saving for the part of the separated-momentum covariance that oscillates under changes of an internal momentum. The estimate uses short-time factorization at a **physical separation dual to the internal momentum**. It leaves a slowly varying component, for which we prove a necessary condition on contiguous runs of cells. All estimates below refer to the instantaneous test equivalent to the lag sum in the projected pairing. They do not upper-bound the total variation of all long-lag covariances.

## 1. A four-spin estimate with a modulated input

Use $H=\sum_i S_i\cdot S_{i+1}$, $S_i=\sigma_i/2$, exchange one, normalized product trace, $U_v$ the Heisenberg dynamics and Jordan products in spin cross products. Use $J_i=S_i\times S_{i+1}$ and $B_i(v)=\int_0^v U_s J_i\,ds$. Brackets $[\,]^L$ mean averaging over $L$ consecutive translates. Assume, as in a test for a slow envelope,
$$
 W(v)=\sup_{l\ge1}\sqrt l\,\|[B^z(v)]^l\|_2\le C v^\nu,
 \qquad 1/2<\nu\le2/3
$$
at dyadic times $v\ge1$. Subdivision extends this to all $v\ge1$. Fix a real, smooth, even spatial mask $\chi$ on $|q|\asymp1/r$, with uniform rescaled derivative bounds. Define the fields
$$
 M=r^{-1/2}\frac{\chi(q)}{e^{-iq}-1}S,\quad
 \dot M=r^{-1/2}\chi(q)J,\quad M_f=f(q)M,\quad
 G_f=\frac r2(\dot M_f\times M+\dot M\times M_f)^z.
$$
Here $q$ is the momentum of a **linear input**. The input $f$ may be complex, with sesquilinear covariance. Let $\Pi$ project onto any joint output set within $|\xi|\le4/t$ in temporal frequency. Set $A=r^{\nu-1}\sqrt{r/L}$. All large scales below are polynomial in $r$.

Suppose $\|f\|_\infty\le1$ is a trigonometric polynomial of polynomial degree with no spatial Fourier indices $|n|<D$. For fixed $\eta>0$ and
$$
 r^{1+\eta}\le D\le t,\qquad D^{2\nu}L\le r^3 ,
$$
we claim
$$
 \|\Pi[G_f]^L\|_2 \le C A(D/r)^{\nu-1}+O_P(r^{-P}) .               \tag{1}
$$
The error holds for every fixed $P$. The same bound holds for the Gaussian comparison obtained by giving the linear spins their original two-point functions and differentiating on the current leg. In particular the absolute variation of the connected **auto** spectrum on this set with box weight $\Phi_L/L$ is at most $C A^2(D/r)^{2\nu-2}$ up to negligible errors, where $\Phi_L=L^{-1}|\sum_{i=0}^{L-1}e^{iki}|^2$. This follows by bounding the two positive spectra separately.

### Why the short average sees only the paired covariance

Take $s=cD$ with a fixed sufficiently small $c>0$, and $\mathcal A_s=s^{-1}\int_0^s U_u\,du$. Its multiplier has modulus at least $1/2$ on the output set. In the squared norm of $[\mathcal A_sG_f]^L$ expand $f$ into spatial translations. Each of the two quadratic factors consists of one linear packet and one displaced by at least $D$. At every time in $[0,s]$, each packet can be localized to radius $D/20$ about its center with operator-norm error $O_P(r^{-P})$. Indeed its kernel before evolution has tails rapidly decreasing in $D/r$, and [finite propagation](../yangian/README.md) applies after truncating the initial kernel to radius $D/40$. Centered conditional expectations preserve rotation covariance. The sum of absolute Fourier coefficients of $f$ is polynomial by Parseval, so these errors remain negligible.

For any relative translation the four intervals have an intersection graph of maximum degree one. Two intervals from the same product are separated by at least $D$ between centers, and no interval can meet both in the other product. A singleton gives zero by centering. Otherwise the trace factors over the two disjoint pairs, in either operator order within each Jordan product. Two-factor traces are cyclic. Only these same pairings survive in the Gaussian model up to the localization error, since all covariances between disjoint truncated packets vanish. Equivalently, one can compare to Wick products of the original covariances after undoing the truncation in each two-factor trace. Thus
$$
 \|[\mathcal A_sG_f]^L\|_2^2
 =\|[\mathcal A_sG_f]^L\|_{2,\mathrm{pair}}^2+O_P(r^{-P}).       \tag{2}
$$
No factorization is used at times of order $t$.

### The Gaussian bound

Write $\Delta_v=U_v-1$. Uniformly for $f$ or $1$, by the width estimate and continuity,
$$
 \|\Delta_v M_f^a\|_2\lesssim v^\nu/r .
$$
For $f=1$ use summation by parts on the smooth mask against transfer sums bounded by $C\sqrt n\,v^\nu$ as in the [instantaneous proof](../resonance/drift.md). A bounded multiplier then contracts the second norm. For $v<1$ the stronger $O(v/r)$ follows by instantaneous current orthogonality. The spatial marginal density of $M_f^a$ is at most $Cr$ by Parseval and static spin independence.

Put $F_f(v)=((U_vM_f)\times M+(U_vM)\times M_f)^z/2$. In the Gaussian model $F_f(0)=0$ and the differenced first leg in $F_f(s)$ has second norm at most $Cs^\nu/r$. The other leg has spatial density bounded by $Cr$. Since the two axes in each product are independent, convolving these two spectra and integrating against the squared box multiplier of integral $1/L$ gives
$$
 \|[F_f(s)]^L\|_{2,\mathrm{pair}}\lesssim (s^\nu/r)\sqrt{r/L}.
$$
To pass to the time average of the derivative, the identity
$(1+U_w)F_f(w)-F_f(2w)$ is the symmetrized cross product of $U_w\Delta_w M_f$ and $\Delta_w M$ with the two choices of mask position. Its Gaussian second norm is $O(w^{2\nu}/r^2)$ by independence across axes. Subdivide $s$ repeatedly by two. At scale $w=s/2^j$ there are $s/(2w)$ translates, and the Riemann sums of the derivatives converge in second norm. Thus
$$
 \|[\mathcal A_sG_f]^L\|_{2,\mathrm{pair}}
 \lesssim s^{\nu-1}\sqrt{r/L}+
       \sum_{j\ge1}(s/2^j)^{2\nu-1}/r
 \lesssim s^{\nu-1}\sqrt{r/L}.
$$
The final step uses $s^{2\nu}L\le r^3$. With (2) and the multiplier lower bound this proves (1).

## 2. A signed estimate on separated cells

Let $d=r^{1+\beta}$, $N=d/r$, $\beta>0$ fixed, $d\le t$, $d^{2\nu}L\le r^3$, and suppose $|k|\le\kappa$ on the output with $\kappa d=o(1)$. Take the smooth cells of the [cell calculation](cells/README.md), using translates of one fixed compactly supported partition bump at spacing $1/d$ on the positive and reflected negative annuli. Put
$$
 H_j=\Pi[G_{p_j}]^L,\qquad
 C_{jb}=(H_j,H_b)-(H_j,H_b)_{\rm pair} .
$$
The latter notation uses the corresponding projected fields in the Gaussian space. In particular $C_{jb}$ is the signed integral of a connected four-spin cross spectrum with output weight $\Phi_L/L$. It includes the differentiated spins. By output matching $H_j=r\Pi[F'_j(0)]^L$ in the cell notation. Fixed neighboring indices may be added with zero fields.

For arbitrary finite weights $|a_j|,|b_j|\le1$ supported on the cells and their immediate neighbors, and $B\ge0$, we obtain
$$
 \left|\sum_{|j-l|>B}\overline{(a_j-a_{j-1})}\, b_l C_{jl}\right|
 \le A^2 r^{o(1)}
 \left[N^{-(1-\nu)}+(1+B)N^{-2(1-\nu)}\right].                 \tag{3}
$$
Thus even with a growing near region removed, there is a power saving for the differenced part. For example, alternating signs on one input index, with arbitrary bounded weights on the other, are included by extending the alternating sequence beyond the active indices and rescaling. The signed estimate permits large positive undifferenced contributions.

### Proof

We first give the underlying norm estimates in either Hilbert space,
$$
 \left\|\sum a_j H_j\right\|\le A r^{o(1)},\qquad
 \left\|\sum (a_j-a_{j-1})H_j\right\|\le A N^{-(1-\nu)} r^{o(1)},\qquad
 \sum\|H_j\|^2\le A^2 N^{-2(1-\nu)}r^{o(1)} .                  \tag{4}
$$
Only the prescribed annuli matter. For $f=\sum a_j p_j$, one can first handle the two signs of $q$ separately by taking translates of the bump on each half, then summing. The multiplier is uniformly bounded. The differenced combination on each half is exactly a translate difference by $\pm1/d$ of the corresponding $f$.

Use a smooth dyadic Fourier partition on the momentum torus in the index $n$ dual to $q$. Take a low pass through $D_0=r^{1+\eta}$, bands at $D$ between $D_0$ and $d$, and a final high pass starting at a fixed multiple of $d$. Here $0<\eta<\beta$ is arbitrarily small. The multipliers can be chosen with the lower edge $D\le d$ in each high band, with support between $D$ and $4D$ except for the final high pass. All projections are bounded in supremum norm by uniform kernel first norms. The Fourier tail above $d r$ is negligible to all powers by integrating the smooth bumps by parts. Apply (1) to the high bands. On a band of scale $D\le d$, the translate difference costs an additional factor $C D/d$ by the derivative bound for a trigonometric polynomial. On the final high pass use the bound two.

For any multiplier $g$ of degree $O(D_0)$ the low-pass estimate is $C A r^{\eta/2}\sqrt{\log r}\,\|g\|_\infty$. Normalize its supremum to one. For the spin model average first through time $r$. The identity
$$
 \mathcal A_r G_g = F_g(r)
   +\frac12\int_0^r
       \big[(U_v\dot M_g)\times\Delta_v M+
                 (U_v\dot M)\times\Delta_v M_g\big]^z\,dv
$$
gives a local second norm $O(r^{\nu-1}\sqrt{\log r})$. In fact undifferenced $M_g,r\dot M_g$ have subgaussian moments uniformly by the bounded coefficient square sum, splitting currents into even and odd bonds. Clip at a large multiple of $\sqrt{\log r}$ and use the increment bound on the other factor. The tails cost arbitrarily small inverse powers by tracial Hölder. For complex weights take real and imaginary coefficient parts separately. Localizing to radius $O(D_0)$ costs negligible powers as in (2). Disjoint translates give the further factor $O(\sqrt{D_0/L})$. The output projection is controlled by this short average as before. The Gaussian estimate already follows from the preceding section with $s$ of order $r$.

Summing the bounds with the gain $D/d$ for the difference gives the first two estimates of (4), since $(D/d)(D/r)^{\nu-1}\le N^{\nu-1}$. The low-pass exponents have at most an $O(\eta)$ loss. Take $\eta$ arbitrarily small.

For the last estimate use independent random signs $a_j$, so the expected squared norm is the sum of squared norms. On a smooth band at $D\le d$, including the low pass at $D_0$, the root mean square of the supremum norm of the randomized multiplier is $O(\sqrt{(D/d)\log r})$. Indeed at a fixed momentum the individual convolved bumps have sum of squares at most $CD/d$. Their maximum absolute size is $O(D/d)$ by the kernel supremum and their absolute sum is bounded by bounded overlap and the kernel first norm. The exponential moment bound for independent signs and a union bound over a grid of $O(D)$ points suffice, since the derivative bound of a degree-$O(D)$ polynomial controls the supremum by twice its value in modulus at a suitable grid point. On the final high pass use the deterministic uniform bound. Sum in root mean square, using $(D/d)^{1/2}(D/r)^{\nu-1}\le N^{\nu-1}$ since $\nu>1/2$. This proves (4). All subpower losses mean a bound for each arbitrarily small fixed positive exponent, with scale-independent constants for that exponent.

For the unrestricted sum in (3) apply Cauchy–Schwarz to the first two estimates of (4), separately in the two models. For the removed pairs, each fixed index difference costs at most a constant times the sum of squared norms by Cauchy–Schwarz. This proves (3).

## 3. Consecutive cells under saturation

Now suppose $W(v)\le v^{h+o(1)}$ at dyadic times with $h=0.657113111778886\ldots$ the cubic threshold. Use the critical witnesses of the [lag proof](../resonance/drift.md) and let $z=1/h$, $\ell=2z+2h-3$. Thus $L=r^{\ell+o(1)}$, $t=r^{1/\delta+o(1)}$ with $\delta=(6-9h)/(h-1/2)$. Choose
$$
 d=r^{1.15},\quad N=d/r,\quad K=\lfloor N^{1/3}\rfloor .
$$
Here $2h(1.15)+\ell<3$, $1.15<\ell$ and $2h-1<1/3<1-h$. All estimates apply with fixed $\nu>h$ sufficiently close to $h$, then by taking $\nu$ down to $h$. The output momentum tolerance can be chosen with $\kappa d=o(1)$.

Let $Z$ be the bounded-second-norm signed probe and $D_j=(Z,[F'_j(0)]^L)$ the real cell slopes of the [cell proof](cells/README.md). Since $A/r=r^{-z+o(1)}$ at the threshold, duality with arbitrary signs in (4) gives
$$
 \sum |D_j|\le r^{-z+o(1)},\qquad
 \sum |D_{j+1}-D_j|\le r^{-z+o(1)}N^{-(1-h)} .                \tag{5}
$$
The aggregate signed slope is at least $r^{-z-o(1)}$. In addition, (4) of the cell proof, applied with its upper lag $V=r^{z-o(1)}$, gives a decomposition $D_j=u_j+e_j$ with
$$
 |u_j|\le r^{-z+o(1)}/N,\qquad
 \sum |e_j|=o\left(\sum D_j\right).
$$
Indeed take $u_j=(Z,[F_j(V)]^L)/V$. This last step prevents a small number of large spikes from accounting for the signed slope.

Partition the $O(N)$ consecutive indices into disjoint groups of length $K$, padding with zeros if necessary. Replacing each $D_j$ by its group minimum costs at most $K\sum|D_{j+1}-D_j|$ in total. This is power-small compared to the signed sum. Consequently at least $(N/K)r^{-o(1)}$ of these groups have
$$
 D_j\ge r^{-z-o(1)}/N\qquad\text{for every cell in the group}. \tag{6}
$$
In detail, discard groups with minimum less than the signed sum divided by twice the padded index count. The positive sum over the remaining groups is still a fixed fraction of the original signed sum, so the decomposition into $u_j+e_j$ gives the count. This conclusion concerns contiguous groups prior to thinning or any cellwise discard.

### A separated covariance necessary within those runs

At lag $d$, put $Y_j=\Pi[F_j(d)]^L$, and write $C_{jl}(d)$ for the real part of their connected covariance. For at least $(N/K)r^{-o(1)}$ disjoint consecutive groups $I$ of size $K$ from (6), we have
$$
 \sum_{\substack{j,l\in I\\ |j-l|>N^{1/100}}} C_{jl}(d)
 \ \ge\ r^{-o(1)}\left(\frac{K d}{N r^z}\right)^2 .           \tag{7}
$$
These cells need not have been selected in advance in the lag argument.

To see this, the errors $\sum_j |(Z,Y_j)/d-D_j|$ are power-smaller than $r^{-z}$ by (4) of the cell proof at upper lag $d$. Discard every group containing even one error larger than half the guaranteed minimum in (6). The sum of errors relative to $r^{-z}$ is at most $r^{-(z-1.15)(2h-1)+o(1)}+r^{1.15h-1-1/\delta+z+o(1)}$. Both exponents are below $-0.05$, and $K\le r^{0.05}$. Thus only a power-small fraction of the groups is lost. Every cell left in these groups has positive response at lag $d$. The remaining groups have squared norm of the sum at least the right side of (7) up to constants by testing against $Z$.

Next, before the individual Markov discard in the cell proof, its increment and localization estimates imply
$$
 \sum_j\|Y_j\|_2^2
 \le r^{o(1)}\frac{d}{LN}\frac{d^{2h}}{r^2}
 =r^{o(1)}\frac1N\left(\frac{d}{r^z}\right)^2 N^{2h-1}.
$$
In fact the undifferenced second spin can be clipped at $C\sqrt{(\log r)/N}$, the sum of squared increments is bounded by (3) of that proof, and localization gives $d r^{o(1)}/L$. Retain at least half the remaining groups whose sums of squared norms are at most $r^{o(1)}K/N$ times the displayed upper bound, using their count. For each retained group the discarded pairs cost at most $C N^{1/100}$ times its sum of squared norms, which is negligible since $1/100+2h-1<1/3$. All other pairs have disjoint momentum supports even up to reversal, so their Gaussian contribution vanishes. This proves (7).

The estimate (3) controls signed differences of weights at one instant. The lower bound (7) instead requires coherence of **undifferenced** weights at a common lag inside many contiguous groups. The two can coexist. No decay of the latter beyond (7) has been proved here. In particular the argument leaves open both exclusion of the threshold and a lower bound of $2/3$.
