# Another necessary single-scale correlation, with a slower spin input

[Angular two-input proof](../../deeper/charge/README.md) · [Width estimate](../../deeper/multiscale/README.md) · [Original frequency test](../../advance/band.md) · [Static pair proof](static.md) · [Checks](check.py)

Use the XXX notation of these links. The ordered charge admits two complementary tests. The angular test uses a product of two transfers after summation in time. Here we smooth the charge *before* moving its spins and use a product of a transfer and a spin at a single time scale. The two tests have the same external witness. The second test forces a different internal resonance, in which every spin frequency comparable with or faster than the output can be discarded from the **clipped pairing**. No conjectured temporal regularity is used in doing so.

## 1. Statement

Let $\nu_c=0.657113111778886\ldots$ be the cubic threshold and assume
$$
 W(s)=\sup_{m\ge1}\sqrt m\,\|[B^z(s)]^m\|_2\le Cs^\nu
 \quad\text{for dyadic }s\ge1,\qquad \nu_c\le\nu\le0.6595 .
$$
Here $B_i(t)=\int_0^t U_w(S_i\times S_{i+1})\,dw$, $S_i=\sigma_i/2$ and $U_t$ is Heisenberg evolution for exchange one. Cross products use Jordan multiplication. Put
$$
 \sigma=2-2\nu,\quad \lambda_0=6-8\nu,\quad
 f=\frac{4(1-\nu)^2}{1+3\nu-2\nu^2},\quad
 \lambda_+=\frac{2\nu-1+f}{1/2+f}.
$$
For every sufficiently large dyadic horizon $T$ take $L=\lfloor c_0 T^\sigma\rfloor$ with a sufficiently small constant. Fix $0<\epsilon<1/400$. There is a dyadic $t<T$ with
$$
 \lambda=\log_t L\in[\lambda_0-o(1),\lambda_++o(1)],
 \qquad a=\max(0,(\lambda-\lambda_0)/4).
$$
For this $t$ there are two filtered fields $Y_i,Z_i$, produced from $B_i(t)$ and $S_i$ respectively by bounded joint spectral multipliers specified below. They have momentum lengths $r_1,r_2$ with $|q_j|\asymp1/r_j$ and
$$
 r_1\asymp r_2,\qquad
 \sigma-o(1)\le\log_t r_1\le\sigma+3a+o(1).
$$
Their time frequencies obey
$$
 \frac1{16t}\le|\omega_Y|\le\frac8t,\qquad
 |\omega_Z|\le t^{-(\sigma-3a)/\nu+o(1)} .                       \tag{1}
$$
The exponent $(\sigma-3a)/\nu$ exceeds $1.004$ throughout the indicated range for large $T$. The output has band
$$
 \mathcal B=\{L^{-1-\epsilon}\le|k|\le L^{-1+\epsilon},\
                           1/8\le t|\xi|\le4\}.
$$
On this band the input momenta are nearly opposite and the transfer carries essentially all of the output frequency. For $D_i=(Y_i\times Z_i)^z$ its connected spectrum satisfies
$$
 \int_{\mathcal B} d\Sigma_D^{\rm conn}(k,\xi)
 \ \ge\ \frac{t^{2-2\nu-o(1)}}L.                               \tag{2}
$$
This uses the **unweighted** single-position spectral measure. Internal disconnected pairings vanish by rotation symmetry, and the other pairings are subtracted in the same tracial convention as in the [Gaussian comparison](../../advance/band.md).

At $\nu=\nu_c$ we obtain $|q_j|=t^{-0.68577377\ldots+o(1)}$ in the sense of exponents and $|\omega_Z|\le t^{-1.04361602\ldots+o(1)}$. For comparison, the [angular witness](../../deeper/charge/README.md) requires momentum exponent $0.54726173\ldots$ and frequency exponent $0.83282729\ldots$ on both legs there. These are distinct products. Suppression of the fast spin in the new pairing does not imply suppression of the original angular spectrum.

## 2. A smoothing scale just below the strip threshold

Write $\Delta_t=U_t-1$. Use the ordered charge $Q$ averaged over independent endpoints $-L+1\le b\le0$, $L\le d\le 2L-1$, with intervals $I=(b,d]$. We use the [output probe before angular expansion](../../deeper/charge/README.md). For some $t$ as above there is a bounded test $X$ supported in $\mathcal B$ such that, for any sufficiently small fixed $\eta>0$,
$$
 \|X\|_2\le C,\quad \|X\|_\infty\lesssim t^{a+3\eta},\quad
 |(X,\Delta_t Q^z)|\ge c\sqrt L\, t^{1-\nu}/\log T .            \tag{3}
$$
Here and below fixed logarithmic factors may be absorbed in $t^{o(1)}$. We detail the applicable parameter range. The frequency probe in the [band argument](../../advance/band.md) through its equation (4) only needs $W$. Its untruncated estimate gives $\lambda\ge\lambda_0-o(1)$ and the elementary upper bound $\lambda\le\nu/(3/2-\nu)+o(1)<1$. The [summed angular estimate, (7)–(8)](../../deeper/multiscale/README.md) then gives the stated $\lambda_+$. The proof of clipping in the angular two-input note still applies here. With the smoothing length $\lceil \sqrt L\, t^{2\nu-1+\eta}\rceil$ its two discarded terms have powers at most $-\eta$ and $(\lambda-\lambda_0)/4+\eta/2-(a+3\eta)(1-2/p)$, both negative for sufficiently large fixed even $p$. The smoothing length fits since $\lambda_0>4\nu-2$. Thus (3) precedes all restrictions from the expansion of angular products. If both arguments are used, the same narrower initial spatial band and the same $t$ work.

Use a **new** spatial length $v=\lfloor t^{\sigma-\eta}\rfloor$. Use bars for the convolution with nonnegative normalized samples of a fixed smooth bump inside $(0,1)$ at mesh $1/v$. Replace both spins in $Q$ by barred spins to give $Q_v$. The difference at a common time is supported in strips of $O(Lv)$ pairs with bounded coefficients along the diagonal and ends. Orthogonality of Pauli words gives
$$
 \|\Delta_t (Q-Q_v)\|_2\lesssim\sqrt{Lv}
 \lesssim \sqrt L\, t^{1-\nu-\eta/2}.
$$
By summation by parts and the box bound,
$$
 \|\bar B_i(t)\|_2\lesssim t^\nu/\sqrt v,\qquad
 \|\Delta_t\bar S_i\|_2=\|\bar B_{i-1}(t)-\bar B_i(t)\|_2
       \lesssim t^\nu/v^{3/2}.                                 \tag{4}
$$
For the second estimate the first differences of the averaging weights have total variation $O(v^{-2})$, and the partial transfer sums have second norm $O(\sqrt v\,t^\nu)$. The bounds extend to real times above one by binary subdivision, with a unit-time remainder using instantaneous orthogonality of currents.

For one interval the exact increment of the smoothed charge is
$$
 \sum_{i\in I}(\bar B_b-\bar B_{i-1})\times U_t\bar S_i
       +\sum_{i\in I}\bar S_i\times(\bar B_i-\bar B_d).
$$
The terms with $\bar B_b,\bar B_d$ cost at most $C t^{a+3\eta}\sqrt{L/v}\,t^\nu$ against $X$, by tracial Hölder and $\|\sum_{i\in I}\bar S_i\|_2\lesssim\sqrt L$. Relative to the scale in (3), the power is $3\nu-2+a+7\eta/2<0$. This also follows from the stronger margin below.

## 3. The fast spin estimate in the clipped pairing

Let $\psi$ be a fixed real even smooth cutoff, one on $[-1/2,1/2]$ and zero outside $[-1,1]$. Define $Z^0_i=\psi(H\mathcal L)\bar S_i$, where $U_w=e^{iw\mathcal L}$ and $H\ge1$. The Fourier kernel has integral one. Integrating $\Delta_w\bar S_i$ against it and using (4) yields
$$
 \|\bar S_i-Z_i^0\|_2\lesssim H^\nu/v^{3/2}.
$$
Thus removing the high-frequency part from either spin, at time zero or after $U_t$, costs at most
$$
 C t^{a+3\eta} L\, t^\nu H^\nu/v^2                              \tag{5}
$$
in the pairing, with a similar bound with $H=t$ to replace $U_t\bar S_i$ by $\bar S_i$. This is an estimate on the signed linear test, prior to taking a spectral norm. Dividing (5) by $\sqrt L\, t^{1-\nu}$ gives at most
$$
 C t^{3a+5\eta-\sigma} H^\nu .
$$
In particular the choice $H=t$ saves a positive power approaching $\sigma-\nu-3a$. In the stated range $\sigma-\nu-3a>0.003$ eventually. To retain a narrower temporal band take
$$
 H=t^{(\sigma-3a-7\eta)/\nu}\gg t .
$$
The relative cost is now at most $Ct^{-2\eta}$. Also, replacing $\bar B_{i-1}$ by $\bar B_i$ costs at most $C t^{a+3\eta}L t^\nu/v^2$ by (4). Up to sign and a factor two the surviving sum is the average over intervals of
$$
 \sum_{i\in I}(\bar B_i(t)\times Z^0_i)^z .
$$
All elementary margins used here follow from $\lambda_+-\lambda_0=4(10\nu^3-29\nu^2+33\nu-12)/(6\nu^2-13\nu+9)$, increasing on this interval by positivity and increase of the numerator and positivity and decrease of the denominator. [The rational checks](check.py) include the worst endpoint.

Replace $\bar B_i(t)$ by $Y^0_i$ obtained by applying a smooth temporal multiplier equal to one for $1/10\le t|\omega|\le5$ and zero outside $1/16\le t|\omega|\le8$. This leaves the pairing unchanged by support addition, since the other time frequency is $o(1/t)$. To justify support addition with the original unbounded time spectrum, approximate the transfer in second norm by a smooth compact frequency cutoff tending to one. The error in the product tends to zero in first norm, sufficient against the bounded $X$. Compact frequency products satisfy the support rule by convolving the independent time translates of the two inputs and restricting to equal translates, as in the two-input proof. The same applies to space on the torus.

## 4. Resolving both momenta

Apply the smooth dyadic momentum partition of the [two-input proof](../../deeper/charge/README.md) to $Y^0,Z^0$, taking the final low pass at length $t^4$. Let $r$ denote an input length. The resulting components obey
$$
 \|Y^{(r)}\|_2\lesssim_N\frac{t^\nu}{\sqrt r}\min(1,(r/v)^N),
 \qquad
 \|Z^{(r)}\|_2\lesssim_N\frac1{\sqrt r}\min(1,(r/v)^N)            \tag{6}
$$
for each fixed integer $N$. Without the last factor these follow from the box estimate by summation by parts for the transfer and Parseval for the spin. For $r<v$ write the averaging multiplier as its $N$th spatial difference divided by $(1-e^{iq})^N$ with a consistent shift convention. The differenced kernel has first norm $O_N(v^{-N})$. The band cutoff divided by $(1-e^{iq})^N$ and then by $r^N$ has uniformly bounded smooth derivatives in the rescaled variable $rq$. Its kernel satisfies the same summation-by-parts estimate. This proves (6), including the torus complement at $r=1$.

Of the $O((\log t)^2)$ pairs one must retain at least $c\sqrt L\,t^{1-\nu}/(\log T)^3$ in absolute pairing. Using (6) and $|I|\le3L$, any $r_j\le t^{\sigma-2\eta}$ is excluded by taking $N$ sufficiently large at fixed $\eta$. If one $r_j\ge t^{\sigma+3a+6\eta}$ then both are at least a constant times this value, by output momentum matching and
$$
 \lambda(1-\epsilon)>\sigma+3a+6\eta .
$$
Indeed $\lambda-\sigma-3a\ge 4-6\nu-o(1)$. The relative pairing bound from (6) is then at most $Ct^{3a+3\eta} t^\sigma/t^{\sigma+3a+6\eta}=Ct^{-3\eta}$, again impossible. Thus both lengths lie in the indicated range, are comparable by matching, and are ordinary bands. Taking $\eta$ to zero sufficiently slowly with $T$ proves the stated exponents. Explicitly, choose any sequence of sufficiently small positive $\eta$ decreasing to zero, and increase the threshold in $T$ for each choice until the discarded parts are negligible relative to the displayed logarithmic lower bound. The number of filters is independent of these thresholds up to an absolute constant.

## 5. Connected weight and a test for further progress

Write $D_i=(Y_i\times Z_i)^z$ for the surviving pair. Since each translate has the same second norm after projection onto $\mathcal B$, (3) with the preceding reductions implies
$$
 \int_{\mathcal B} d\Sigma_D\ \ge\ c\,t^{2-2\nu}/(L(\log T)^6).
$$
For the Gaussian pair measure one can keep all time frequencies. Its spatial density is bounded by $C t^{2\nu}/v$. Indeed the spin spectral density is bounded by a constant by the static product trace and bounded filters. The integral of the transfer density is at most $Ct^{2\nu}/v$ by (4). The two direct covariances give a convolution controlled by these bounds. Each mixed spectral density has squared norm at most the same bound, by the pointwise covariance matrix inequality. Cauchy–Schwarz handles the other convolution. The pair contribution on $\mathcal B$ thus costs at most $C L^{-1+\epsilon} t^{2\nu}/v$, negligible since $4-6\nu-\lambda\epsilon-\eta>0$. Subtraction proves (2).

The elementary full second moment of $D$ is at most $C_{\log} t^{2\nu}/v^2$. To verify this, the spin input has $p$-norm $O(\sqrt{p/v})$ for $p\ge2$ by the static spin distribution and uniformly bounded convolution kernels in space and time. Clip it at $C\sqrt{\log t/v}$ and use the transfer second norm, bounding the negligible tail by the $O(t)$ operator norm of the transfer. In particular an additional estimate on just the indicated single-scale products of the form
$$
 \int_{\mathcal B} d\Sigma_D^{\rm conn}
 \ \le\ t^{2\nu-2\sigma+o(1)}(v/t)^\theta                       \tag{7}
$$
would force $\theta(1-\sigma)\le\lambda_+-\lambda_0$ by (2). Any fixed positive power in (7) would exclude the critical slow envelope. A power of $2/25$ at $\nu=0.6595$ would exclude that envelope too. At exact upper exponent $\nu_c$ one may apply the result successively for fixed $\nu>\nu_c$ tending to $\nu_c$ and choose increasing thresholds as above. This forces the indicated resonances with subpower errors even without a uniform constant at the critical power.

The fast-spin saving in (5) does not prove (7). The outstanding correlation for this test involves a single band of transfer and a much slower spin. It remains possible for these two legs to be coherent in the clipped pairing.
