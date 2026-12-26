# PC-15249 · Removing the variance-resolvent hypothesis for the shortest-distance ring

**One side of the scale law.** For the exact complex Gaussian model with $1<\alpha<2$, $W\ge N^\epsilon$ and $W^{\alpha/(\alpha-1)}=o(N)$, for every fixed $\delta>0$ the half-mass radius of **every** eigenvector in a fixed compact bulk interval is at least $W^{\alpha/(\alpha-1)-\delta}$ with overwhelming probability. I prove the deterministic input needed to apply [Fan, Yang and Yin, Assumption 1 and Theorem 2.6](https://arxiv.org/pdf/2604.12248). The probabilistic theorem is theirs. The requested upper tail in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015249/) is still open here.

Two details prevent a direct substitution into their Example 2.5. The ring uses the shortest distance rather than an image sum, and the cusp of $(1+|x|)^{-1-\alpha}$ gives Fourier decay of order two, outside the faster decay in (2.20). In particular one cannot treat the missing images as a uniformly small relative perturbation of the zero-mode denominator at every spectral scale.

## 1. Targets

For a stochastic convolution $S$ on the ring put $F_z(S)=S(I-zS)^{-1}$ and $R_z(S)=I+z F_z(S)$. Denote distance to zero by $r$. For $0\le t\le1-1/N$ set $\eta=1-t$, $\ell=\min(N,W\eta^{-1/\alpha})$ and
$$
 B(r)=\frac{(1+r/\ell)^{-1-\alpha}}{\eta\ell},\qquad
 D(r)=(W+r)^{\alpha-2}(\ell+r)^{1-\alpha}.
$$
I verify, with constants allowed to depend on $\alpha$ and $c_0>0$,
$$
 \begin{aligned}
 |F_t(S)(r)|&\lesssim B(r),\\
 |F_{t\xi}(S)(r)|&\lesssim W^{-1}(1+r/W)^{-1-\alpha}
       &&(|\xi|=1,\ |1-\xi|\ge c_0),\\
 |\nabla F_t(S)(r)|&\lesssim \log(2W)\,D(r)B(r)&&(\ell<N),\\
 |F_t(S)(r)-1/(N\eta)|&\lesssim N^{\alpha-1}/W^\alpha&&(\ell=N).
 \end{aligned}                                                     \tag{1}
$$
Here $\nabla$ is a unit lattice difference. For $\ell<N$, $DB=W^{-\alpha}(r+W)^{\alpha-2}(1+r/\ell)^{-2\alpha}$. For the two-radius difference in (2.15) of the cited paper let $r\le s$. If $s\le 2(r+W)$, telescope the radial difference, using $D(r)\lesssim D(s)$, monotonicity of the envelopes and $s-r\le |y-z|_N$. Otherwise $s-r\gtrsim s$ and $sD(s)$ can be small for $s<\ell$. In that case sum the gradient using
$\sum_{j=0}^s(W+j)^{\alpha-2}\lesssim (W+s)^{\alpha-1}$, which costs at most $CsD(s)B(r)\log(2W)$. For $s\ge\ell$ use the first bound since $sD(s)\gtrsim1$. These estimates give the required factor $(W+|y-z|_N)D(s)B(r)$ up to a logarithm.

## 2. The infinite walk

Let $a(j)=c_W(1+|j|/W)^{-1-\alpha}$ on the integers with total mass one, $c_W\asymp W^{-1}$. Denote its symbol by $a^\wedge(k)$ on $[-\pi,\pi]$. With $q=|k|$,
$$
 \begin{aligned}
 0\le a^\wedge\le1,\quad 1-a^\wedge&\asymp\min((Wq)^\alpha,1),\\
 |\partial^j a^\wedge(k)|&\lesssim_j W^\alpha q^{\alpha-j}
             &&(0<q\le1/W,\ 1\le j\le5),\\
 |\partial^j a^\wedge(k)|&\lesssim_j (Wq)^{-2}q^{-j}
             &&(q\ge1/W,\ 0\le j\le5).
 \end{aligned}                                                       \tag{2}
$$
To verify this use the gamma integral for $(1+|j|/W)^{-1-\alpha}$. After normalization the symbol is a probability mixture of
$$
 h_v(k)=\frac{\cosh(v/W)-1}{\cosh(v/W)-\cos k},\qquad
 d\pi_W(v)=\frac{c_W}{\Gamma(1+\alpha)}v^\alpha e^{-v}\coth(v/(2W))\,dv .
$$
This follows by summing the geometric Fourier series. The density is comparable to $v^{\alpha-1}$ on $(0,1)$ and bounded above by $C(v^{\alpha-1}+v^\alpha)e^{-v}$ everywhere. With $a_v=\cosh(v/W)-1$ the denominator is comparable to $a_v+q^2$. Its positive-order derivatives of order $l$ are bounded by $C_l q^{2-l}$ away from zero. Differentiating the reciprocal gives for $j\ge1$
$$
 |\partial^j h_v|\le C_j q^{-j}\frac{a_v q^2}{(a_v+q^2)^2}.
$$
This is bounded by $C_j q^{-j}(1-h_v)$ and also by $C_j q^{-j}h_v$. Integrate $1-h_v$ splitting at $v=Wq$ using $a_v\ge(v/W)^2/2$ for the upper bound and integrating $0<v<\min(Wq,1)$ for the lower. For high frequencies use $\int a_v\,d\pi_W(v)\lesssim W^{-2}$ for $W\ge2$. This proves (2), including differentiability off zero by domination.

For real $z=t$ let $l=W\eta^{-1/\alpha}$ without capping. For complex $z=t\xi$ as in (1), use $\eta=1,l=W$ in this paragraph only. The same complex bounds hold for $z=t\xi/(1-e)$ with $e=o(1)$ since the phase is separated and the symbol lies in $[0,1]$. For the inverse Fourier coefficients $f_z$ of $a^\wedge/(1-za^\wedge)$ we claim
$$
 |f_z(j)|\lesssim(\eta l)^{-1}(1+|j|/l)^{-1-\alpha},\qquad
 |\nabla f_z(j)|\lesssim\frac{\log(2W)}{W^\alpha}
 (W+|j|)^{\alpha-2}(1+|j|/l)^{-2\alpha}.                            \tag{3}
$$

Here are details of the Fourier estimates. On a smooth dyadic annulus $q\asymp h$ the symbol and its first five derivatives, after multiplying derivatives of order $k$ by $h^k$, are bounded by
$$
 M(h)=
 \begin{cases}
 \eta^{-1}&h\le l^{-1},\\
 (Wh)^{-\alpha}&l^{-1}<h\le W^{-1},\\
 (Wh)^{-2}&h>W^{-1}.
 \end{cases}
$$
This follows by the chain rule and (2) since the denominator has size comparable to $\eta+\min((Wh)^\alpha,1)$. A smooth partition made by differencing rescaled cutoffs, periodic at the last annulus, and five integrations by parts bound the coefficient contribution by $ChM(h)(1+h|j|)^{-5}$. A unit difference costs an extra factor $Ch$ by its Fourier multiplier.

For $|j|\le l$ the sum of the undifferenced bounds is $O(1/(\eta l))$ since $\alpha>1$. For the difference the low annuli cost $O(1/(\eta l^2))$. The middle ones cost at most $CW^{-\alpha}(W+|j|)^{\alpha-2}$ by splitting at $1/|j|$. High annuli cost at most $CW^{-2}\log(2W)(1+|j|/W)^{-5}$. For $|j|>l$, first subtract the value at zero times a smooth cutoff equal to one up to $1/l$ and zero past $2/l$. Its coefficients, with $b=0,1$ differences, are $O((\eta l^{1+b})^{-1}(1+|j|/l)^{-5})$. On the low annuli the remaining symbol obeys the improved bound $W^\alpha h^\alpha/\eta^2$ with the same scaled derivatives. Summing gives $O(W^\alpha\eta^{-2}|j|^{-1-\alpha-b})$. The higher annuli and the transition annulus satisfy this bound by the five integrations, as $5>2+\alpha$. This proves (3).

## 3. Shortest distance versus image sum

Let $A$ be the periodization of $a$. Choose one shortest representative per residue. The omitted images form $U=A-a_{\rm short}$ of mass $e$ with
$$
 e\asymp (W/N)^\alpha=:b,\qquad
 \|U\|_\infty\lesssim b/N,\qquad
 \|\nabla U\|_\infty\lesssim b/N^2 .
$$
For the last two bounds sum the function and its first derivative on the noncentral images of the real interval $[-N/2,N/2]$. The omitted sum is even and has equal endpoint values, so the antipodal seam costs no jump. The required matrix is $S=(A-U)/(1-e)$.

First consider real $z=t$ with $\eta\ge C b$ for a sufficiently large fixed $C$. Put $A'=A/(1-e)$ and $t'=t/(1-e)$. Then $1-t'\asymp\eta$, and $F_t(A')=F_{t'}(A)/(1-e)$. Periodizing (3) therefore gives the first and third bounds for $A'$: the images are summable and $l'\asymp\ell\le N$ up to constants. The exact difference is
$$
 F_t(S)-F_t(A')=-R_t(S)\,\frac{U}{1-e}\,R_t(A').
$$
The two convolution row norms in absolute sum are $O(\eta^{-1})$ by positivity and geometric summation. Moving a difference onto $U$ bounds the errors in value and gradient by $Cb/(N\eta^2)$ and $Cb/(N^2\eta^2)$ respectively. These fit even the envelopes at $r=N/2$. For the separated complex phase, periodization gives a bounded absolute row sum for $R_{t\xi}(A')$ by (3). The perturbation has row sum $O(b)$, so a Neumann series gives the same for $R_{t\xi}(S)$. The $O(b/N)$ value error fits the complex envelope everywhere.

It remains to take real $\eta<C b$. For nonzero ring frequencies $q=2\pi |k|_N/N$,
$$
 1-\widehat S(q)\gtrsim\min((Wq)^\alpha,1),\qquad
 |\widehat S(q)|\lesssim \min(1,(Wq)^{-2}).
$$
For $q\le 1/W$ sum the positive $1-\cos(qj)$ contributions with $1/(2q)\le j\le 1/q$, within the shortest interval. For larger $q$ use (2) and the $O(b)$ row perturbation. The high-frequency decay also follows from (2) and $\|\nabla^2 U\|_1\lesssim b/N^2$: sum second derivatives of the tails except at the seam where the first derivative jump is $O(b/N^2)$. Fourier multiplication by $|1-e^{iq}|^2$ proves the claim. Thus after removing the constant, absolute summation gives
$$
 \frac1N\sum_{q\ne0}\frac{|\widehat S(q)|}{|1-t\widehat S(q)|}
 \lesssim N^{\alpha-1}/W^\alpha+1/W.
$$
This proves the last bound of (1) and the first after restoring the constant, since $\ell\asymp N$.

For the outstanding gradient when $\ell<N$, compare with $A$ at the **same** $t$. The zero modes cancel. For low frequencies the difference of the two resolvent symbols is bounded by $Cb/(Wq)^{2\alpha}$ and for high frequencies by $Cb/(Wq)^2$ using $S-A=(eA-U)/(1-e)$. With the extra factor $q$ from a difference the inverse transform costs at most
$$
 C\left(\frac{bN^{2\alpha-2}}{W^{2\alpha}}\sum_{j\ge1} j^{1-2\alpha}
      +\frac b{W^2}\log(2W)\right)
 \lesssim N^{\alpha-2}W^{-\alpha}\log(2W).
$$
This fits the smallest gradient envelope in this regime: for $\eta\asymp b$, $\ell\asymp N$ and $r\le N/2$, we have $D(r)\gtrsim N^{-1}$ and $B(r)\gtrsim N^{\alpha-1}W^{-\alpha}$. For $A$ itself periodize (3) at $\ell\asymp N$. This completes (1).

## 4. Consequence

Theorem 2.6 of the cited preprint now applies directly. Its scale is $\eta_* = W^{-\alpha/(\alpha-1)}+N^{-1}$. With overwhelming probability the maximum squared amplitude in the bulk is at most $N^\tau\eta_*$ for each fixed $\tau>0$. An interval of radius $R$ contains at most $2R+1$ sites. Taking $\tau$ sufficiently small compared with $\epsilon\delta$ gives the claimed lower bound simultaneously for all the bulk states. This is meaningful even in the specified localized regime. The proof does not give confinement above that length.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Finite checks](check.py) test the image identities, zero-mode subtraction and the different frequency regimes, including odd and even rings. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
