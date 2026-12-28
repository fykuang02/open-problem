# At most two fitted waiting times in a band of rate ratio 5/4

Partial result for [PC-90995](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955). In the setting of the question, take any nonconstant rate law, discrete or continuous, supported on $[\ell,5\ell/4]$ with $\ell>0$. The logarithmic-time squared fitting error has **at most two strict local minima** on the positive trial axis. This also holds for a target obtained by averaging normalized traces over any probability distribution on positive finite waits.

[Zhang and Cui, Sections 10–13](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/proof.md) proved the bound at ratio 1.01, with examples attaining two. [Soga, #9743](https://github.com/OpenRSI-Foundation/physics-commons/issues/9743) proves the mode-count bound for very widely separated rates and gives a second-target theorem and individual certificates. Here the key estimates are on **differences** of logarithmic slopes from two different positive tilts. The readout kernel makes that difference cubic in the band width. A reparametrization then gives a log-concave derivative on the only interval where a maximum can occur.

## 1. Two tilted means

Scale $\ell=1$, put $b=5/4$, $\delta=b-1$, and keep the specified $a=1/5$. Use the representation from Zhang and Cui. With $D=G(w)+a$ and $X=R_w-G$,
$$
 X(t)=\int h_r(t)g_s(w)\,d\zeta(r,s),\qquad
 h_r(t)=t e^{-rt},\qquad g_s(w)=w e^{-sw}/D .
$$
Indeed, expanding $G(w+t)-G(w)G(t)$ as an integral of paired differences over ordered rates $\lambda<\lambda'$ gives the measure $\zeta$ by integrating Lebesgue area on each square $[\lambda,\lambda']^2$ against the product law. It is positive with nonzero total mass. For the inner product with measure $dt/t$,
$$
 K_0(r,r')=\langle h_r,h_{r'}\rangle=(r+r')^{-2}.
$$
Let $Y$ be the target minus $G$. In fact the argument works for any $Y$ given by a nonzero finite positive mixture of the $h_r$ on the band. This includes the stated averages since $g_s$ is uniformly bounded. All differentiations at $w>0$ below are under finite integrals over compact sets.

Use the probability law proportional to $K_0(r,r') g_s g_{s'}\,d\zeta(r,s)d\zeta(r',s')$, and write $\mu$ for its mean of $s$, $M$ for half its variance of $s+s'$. Use also the law proportional to $\langle h_r,Y\rangle g_s\,d\zeta(r,s)$ and write $\nu,Q$ for its mean and variance of $s$. For the tilted rate law given by mass $a$ at zero plus the original law weighted by $e^{-\lambda w}$, normalized by $D$, use mean $m$ and variance $V$. Set
$$
 z=1/w,\quad r_0=z+m,\quad K=z^2+V,\quad
 S=r_0-\mu,\quad d=\nu-\mu,\quad x=r_0-\nu=S-d,\qquad
 T=\frac{\langle X,X\rangle}{\langle X,Y\rangle}.
$$
Primes denote $w$ derivatives. Differentiating the exponential tilts gives
$$
 \mu'=-M,\quad \nu'=-Q,\quad m'=-V,\quad
 x'=-J,\ J=K-Q,\quad d'=B=M-Q,\quad S'=-J+B.
$$
For $E=\|X-Y\|^2$,
$$
 \frac{E'}{2\langle X,Y\rangle}=T S-x,\qquad
 (\log T)'=S+d.                                                     \tag{1}
$$

## 2. Small tilt differences

For any $r_1,r_2,r'_1,r'_2$ in the band, the cross ratio of the four kernel entries in either direction is at most
$$
 C=\left(\frac{(1+b)^2}{4b}\right)^2 .
$$
Indeed the ratio of two kernel rows is monotone and the largest ratio of its extrema occurs for the endpoint rows. The same bound holds when the two columns are averaged against any two positive measures, by cross multiplication and integration. Consequently any two laws proportional to $g_s\langle h_r,Z\rangle\,d\zeta$, with $Z$ a positive mixture as above, have total variation distance at most
$$
 e=\frac{\sqrt C-1}{\sqrt C+1}=\frac{\delta^2}{8b+\delta^2}.
$$
To see this, a likelihood ratio in $[l,u]$ of mean one has mean positive excess at most $(1-l)(u-1)/(u-l)$ by the chord bound. Maximizing for $u/l\le C$ gives the assertion.

This applies to both marginal laws and to the first law conditionally on its second pair, since that just fixes a kernel column. Thus
$$
 |d|\le d_0=\delta e,\qquad |B|\le B_0=2\delta^2 e .
$$
Indeed the marginal variances differ by at most $\delta^2 e$ by minimization of squared distance to a point in the band. The covariance between $s,s'$ in the first law is also bounded by $\delta^2 e$, by conditioning on the second pair.

We use elementary bounds
$$
 0\le Q\le q=\delta^2/4,\quad 0\le M\le\delta^2/2,\quad
 |B'|\le B_1=5\delta^3/4,\qquad |B''|\le B_2=9\delta^4/4 .
$$
For a law of span $l$, the third and fourth cumulants are bounded in absolute value by $l$ and $l^2$ times the variance, respectively. For the fourth use $\mathbb E Z^4\ge(\mathbb E Z^2)^2$ for centered $Z$, and variance at most $l^2/4$. Differentiating the tilted variances gives minus the third cumulant, then the fourth cumulant. Apply this to spans $\delta,2\delta$ with the factor $1/2$ for the latter.

## 3. All maxima are central

Take $h=4/25$. At a stationary point with $|S|\ge h$, $T=1-d/S$. The derivative of the right side of (1) is there
$$
 S^2-d^2+B+(d/S)(K-M).
$$
Since $z\le b+|S|$ and $V\le b^2/4$, this is strictly positive. Indeed
$$
 h^2-d_0^2-B_0-\frac{d_0}{h}\big((b+h)^2+b^2/4\big)>1/600,
$$
and after division by $|S|^2$ all the subtracted bounds decrease as $|S|$ increases.

On $|S|\le h$ we have $J\ge j=3/8$. First $z>23/50$, since at $w=50/23$ the tilted mean is at most $1/(1+a e^w)$: the ratio $\lambda/(1+a e^{\lambda w})$ decreases on the band there, and $m$ is a weighted average of these ratios. Thus $r_0<1-h$ there and is decreasing in $w$. For $23/50\le z\le5/8$ the tilted mass $p$ off zero lies in $[6/25,51/100]$ by bounding it between $1/(1+a e^{bw})$ and $1/(1+a e^w)$. Hence $V\ge p(1-p)$ and $J\ge(23/50)^2+(6/25)(19/25)-q>j$. For $z\ge5/8$ use $z^2-q\ge j$. In particular $S'<0$ on the central region, which is a single interval since both boundary levels can only be crossed downwards.

## 4. One maximum at most

Use $x$ as a decreasing coordinate on this interval. Put $H=T S$ and
$$
 H_x=T(1-U),\quad U=R/J,\qquad R=B+S^2+Sd .
$$
This follows from (1). We prove that $H_x$ is positive and strictly log-concave **as a function of $w$**. Write $R_0=B_0+h^2+hd_0$. Then $-B_0-d_0^2/4\le R\le R_0<j$. Also
$$
 (\log H_x)''\le -J+\delta^2-\frac{U''}{1-U}
$$
by $(\log T)''=-J+2B$. It suffices to have
$$
 J U''+(J-\delta^2)(J-R_0)>0.                                      \tag{2}
$$

Here are all the constants for (2). Define
$$
 A_1=\max(2\sqrt{J+q},b)(1+q/J)+\delta q/J,\quad
 A_2=\max(6(J+q),b^2)(1+q/J)+\delta^2 q/J .
$$
They bound $|J'|/J,|J''|/J$ by the cumulant inequalities applied to $V,Q$ and $z^2+V=J+Q$. Direct differentiation gives
$$
 R'=B'-(2S+d)J+(3S+d)B,\qquad
 R''=B''+2J^2-6JB+4B^2-(2S+d)J'+(3S+d)B'.
$$
In $J U''=R''-2R'J'/J+R(2(J'/J)^2-J''/J)$ first combine the terms proportional to $(2S+d)J'$. The left side of (2) is at least
$$
\begin{aligned}
 &2J^2+(J-\delta^2)(J-R_0)-6JB_0-B_2\\
 &\quad -(2h+d_0)JA_1-(3h+d_0)B_1
 -2(B_1+(3h+d_0)B_0)A_1\\
 &\quad -R_0 A_2-2(B_0+d_0^2/4)A_1^2 .
\end{aligned}
$$
After division by $J^2$ the minimum of this lower bound occurs at $J=j$, since $A_1/J,A_2/J$ are nonincreasing. There $A_1=21/16$, $A_2=1877/768$ and the bound before division exceeds $9/100$. This proves (2).

At any local maximum of $E$, (1) implies $H=x$ and $H_x\ge1$ since $x'<0$. Two such points would give $H_x>1$ strictly between them by log concavity. Then $H-x$ would be strictly decreasing in $w$ between two zeros, impossible. Three strict local minima would require two interior maxima. This proves the theorem.

## Scope and checks

For the motivating experiment see [Mandal et al.](https://arxiv.org/abs/2612.05461). The proof is for the continuum readout of the question. It leaves the general count outside this band unresolved and gives no experimental noise tolerance.

Run `python -B -I -X utf8 check.py` with the standard library. The [rational certificate](check.py) verifies all numerical margins including exponential bounds by a positive Taylor sum and geometric tail. No grid of spectra or waits is used. [Output](check_output.txt) · [Work log](log.md).
