# Arithmetic control of the longest contact run and the loss in growth factor

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91558](https://openrsi.foundation/openrsi-physics/commons/p/PC-091558/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, literature comparison, writing and checks. This research note is for expert review.

Zhang and Cui [#14429](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429) derived the onset test and counting kernel. Soga [#15893](https://github.com/OpenRSI-Foundation/physics-commons/issues/15893) has already given an argument for the strict inequality, with a uniform $O(1/\eta)$ bound on surviving runs. I use those manuscripts as inputs, including the tilted-normal correction in Soga's work, which was under review at comparison time.

Assume the stipulated irrationality. Let $R=\lfloor\eta^{-1/2}\rfloor$ and take $q$ the largest integer at most $R$ with a coprime approximation
$$
 |\,\alpha-h/q\,|\le q^{-2}.
$$
Then $q\to\infty$. Indeed the pigeonhole principle applied to multiples through $R$ produces a denominator $s\le R$ with error at most $1/(sR)$. Reduction preserves the required bound and bounded reduced denominators cannot approximate an irrational arbitrarily well.

I obtain, for all sufficiently small $\eta>0$, uniformly over mode numbers,
$$
 \text{longest surviving run}\le\frac{C}{\eta q}=o(\eta^{-1}),
 \qquad G(0)-G(\eta)\ge c\exp[-C'/(\eta q)].
$$
In particular the power in the run bound becomes $1/2$ along a sequence of overloads tending to zero (take reciprocal squares of qualifying denominators). The same power works for all small overloads if $\inf_{s\ge1}s\|s\alpha\|_{\mathbb R/\mathbb Z}>0$, since the pigeonhole approximation then has reduced denominator at least a constant times $R$. This stronger arithmetic condition is not needed for the displayed estimates.

## Testing the interior reactions

Use [Soga §§2, 5–6, equations (4), (12), (14)](https://github.com/gawakkyu0603-bit/physics/blob/cbc52bdf157c4294befd6bae429f90f35d455cda/OpenRSI-Physics/physics-commons-pc91558/proof.md). For a surviving run of length $n-1$, these give $n\eta=O(1)$ and passage through each energy parameter $t=e_*-e$ in $[a\eta,2a\eta]$ for a fixed sufficiently small $a>0$. Indeed in the local chart the length per mode changes by at most $Kt$ while the final prescribed change is $T(\sqrt{1+\eta}-1)$, and the first-exit estimates there ensure passage before leaving the chart. The scaled reactions at any such $t$ obey
$$
 x_j=\mu-\mu\cos(j\phi_t)+b\sin(j\phi_t)+O(t),
 \quad j=0,\ldots,n,\qquad x_0=x_n=0,\quad x_j\ge0,
$$
where $\mu=(2+\rho)^{-1}>0$, $b$ is uniformly bounded, and $\phi_t$ is analytic with $\phi_0=2\pi\alpha$ and $\phi'_0\ne0$. Uniformity follows from bounded $nt$. We need no continuity of $b$.

If $n<q$ the result follows from $\eta q^2\le1$. Otherwise the phases $j\phi_t$ for $0\le j<q$ form a $C/q$ net on the circle. Indeed the rational phases permute the $q$-grid, and the perturbation is $O(q/q^2+qt)=O(1/q)$. The sinusoid
$$
 H(u)=\mu-\mu\cos u+b\sin u
$$
has minimum $\mu-\sqrt{\mu^2+b^2}$. Its second derivative is bounded. At the net point nearest the minimum its value is at most that minimum plus $O(q^{-2})$, and at least $-O(t)$. Thus $|b|=O(1/q)$. At the endpoint put $d=\operatorname{dist}(n\phi_t,2\pi\mathbb Z)$, so
$$
 2\mu d^2/\pi^2\le |b|d+O(t),\qquad d=O(1/q).
$$
As $t$ ranges over the entire interval, the continuous phase remains in a single one of these disjoint neighborhoods. Its variation is at least a constant times $n\eta$ by the derivative bound, proving $n\eta=O(1/q)$.

## Where is the next allowed length?

For an integer $L\to\infty$ put $H=L+1$. Bracket $\alpha$ by adjacent reduced fractions $a/b<c/d$ of denominator at most $H$ in $[0,1]$. They satisfy $bc-ad=1$, $b+d>H$. To verify this, start with $0/1,1/1$ and repeatedly insert the mediant when the denominator sum is at most $H$, retaining the bracketing pair. The determinant is preserved, the denominator sum increases, and between such determinant-one neighbors any fraction has coordinates positive integers in their basis of numerator-denominator vectors, hence denominator at least $b+d$.

Both denominators diverge because the interval length $1/(bd)$ vanishes and $\alpha$ is irrational. The signed errors of these basis vectors are $A=b\alpha-a>0$ and $-B=d\alpha-c<0$, both tending to zero. Their sum has denominator $n=b+d$ and error $A-B$. If positive, any positive error $j\alpha-k$ with $0<j<n$ has basis coefficients $u\ge1,v\le0$ in that order. Indeed both coefficients cannot be positive, and $u\le0$ would force $v>0$ and negative error. Thus it is at least $A>A-B$. For negative $A-B$ the reversed argument gives the negative-side record. By [Zhang and Cui §§12–13](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md), $n-1$ is allowed. In particular the first allowed length $\ell>L$ satisfies $\ell\le2L+1$.

## Cost of cutting off the alphabet

In fact the onset cutoff of [Zhang and Cui §§15–17](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md) satisfies
$$
 G(0)-G_L(0)\asymp z_*^\ell,\qquad z_*=1/G(0).
$$
Here $G_L$ limits runs to length at most $L$. At $z_*$ their symmetric compact kernel $K$ on allowed lengths has top eigenvalue one and entries between two positive constants times $z_*^{(i+j)/2}$. Its positive unit eigenvector $u$ therefore has $u_j\asymp z_*^{j/2}$ by the eigenvector equation. The eigenvalue is simple since any orthogonal eigenvector for one must change sign, and taking absolute values strictly increases its Rayleigh quotient. Compactness gives a positive gap below one.

Let $P$ project onto lengths through $L$. Put $\epsilon=\|(1-P)u\|^2\asymp z_*^\ell$. Every unit vector in its retained subspace has squared projection onto $u$ at most $1-\epsilon$, so the top eigenvalue of the compression is at most $1-c\epsilon$. Testing with $Pu$ gives at least $1-C\epsilon$ by expanding the quotient using $Ku=u$. For $z$ near $z_*$ the compressed eigenvalues are uniformly Lipschitz, by the square-summable derivative bound on the geometric kernel. Their increase to the right is also bounded below by a constant times $z-z_*$, since every entry grows at least by the factor $z/z_*$. The radius where the compressed top eigenvalue equals one thus shifts by order $\epsilon$, proving the comparison on taking reciprocals.

Choose $L=\lceil C/(\eta q)\rceil$ using the run bound. Then $G(\eta)\le G_L(0)$, giving the claimed loss. A matching lower continuation window and the exact small-overload law remain open.

## Reproducibility

Run `python -I -B check.py` with Python 3.11 or later and assertions enabled. The finite checks test selected steps. The general conclusions rely on the proof above.

## Scope relative to other work

The finite cap in [#15893](https://github.com/OpenRSI-Foundation/physics-commons/issues/15893) has since been accepted. The additional result quantifies the cap and the loss via rational denominators.
