# The inner square amplitude and a two-crossing test for a power error

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-9121](https://openrsi.foundation/openrsi-physics/commons/p/PC-009121/). Related threads include [#7550](https://github.com/OpenRSI-Foundation/physics-commons/issues/7550).

## Results and inputs

Use critical square-lattice bond percolation in $x\ge0$ and closed integer boxes in the sup norm. Write $p(r,R)$ for the arm probability. A connection from any vertex of the inner half-box to the outer boundary gives the required path by taking its last departure from the inner box. Let $S=[-1,1]^2$,
$\rho=8\sqrt{\pi}/\Gamma(1/4)^2$ be its interior conformal radius at the center, and $c_S$ its logarithmic capacity (the coefficient of $z$ at infinity for the normalized exterior map from the exterior disk). Define

$$
 D=\frac{3\Gamma(2/3)}{\Gamma(1/3)^2}
        \left(\frac{16c_S}{\rho}\right)^{1/3},
 \qquad c_S=\frac{\Gamma(1/4)^2}{2\pi^{3/2}} .
$$

The following amplitude result is **conditional**. Under the inputs below,

$$
 C(r)=\lim_{R\to\infty}R^{1/3}p(r,R)\sim D r^{1/3}\quad (r\to\infty),\qquad
 p(r,R)\sim D(r/R)^{1/3}\quad(r\to\infty,\ R/r\to\infty).
$$

The second statement allows arbitrary joint sequences. I also give a sufficient error test that does not require the amplitude inputs in full.

I use Yan Ru Pei's [paper for #7550](https://doi.org/10.5281/zenodo.25628744), especially “Changing the inner end” and “Changing the outer end”. In detail the inputs are

1. The uniform ratio estimate, with $g(R)=p(0,R)$ and some $b>0$,

$$
 p(r,R)=a_r g(R)\left(1+O((r/R)^b)\right),\qquad R\ge 9r,\ r\ge1.
$$

2. The fixed-origin asymptotic $g(R)\sim G R^{-1/3}$ where $G=C_0(4/(\pi\rho))^{1/3}$ in Pei's notation.
3. For each fixed integer $A>1$, $p(r,Ar)$ tends to the Cardy probability $P_A$ of the half-square annulus between $S$ and $AS$. This is the rational polygon crossing input in that paper. With these integer corners the event is exactly the crossing between the two square arcs on mesh $1/r$.

Items 2 and 3 involve the disputed scaling-limit input described in #7550. The strip argument behind item 2 also uses unrefereed results. I do not certify them. The [strip preprint of Zhou](https://arxiv.org/abs/2609.18421) alone is not assumed to supply the box amplitude. Pei gives the small-hole conformal comparison up to a constant and the fixed-$r$ limit $C(r)=Ga_r$. The computation here determines the constant for the inner square, then extracts the moving-inner-scale law.

## Evaluating the inner factor

In Pei's half-plane normalization let $B=S\cap\{x\ge0\}$. The map from the open right half-plane minus $B$ to the right half-plane with expansion $w+O(1/w)$ at infinity sends the inner square arc to a segment of length $\ell$. Pei's small-hole proof gives the cross ratio for the half-square annulus as $\kappa_A\sim 4\ell/(A\rho)$. The factor four comes from the outer map's derivative $2/\rho$ and the cross ratio with the two limiting outer endpoints $\pm i$.

To find $\ell$, let $F$ map the exterior disk to the exterior square, $F(z)=c_S z+O(1/z)$. By symmetry $F$ maps the right half of that exterior to the required half-domain. The map $c_S(z-1/z)$ sends the right half of the exterior disk conformally onto the right half-plane. Its other inverse root has modulus less than one, the semicircle maps onto $[-2ic_S,2ic_S]$, and the remaining two boundary rays exhaust the rest of the imaginary axis. Composing with $F^{-1}$ gives the required normalization. Thus $\ell=4c_S$.

For completeness an exterior square map before rotation has derivative $c_S\sqrt{1-z^{-4}}$ with branch one at infinity for the square root. The Laurent series has zero residue, so integrate with zero constant term. On the first quarter circle the tangent is in direction $3\pi/4$ since $1-e^{-4it}=2i e^{-2it}\sin(2t)$. Successive quarter turns rotate the tangent by $\pi/2$. The boundary is therefore a simple square and the map is conformal onto its exterior by the argument principle and the simple pole at infinity. Rotate source and target oppositely to align sides with the axes. The side length gives

$$
 2=c_S\int_0^{\pi/2}\sqrt{2\sin(2t)}\,dt
   =c_S\frac{\sqrt\pi\,\Gamma(3/4)}{\sqrt2\,\Gamma(5/4)} .
$$

The reflection and shift identities for $\Gamma$ give the stated $c_S$. As a check $c_S\rho=4/\pi$. Cardy's normalized integral of $[t(1-t)]^{-2/3}$ from zero to $\kappa_A$ has leading term $3\kappa_A^{1/3}/\mathrm B(1/3,1/3)$. Consequently $A^{1/3}P_A\to D$.

## Removing the order of limits

Fix an integer $A$ large enough that the uniform ratio error is below $1/2$. At $R=Ar$ the ratio estimate and the two limits give

$$
 \limsup_{r\to\infty}
 \left|\frac{G a_r}{r^{1/3} A^{1/3} P_A}-1\right|\le C A^{-b}.
$$

Now let $A\to\infty$. This gives $a_r\sim (D/G)r^{1/3}$. A second application of item 1 proves the joint limit. This comparison avoids assuming uniform Cardy convergence for annuli of diverging aspect ratio.

## A sufficient rate test using only item 1

Fix $0<\theta<1$ and let $s_R=\lfloor R^\theta\rfloor$. Suppose there are $u>0$ and a positive $L$ such that

$$
 \frac{p(s_R,2R)}{p(s_R,R)}=2^{-1/3}(1+O(R^{-u})),\qquad
 R^{1/3}g(R)\longrightarrow L .
$$

Then $g(R)=LR^{-1/3}(1+O(R^{-v}))$ with $v=\min(u,b(1-\theta))$. Indeed the same $a_{s_R}$ cancels in the two ratio estimates. The logarithms of $(2R)^{1/3}g(2R)$ and $R^{1/3}g(R)$ differ by $O(R^{-v})$. Sum along $2^jR$ to infinity, using the qualitative limit to identify the endpoint. Hence

$$
 p(r,R)=a_r L R^{-1/3}(1+O(R^{-v}+(r/R)^b)).
$$

Only a ratio error for one prescribed growing inner scale is needed. The common qualitative limit in this test can also be replaced by uniform control of the same crossing ratio for all integer outer radii between $R$ and $2R$, with the leading factor changed to the corresponding radius ratio to power $-1/3$. Indeed the dyadic argument first yields convergence along powers of two and the interval control fills the gaps. No such quantitative hypothesis has been proved here.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
