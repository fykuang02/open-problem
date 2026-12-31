# A double-exponential cost for universal forward Floquet filters

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-5246](https://openrsi.foundation/openrsi-physics/commons/p/PC-005246/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

The relative index in Qian #3024 and the forward transmission theorem in Bo Chen #5306 address the original bulk and edge question. Here I quantify a separate cost left open by the Runge approximation in §3 of #5306. A single polynomial prescribed by a cut margin alone can work, but its worst-case degree in the following class is doubly exponential.

Rotate the cut to the negative real axis by a scalar phase, also applied to the edge. This changes powers by known phases and leaves all powers' intensities and the relative index unchanged (the branch logarithm shifts by a scalar, up to an integral turn). Fix an integer $m\ge1$. For $0<\mu\le1$ consider scalar polynomials $F$ such that

* only powers $m$ and higher occur,
* $\|F(B)-I\|\le3/4$ for **every** contraction with $\sup_{r\ge0}\|(B+rI)^{-1}\|\le1/\mu$,
* $F$ has no zero on $1/4\le |z|\le1$.

The last condition is necessary for invertibility on all scalar passive edge returns in that annulus. The least degree $n$ obeys, for fixed $m$ and small $\mu$,
$$
 \exp\exp(c/\mu)\le n\le\exp\exp(C_m/\mu).
$$
The upper construction also gives the index and input-subspace guarantees of #5306 for its full local model, with any bounded edge loss. The lower bound only needs scalar bulk tests. It does **not** bound the first arrival time of light, or the cost of a filter tailored to a measured bulk, or of other measurement methods.

## A uniform upper construction

Use the logarithmic disk map of [Barvinok's interpolation method](https://simons.berkeley.edu/sites/default/files/docs/11170/barvinok.pdf) directly, without first approximating that map by a polynomial. Put
$$
 d=32/\mu,\quad h=1-e^{-d},\quad R=(1-e^{-d}/2)/h,\qquad
 s(w)=-\log(1-hw)/d .
$$
We have $s(0)=0$, $s(1)=1$. For $|w|\le R$ the real part lies in $[-\log(2)/d,1+\log(2)/d]$, with imaginary part bounded by $\pi/(2d)$. Thus the image is within $\mu/16$ of $[0,1]$.

For $Y(s)=I+s(B-I)$ the real segment has inverse norm at most $4/\mu$, by the geometric series up to $s=1/4$ and by factoring out $s$ thereafter. On the tube it is at most $8/\mu$ by perturbation. Integrate $Y(s)^{-1}(B-I)$ from zero to get an analytic primitive $L(s)$ of norm at most $32/\mu$ there using straight segments. At $1$ it equals the principal logarithm by the scalar identity and holomorphic calculus. Define
$$
 N=\min\{j\ge1:32R^{-j}/[\mu(R-1)]<1/(8m)\},\qquad
 q(z)=-\sum_{k=1}^N \frac{(1-z)^k}{k}
                 \sum_{j=k}^N [w^j]s(w)^k .
$$
The Taylor series of $L(s(w))$ at zero gives exactly this truncation evaluated at $w=1$. Cauchy's estimate gives $\|q(B)-\log B\|<1/(8m)$. Since $s$ has nonnegative coefficients summing to one, the coefficient one-norm of $q$ is at most $b=2^{N+1}$.

Set $D=\lceil 8mb\rceil$ and take
$$
 F(z)=z^m \sum_{j=0}^D\frac{(-m q(z))^j}{j!}.
$$
The exponential tail on contractions is at most $(e/8)^{D+1}/(1-1/8)<e^{-mb}/2$ by the factorial bound and successive ratios. Thus the second factor is invertible throughout the closed unit disk, and $\|F(B)-I\|\le e^{1/8}-1+e^{-mb}/2<3/4$. As $N=\exp(O_m(1/\mu))$, the degree at most $m+ND$ gives the stated upper order.

Specifically take the passive finite-range half-plane model of #5306 §§1–4, its edge return $A$, integrated edge amplitude loss norm $\gamma$, launch projection $P$ and receiver $Q=I-P$. With orientation $\nu>0$, the homotopies in §3 apply to this explicit $q,F$ because the two approximation errors meet exactly their stated tolerances. Hence the compression of $F(A)$ has index $m\nu$ and minimum gain before compression at least $e^{-m(\gamma+b)}/2$. In its compressed kernel every unit launch has
$$
 \sum_{j=m}^{m+ND}\|Q A^j u\|^2\ \ge\ \tfrac14 e^{-2m\gamma-4mb},
$$
by Cauchy–Schwarz and coefficient one-norm at most $e^{mb}$. This uniform floor can be extremely small.

## Why a double exponential is necessary

Take $\mu<1/32$ and let $k\ge m$ count the zeros of $F$ inside $|z|=1/2$ with multiplicity. In the rectangle
$$
 \mathcal R=\{z=x+iy: |x+1/2|\le1/8,\ |y|\le\mu\}
$$
take an analytic logarithm $H=(\log F)/k$, choosing the principal value before division on the top lip. Both horizontal lips are allowed scalar bulk tests, so their principal logs have modulus at most $\log4$ by the log series. On the bottom lip one must add $2\pi i$ to the divided principal log. Indeed, close the downward vertical chord at $x=-1/2$ by the long circular arc of radius $\sqrt{1/4+\mu^2}$ through the right half-plane. This positively oriented contour encloses all $k$ inner zeros and no others. Its arc consists of allowed tests, so the principal logarithm continues there. The argument principle fixes the jump, constant along the lip. In particular $|H|\le8$ on both lips.

Every root is at least $1/8$ away throughout the rectangle. Thus $|H'|\le8n$ by factorization and $|H|\le16n$ there. With $\beta=\pi/(4\mu)$ the harmonic function
$$
 v=\sqrt2\,\cos(\beta y)\frac{\cosh(\beta(x+1/2))}{\cosh(\beta/8)}
$$
is nonnegative and at least one on the vertical ends. Subharmonic comparison gives $\log(|H|/8)\le v\log(2n)$. In the central half $|x+1/2|\le1/16$ this yields
$$
 |H|\le 8\exp\{3e^{-\pi/(64\mu)}\log(2n)\}.
$$
Yet integrating $H\,dz$ around that smaller rectangle forces the two vertical segments together to cancel a horizontal integral of modulus at least $(2\pi-2\log4)/8$, by taking imaginary parts. Their combined length is $4\mu$. Therefore
$$
 32\mu\exp\{3e^{-\pi/(64\mu)}\log(2n)\}\ge(2\pi-2\log4)/8 .
$$
This proves the lower order. Scalar tests can be implemented as uncoupled onsite loss and phase. The obstruction comes from demanding the same polynomial for all such tests together with an annulus free of zeros.

The check tests the composition coefficients at a modest illustrative map parameter, the contour orientation and the logarithmic scale of the necessary degree. It does not attempt to build the enormous worst-case filter.

## Sources and reproduction

[#3024](https://github.com/OpenRSI-Foundation/physics-commons/issues/3024) ([QingyunQian, fixed text](https://github.com/QingyunQian/OpenProblemHunter/blob/eb19b7fac37f4590b645cedc0e3dffc3d23f9e98/problems/PC-005246-lossy-2d-photonic-floquet-bulk-edge/proof.md)) · [#5306](https://github.com/OpenRSI-Foundation/physics-commons/issues/5306) ([bochencs, fixed text](https://github.com/bochencs/pc5246-bulk-edge-lossy-photonic-floquet-lattices/blob/986f4a3ccb0b38b11605de1bb8de9d13bebddbf8/PC5246.tex))

Run `python -B -X utf8 check.py` here with assertions enabled. Only the Python standard library is needed.
