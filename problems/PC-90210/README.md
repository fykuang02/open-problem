# PC-90210 · A finite-wavelength sign bound and a smaller ballistic coefficient

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090210/)

**Partial result for the specified closed chain.** For the exact structure factor of the question,
$$
 S(q,t)>0\qquad (0<|q|\le 0.006,\quad |qt|\le \pi).                      \tag{1}
$$
The normalized ballistic second moment satisfies
$$
 0\le \lim_{t\to\infty}\frac{\sum_x x^2 C(x,t)}{\chi t^2}<0.2452 .
 \tag{2}
$$
The sign result is nonasymptotic. In particular the longest wavelengths cannot first reach zero during a half period of a unit-speed wave. I do not prove vanishing of the ballistic term or Gaussian diffusion.

The benchmark is from [Rakovszky, von Keyserlingk and Pollmann](https://arxiv.org/abs/2004.05177). I build on the flux-space representation and trial-vector method in [Yu and Qian, #3644, §§1–2](https://github.com/hmyuuu/OP/blob/main/problems/PC-090210-tilted-ising-speed-ballistic-bounds/proof.md), which already gives an ordinary Euler limit and coefficient below 0.276. The advances are a larger variational space crossing the $1/4$ threshold and an angular estimate on the corrected density. This estimate keeps the residual norm loss quadratic in the wave number. The computations below use finite integers for certification.

## Kinematics

Write $a=7/5$, $b=1809/2000$, $\chi=1+a^2+b^2=15112481/4000000$ and $r=|e^{-iq}-1|^2$. Use the Hilbert space with orthonormal finite Pauli words, omitting all leading and trailing identities. Translations are represented by the phase at the left endpoint. The generator $i[H,\cdot]$ in this fiber is
$$
 A(q)=A_{\rm fix}+2(e^{-iq}T-e^{iq}T^*),\qquad
 T(Xw)=-ZYw,\quad T(Yw)=ZXw,\quad T(Zw)=0.
$$
Here $A_{\rm fix}$ consists of terms preserving the left endpoint. The initial and final spaces of $T$ are orthogonal. The rule follows by multiplying the two letters at the left crossing bond. Analogous moves at the right are bounded, and the terms leaving both endpoints fixed form a skew-adjoint direct sum of finite matrices. Thus real $q$ gives a skew-adjoint generator with finite words a core.

For detail on volume limits, in the trace inner product all translates of the untrimmed finite supports with nonidentity endpoints form the usual orthonormal basis, and the spatial Fourier transform gives these fibers. The finite-volume generator agrees on a fixed word once the interval and both exterior bonds are included. Local evolution converges by iterating Duhamel across the two boundary bonds, enlarging each side by one after each insertion. The norm remainder after $n$ insertions is at most $\|O\|(4|t|)^n/n!$ since the intervening evolutions are isometric. This gives exponential summability of tracial correlations at each fixed time, also after spatial moment weights. In untransformed trace space the same bounded endpoint moves plus the direct sum over intervals give an essentially skew-adjoint local generator, so the limiting unitary group agrees with the exponentials of these fibers. Continuity in $q$ upgrades the Fourier identities to all real $q$.

Directly,
$$
 h_q=aX+bZ+(1+e^{-iq})ZZ/2,\quad \chi_q=\|h_q\|^2=\chi-r/4,\quad
 A(q)h_q=(e^{-iq}-1)J,\quad J=a(YZ-ZY).
$$
Thus $S(q,t)=\langle h_q,e^{tA(q)}h_q\rangle$, real by reflection and the trace, and
$$
 2(\chi_q-S(q,t))=r\left\|\int_0^t e^{sA(q)}J\,ds\right\|^2 .
$$
The second derivative at zero gives $\sum x^2 C(x,t)=1/2+\|\int_0^t e^{sA(0)}J\,ds\|^2$. By the spectral theorem the limit in (2) is $\|P J\|^2/\chi$, $P$ the orthogonal projection onto $\ker A(0)$.

## A geometric estimate

The certificate below provides a **real** finite word vector $f$ orthogonal to $h_q$ for every $q$, with
$$
 R=\|J-A(0)f\|^2/\chi<.2452,\qquad V=\|f\|^2/\chi<.93.                   \tag{3}
$$
Projection gives (2). To use $f$ at nonzero wave number write $z=e^{-iq}-1$ and take $g=h_q-zf$. Regard complex Hilbert space as a real unit sphere after normalization. Its geodesic distance is the arccosine of the real inner product. The angle from $h_q$ to $g$ is $\arctan(\sqrt{r\chi V/\chi_q})$. The path of normalized $g$ has constant speed $\|A(q)g\|/\|g\|$. Thus by two applications of the spherical triangle inequality
$$
 \arccos\frac{S(q,t)}{\chi_q}
 \le 2\arctan\sqrt{\frac{r\chi V}{\chi_q}}
  +\frac{|t|\sqrt{r}\,\|J-A(q)f\|}{\sqrt{\chi_q+r\chi V}} .              \tag{4}
$$
The estimate uses path length, so no positivity of the position-space correlation is needed.

The real part of $(A(q)-A(0))f$ is $-r(T-T^*)f$, with norm at most $r\|f\|$. The squared norm of the whole difference is at most $4r\|f\|^2$ by orthogonality of the ranges of $T,T^*$. Since $J-A(0)f$ is real,
$$
 \|J-A(q)f\|^2/\chi\le R+(2\sqrt{RV}+4V)r < .2452+5r .
$$
For the range in (1), $r\le q^2$, $\chi_q/\chi\ge1-q^2/12$. The first term in (4) is at most $2|q|$, and the second is at most
$$
 \pi\sqrt{\frac{.2452+5(.006)^2}{1-(.006)^2/12}}<.496\pi.
$$
Consequently (4) is strictly less than $\pi/2$ as $\pi>3$, proving (1). This calculation would fail with the previous 0.276 bound even at arbitrarily small nonzero $q$.

## Exact residual computation

Run `python check.py` with Python, NumPy and Numba and assertions enabled. It may take several minutes. The included output is one replay. The floating-point search is replaceable, since the two inequalities are checked afresh in integers.

Use lexicographic order $I,X,Y,Z$. For each word $w<w^{\rm rev}$ of even $Y$ count, lengths one through eleven, and also length twelve **with at least one endpoint $Z$**, use $w-w^{\rm rev}$ as a trial column. These vectors are orthogonal to $h_q$ since its three words are palindromes. The added sector retains every length-twelve word reached by an extending bond on a shorter word. Reversal commutes with $A(0)$. Compute $L=2000A(0)$ from these columns into antisymmetric representatives with odd $Y$ count, retaining all outputs through length thirteen. In a column apply the following rules to $w$ alone.

* Field $X$ swaps $Y,Z$ with coefficient $-5600$ on $Y$ and $+5600$ on $Z$. Field $Z$ swaps $X,Y$ with coefficient $-3618$ on $X$ and $+3618$ on $Y$.
* A $ZZ$ bond acts when exactly one letter is in $\{X,Y\}$. Exchange $I,Z$ and $X,Y$ on their respective slots. The coefficient is $-4000$ for $X$ and $+4000$ for $Y$. Include both exterior bonds with a virtual identity.
* Trim exterior identities. Discard palindromes and fold an output larger than its reversal to that reversal with a minus sign. Add repeated entries. This gives the full coefficient on a representative when acting on the antisymmetric column.

The script uses two bits per letter, low bits on the right. For outputs through length twelve, a word code $w$ with nonzero low digit is mapped injectively to $3\lfloor w/4\rfloor+(w\bmod4)-1$. For a length-thirteen output, orient it so the first two letters are $ZX$ or $ZY$, keeping the canonical orientation when possible, and retain the sign already assigned by reversal folding. Such an orientation exists since length thirteen is reached only by extension. The last eleven digits determine the omitted active letter by odd parity, so this code is injective on reversal classes. The offset $4^{12}$ before low-digit compression separates it from all shorter words. The current row $YZ$ has ordinary code 11 and compressed index 8 before dense row numbering.

There are 2,095,105 columns, 3,668,992 touched rows and 38,222,336 elementary contributions before combining repeats. To find a witness use 225 conjugate-gradient steps on the least-squares normal equations for target $2800 e_{YZ}$ from zero, then round the coefficients times $N=10^7$ to integers $X$. The result is checked by a separate integer matrix-vector product, using
$$
 R=\frac{2\|2800 N e_{YZ}-L X\|^2}{15112481 N^2},\qquad
 V=\frac{8000000\|X\|^2}{15112481 N^2}.
$$
The factor two accounts for the two orientations. The script bounds **every partial sum** in the residual by $N(2800+5600\cdot38222336)<2^{63}$, checking $|X_j|\le N$ first. Squaring and summation use unbounded Python integers. The recorded numerators are $370487244298262252184$ and $1384651040033616000000$ over the common denominator $1511248100000000000000$. Only the strict rational comparisons in (3) are needed. No estimate of optimizer error, extrapolation in length or assumption of absence of additional conserved quantities is used.
