# PC-14214 · A static spectral test of both signs of the OTO diffusion bound

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014214/) · [Theory of Out-of-Time-Ordered Transport, Sec. IV D and Appendix C](https://arxiv.org/pdf/2512.11198)

**Conditional result.** The full particle-hole symmetric static matching argument for $\lambda_1\ge|\lambda_2|/2$ overlaps with [Qian’s proof for #9588](https://github.com/QingyunQian/OpenProblemHunter/blob/13d91d3713f0005da7c1894573fe38f80ac873e4/problems/PC-014214/proof.md). The extension in §5 only needs matching away from opposite momentum pairs, with a quantitative bound at exceptional quadruples. Their coefficients need not converge. The proof uses unitarity and real collinear profiles with finitely many Fourier modes.

For $\lambda_2<0$ I require full matching **and** a separate condition on the mixed cosine–sine response in §4. Its normalized weight at zero momentum transfer must stay below twice the combined weight at $\pm2k$ by a nonvanishing margin. Full matching alone allows $\lambda_2=0$. Deriving these hypotheses from diffusion and treating general cubic exchange remain open.

No positivity is imposed on an effective action evaluated on arbitrary field histories. The example in Appendix B of the source explains the difficulty with that step. Here real laboratory source histories produce both extremal directions of the required integrated inequality.

## 1. The microscopic positive form

At finite volume and duration perturb the four branch Hamiltonians by real scalar sources multiplying the density. Choose source profiles $f,g$ and use the four histories
$$
 (sf+tg,\ sf-tg,\ -sf-tg,\ -sf+tg)/4 .
$$
In the notation of the question these vary only the plus and minus sources. The overall normalization will not matter. Form $V=U_4^\dagger U_3 U_2^\dagger U_1$ and let $Z=\operatorname{Tr}\rho V$. Assume differentiability through fourth order at the origin, automatic for bounded finite systems. Exact pair cancellations give $V(s,0)=V(0,t)=I$. Define the Hermitian bilinear response
$$
 B(f,g)=-i\partial_s\partial_t V(0,0).
$$
By unitarity, the Hermitian part of the coefficient of $s^2t^2$ in $V$ is $-B^2/2$. The log subtracts the disconnected square, hence
$$
 -\tfrac12\operatorname{Re}\partial_s^2\partial_t^2\log Z(0,0)
 =\operatorname{Tr}\rho(B-\langle B\rangle)^2\ge0 . \tag{1}
$$
This holds before taking any hydrodynamic limit. In an energy basis the right side sums squared matrix elements of the centered $B$ weighted by initial-state Gibbs probabilities. Contacts and all time orderings are included. In particular positivity cannot simply be inferred for a separated-time ordering considered on its own.

## 2. Precisely which matching is needed

Let $f,g$ now be real zero-mean trigonometric polynomials on the circle, used as spatial profiles $f(kx_1),g(kx_1)$ with a common long real temporal window. Denote normalized circle average by brackets with subscript $x$. Use wavelengths fitting the volume and take the bulk, long-window static and small-$k$ limits with a common positive normalization. In a regular extensive static limit this means dividing by volume times the fourth-power time integral of the window and multiplying by $k^2$. More generally the following finite-profile hypothesis suffices.

Assume the real fourth derivative in (1), **before** multiplication by $-1/2$, with that positive normalization, tends to
$$
 c\sum_{\substack{l_1+\cdots+l_4=0\\ l_j\ne0}}
 f_{l_1}f_{l_2}g_{l_3}g_{l_4}
 \frac{4\lambda_1(l_1l_2+l_3l_4)-\lambda_2(l_1+l_2)(l_3+l_4)}
 {l_1 l_2 l_3 l_4},\qquad c>0 . \tag{2}
$$
Fourier convention is $e^{ilx}$. This is the collinear static kernel (C16) with positive common temperature, diffusion and convention factors absorbed into $c$. Interchanging plus and minus labels gives the same sum. Four factors of $i$ from source differentiation give sign plus. If a convention includes a common $1/\beta$ in the two couplings, that only changes the positive factor. Formula (2) is a hypothesis on physical connected derivatives, including any terms supported at exceptional momentum or frequency configurations. Pointwise generic-momentum matching need not imply it. The particle-hole symmetric tree formula motivates this hypothesis. I do not assume that the cubic terms (C7)–(C8) have been removed by subtracting a known contribution from a positive quantity, which could invalidate (1).

## 3. Two sharp source families

Let $F'=f,G'=g$ with both primitives chosen to have zero mean. Dividing a Fourier coefficient by $l$ amounts to multiplying the primitive coefficient by $i$. Thus (1)–(2) imply
$$
 \left\langle\lambda_1\big[(F'G)^2+(FG')^2\big]
 -\lambda_2(F'G)(FG')\right\rangle_x\ge0. \tag{3}
$$
The limiting normalized variance is $2c$ times this expression. In particular four cross terms from expanding $(1/l_1+1/l_2)(1/l_3+1/l_4)$ give the mixed coefficient. This is also the criterion for smooth zero-mean primitives by $C^1$ approximation **after** the limit for each finite polynomial.

Taking $F=G=\sin x$ gives $2\lambda_1-\lambda_2\ge0$. Obtaining the opposite endpoint requires more than negating one source, which changes both factors' signs. For each finite $a>0$ take
$$
 F=\sin x\,e^{a\cos(2x)},\qquad G=\sin x\,e^{-a\cos(2x)}.
$$
Both are antiperiodic under a shift by $\pi$, so both have zero mean. Then
$$
 F'G=u-av,\qquad FG'=u+av,\qquad
 u=\sin x\cos x,\quad v=2\sin^2 x\sin(2x).
$$
Equation (3) becomes
$$
 (2\lambda_1-\lambda_2)\langle u^2\rangle_x+
 a^2(2\lambda_1+\lambda_2)\langle v^2\rangle_x\ge0.
$$
Since $\langle v^2\rangle_x>0$, sending $a$ to infinity proves the other endpoint. All microscopic derivatives were at zero amplitude for a **fixed** finite profile. No uniform gradient expansion in $a$ or Fourier degree is required.

## 4. A strictness test on matrix elements

Write $V_{cc},V_{cs}$ for the limiting normalized spectral variances in (1) with $(f,g)=(\cos,\cos)$ and $(\cos,\sin)$. Direct integration, taking $G=-\cos$ for the sine source, gives
$$
 V_{cc}=\tfrac{2c}8(2\lambda_1-\lambda_2),\qquad
 V_{cs}=\tfrac{2c}8(6\lambda_1+\lambda_2).
$$
In particular $V_{cs}-3V_{cc}=c\lambda_2$.

Assume translation invariance of the dynamics and state, with $0,2k,-2k$ distinct modulo the reciprocal lattice. At each stage of the limit let $Z_{cs},Z_{cc}$ denote the normalized squared Gibbs norms of the zero-transfer parts of the respective centered response operators. Write $S$ for the combined normalized squared norm at $+2k$ and $-2k$. It is the same for the two probes. Indeed by bilinearity only one ordered harmonic pair contributes in each nonzero channel, and changing the second source from cosine to sine multiplies that contribution by a unit phase. Centering only changes the zero channel. Translation invariance makes the three channels orthogonal. Thus
$$
 V_{cs}=\lim(S+Z_{cs}),\qquad V_{cc}=\lim(S+Z_{cc}).
$$

**Strict sign test.** In addition to full matching (2), require $\liminf(2S-Z_{cs})>0$ with the normalization and order of limits of §2. This is an absolute margin. A strict inequality at each finite size need not persist. The identity
$$
 c\lambda_2=\lim(Z_{cs}-2S-3Z_{cc})\le -\liminf(2S-Z_{cs})<0
$$
proves the claim without assuming separate channel limits.

**Saturation case.** If $Z_{cs}\to0$ and $\liminf S>0$, then $0<V_{cs}\le V_{cc}$. But §3 gives
$$
 V_{cs}-V_{cc}=\lim(Z_{cs}-Z_{cc})
 =\frac c2(2\lambda_1+\lambda_2)\ge0 .
$$
Consequently $Z_{cc}\to0$, $V_{cs}=V_{cc}=c\lambda_1>0$, and $\lambda_2=-2\lambda_1$. This is the negative endpoint of the one-null case in the closing spectral-asymmetry discussion of [Qian’s proof for #9588](https://github.com/QingyunQian/OpenProblemHunter/blob/13d91d3713f0005da7c1894573fe38f80ac873e4/problems/PC-014214/proof.md). There the compensated test measures $2\lambda_1+\lambda_2$ and vanishes at this endpoint, while the sine test measures $2\lambda_1-\lambda_2>0$. In the present basis both harmonic variances are positive. It is their **difference** that vanishes. The positive-margin test above need not impose equality of these two variances.

## 5. Weaker matching for the non-strict inequality

Here is a version that allows exceptions to (2) whenever two external wavevectors sum to zero. It avoids determining the exact static response on those exceptional channels, though the strictness test in Section 4 still uses (2).

Assume translation invariance and the same normalization. For finite Fourier tests assume coefficientwise matching as in (2) only on nonexceptional quadruples. On every exceptional quadruple assume that the limsup of the modulus of the normalized symmetrized coefficient is bounded by
$$
 C\sum_{i<j}\frac{1}{|l_i l_j|}
$$
with one constant, without requiring convergence. This majorant bounds the predicted kernel as well. The nonexceptional contribution and the upper bound on the possible exceptional error therefore give (3) up to an additive loss of a constant times the absolutely weighted exceptional sum. This assertion is first made for every finite polynomial, by the triangle inequality and (1).

Take fixed smooth real compactly supported odd functions $U,V$ on $(-1,1)$. Use periodic primitives $F(x)=U(mx)/m$, $G(x)=V(mx)/m$ on $[-\pi,\pi]$ for integers $m\ge1$. Their means are zero. The left side of (3) equals $1/(2\pi m^3)$ times the corresponding integral in $U,V$ over the real line. Meanwhile the Fourier coefficients of either derivative satisfy
$$
 |f_l|,\ |g_l|\le C_N m^{-1}\min(1,|l|/m)(1+|l|/m)^{-N}
$$
by vanishing integral and integration by parts. In each term with two reciprocal factors the two corresponding coefficients give an additional $m^{-2}$. Exceptional quadruples are permutations of $(l,-l,j,-j)$, so summing the rapidly decreasing envelopes costs only $O(m^2)$. The loss is $O(m^{-4})$. This estimate is independent of any Fourier cutoff. For each fixed $m$ first take the microscopic limits for truncated profiles, then remove the cutoff by smoothness. Multiplication by $m^3$ and passage to infinity proves (3) on those real-line primitives.

Finally choose $U=\chi(x)e^{a x^2}$, $V=\chi(x)e^{-a x^2}$ with any nonzero smooth compactly supported odd $\chi$. The products are $\chi'\chi\pm 2ax\chi^2$. Taking $a=0$ and then arbitrarily large fixed $a$ proves the two endpoints again. This modification still requires quantitative control on exceptional configurations. In particular a singular term supported there with a larger scaling is not ruled out by bulk pointwise matching.

The check below compares (1) with direct differentiation of a finite unitary history and verifies the Fourier signs and extremal ratios. The finite system is a test of the algebra, without a diffusion assumption.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
