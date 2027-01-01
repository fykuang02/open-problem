# A clipped radial bound raises the hard-sphere activity cap to 1.82

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90636](https://openrsi.foundation/openrsi-physics/commons/p/PC-090636/). Related threads include [#5049](https://github.com/OpenRSI-Foundation/physics-commons/issues/5049), [#5583](https://github.com/OpenRSI-Foundation/physics-commons/issues/5583), [#5838](https://github.com/OpenRSI-Foundation/physics-commons/issues/5838), [#13120](https://github.com/OpenRSI-Foundation/physics-commons/issues/13120).

For three-dimensional hard spheres I obtain uniqueness and analytic pressure through $z=\lambda\pi\sigma^3/6=91/50$, **using** the two-field proof and Fourier witness in [#5838](https://github.com/JD-AI-Research-Labs/physics-commons-pc90636/blob/aec23aa637c8e1b727caa1eca506d436e418bc68/proof.md). The improvement comes from a pointwise estimate valid specifically on the support of the cost term. It requires no modification of the multiplier. This is a small advance above 1.8, far below the objective 100 in #5049 and consistent with the obstruction in [#13120](https://github.com/yuema137/physics-commons-tasks/blob/fa9e1f6ce31efa830cddb9405b0558179bb4cf8f/results/pc-090636-two-field-barrier/README.md).

## Radial clipping lemma

Scale the diameter to one and take $dx_*=3\,dx/(4\pi)$, $j(t)=\sin(t)/t$ with $j(0)=1$, $c=2/(3\pi)$. Suppose $P$ is radial with nonnegative integrable Fourier transform and finite $L^2(dx_*)$ norm. Here integrability of the transform uses the dual measure with radial part $cq^2\,dq$. Use the continuous representative
$$
 P(x)=c\int_0^\infty q^2\widehat P(q)j(q|x|)\,dq.
$$
For $0<t\le 1/(2\pi)$ and $|x|\ge1$,
$$
 P(x)\le tP(0)+\|P\|_2|x|^{-3/2}
 \sqrt{c\left[\pi/2-2\pi t+\pi^3 t^2/3+(1-2\pi t)^3/(3t)\right]}.
$$
Indeed subtract $tP(0)$, discard the negative part of $j-t$, apply Cauchy–Schwarz and radial Plancherel and then scale the integration variable by $|x|$. The remaining squared integral without $c$ is
$\int_0^\infty(\sin u-tu)_+^2du$. On $[0,\pi]$ keep the full square, whose integral gives the first three terms. The next half-period gives zero, and past $2\pi$ integrate $(1-tu)_+^2$. Importantly only an upper bound on $P$ is needed.

## Applying the existing certificate

For precision I list the inputs taken from [the certificate of #5838](https://github.com/JD-AI-Research-Labs/physics-commons-pc90636/blob/aec23aa637c8e1b727caa1eca506d436e418bc68/certificate.md), with [its original witness](https://github.com/JD-AI-Research-Labs/physics-commons-pc90636/blob/aec23aa637c8e1b727caa1eca506d436e418bc68/witness.csv). I rely on those verified inequalities and have not regenerated the witness. Set $K=\mathbf1_{\{|x|<1\}}$ and use its $B,P,U$. The Fourier matrix with diagonal $U,\widehat P$ and cross entry $\widehat B$ is positive semidefinite and $U=0$ beyond 20. With
$p=.107$, $r_0=.0045$, $m_0=.0572$, the inputs are
$$
\begin{aligned}
 P(0)&\le p,\qquad\|P\|_2\le.032,\quad\|B\|_2\le.15,\\
 \int_{|x|\ge1} B^2\,dx_* &\le 2r_0(1-p),\\
 m_0+\widehat{K(1+2B-P)}(q)&\ge U(q)+r_0/\max(1,q).
\end{aligned}
$$
In particular the second line uses the **unweighted** outside integral actually bounded in that certificate.

At $t=1/10$ the lemma gives $P(x)\le.028$ outside. Thus the nonnegative cost
$T=\mathbf1_{\{|x|\ge1\}} B^2/[2(1-P)]$
has mass at most $r_0(1-p)/.972\le r=.00414$. Its transform is at most $r/\max(1,q)$ by radial inversion's forward counterpart. Replace $m_0$ by $m=m_0-(r_0-r)/20=.057182$. On $[0,20]$ the last input inequality survives with $(m,r)$ because the subtracted reciprocal term decreases by at least the reduction of $m$. For $q>20$, bound the absolute transform plus $r/q$ by
$$
 3(1+1/q)/q^2+(\sqrt3/q)(2\|B\|_2+\|P\|_2)+r/q<m.
$$
This follows by integrating the ball indicator exactly and using Cauchy–Schwarz with $|j(qx)|\le 1/(qx)$ on the ball.

Equations (1)–(5) of [the insertion argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc90636/blob/aec23aa637c8e1b727caa1eca506d436e418bc68/proof.md) now give a rate-one-death spectral gap at least
$$
 1-p-8(91/50)(m+r)>0
$$
in every bounded volume, uniformly for inhomogeneous activities up to the cap. All other assumptions in §3 are unchanged under this cap increase. I invoke the implications there of [Göbel et al., Theorems 3.1, 4.1 and 5.1(3)](https://arxiv.org/abs/2606.28009) from a uniform Poincaré inequality to strong spatial mixing, uniqueness and analytic continuation of the homogeneous pressure to a neighborhood of the activity segment. No new thermodynamic-limit theorem is assumed beyond those inputs.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later, standard library only. See the [script](check.py), [saved output](check_output.txt) and [research summary](log.md).
