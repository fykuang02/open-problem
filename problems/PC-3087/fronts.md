# An explicit correction at the two free fronts

The first profile coefficient in [the weak-coupling expansion](profile.md) admits a simple evaluation. For $\operatorname{sinc}(z)=\sin(z)/z$ with the continuous convention at zero,
$$
    \boxed{\displaystyle
         \mathcal C(a,p)=\frac{a}{2\pi^2}
              \left[\operatorname{sinc}(2ap)-\cos(2ap)\right].}    \tag{A1}
$$
In particular, for $a=1$ in the coordinate $x/t$, the signed coefficient is represented on the test functions of (P1)–(P2) by
$$
        \frac1{2\pi^2}
       \left(\frac{\mathbf1_{[-2,2]}(y)}4\,dy
                            -\frac{\delta_{-2}+\delta_2}{2}\right).
                                                                    \tag{A2}
$$
These endpoint terms specify the first variation **after subtracting the exact free profile**. There is no assertion of negative point masses in a finite-time profile or a pointwise expansion on the lattice scale. The result holds on the ballistic scale before relaxation. It need not describe the tails of a possible long-time KPZ profile.

## Calculation

For independent $v,w$ with the arcsine law of (V1), define
$$
  \mathcal D(f)=4\chi\,\mathbb E
      \frac{\int_0^1 f(sv+(1-s)w)\,ds-[f(v)+f(w)]/2}{|v-w|}.
$$
This is continuous on $C^1[-2,2]$ by the mean value inequality. Expanding the product in (P1) and substituting $b=as$ gives $\mathcal C(a,p)=a\mathcal D(y\mapsto e^{iapy})$. To evaluate $\mathcal D$ take $f_z(y)=(z-y)^{-2}$ at $z>2$. The segment average is $1/((z-v)(z-w))$, so
$$
       \mathcal D(f_z)=-2\chi\,\mathbb E
             \frac{|v-w|}{(z-v)^2(z-w)^2}.
$$
Under the change $u=1/(z-v)$, the measure $u\,d\nu(v)$ becomes the arcsine probability on $[1/(z+2),1/(z-2)]$ divided by $\sqrt{z^2-4}$. This follows by direct substitution in (V1). Apply the same change to $w$ and use $|u-u'|=uu'|v-w|$. The mean absolute difference of two independent arcsine draws on an interval of length $L$ is $4L/\pi^2$. Indeed on $[-1,1]$ write the draws as cosines of two uniform angles on $[0,\pi]$, then integrate $2\pi^{-2}\int_0^\pi\int_0^\theta(\cos\varphi-\cos\theta)\,d\varphi\,d\theta=8/\pi^2$ and rescale. Thus
$$
    \mathcal D(f_z)=-\frac{32\chi}{\pi^2(z^2-4)^2}
                  =-\frac4{\pi^2(z^2-4)^2}.
$$
Direct integration of $f_z$ against (A2) gives the same answer, since the two averages are $1/(z^2-4)$ and $(z^2+4)/(z^2-4)^2$. Expanding at infinity in the $C^1$ norm gives equality on monomials and hence on polynomials. Integrating polynomial approximations to the derivative extends equality to all $C^1$ tests **as an identity for the coefficient functional**. The convergence of the microscopic difference quotients for a given test still requires the estimates of the profile argument. The exponential test gives (A1), and (P2) now reads
$$
     \lim\frac{m_{2j}^{\rm free}(t)-m_{2j}(t)}{U^2t}
                         =\frac{4^j j}{(2j+1)\pi^2}.
$$

## A shape consequence

A change of scale alone in the free velocity law would give a coefficient proportional to $p\,dJ_0(2p)/dp$. Its moment losses would be proportional to $2j\binom{2j}j$, since the free even moments are $\binom{2j}j$. The ratios of the fourth- to second-moment losses would then be six. The value here is $24/5$. Thus the early change includes a distortion of the shape, even after a width adjustment.

For example let $R_U(t)=m_4(t)/m_2(t)^2$. By (P2) and the exact free second moment two,
$$
        \frac{R_U(t)-R_0(t)}{U^2t}\ \longrightarrow\
             \frac{2}{5\pi^2}.
$$
Indeed the first variation equals $-32/(20\pi^2)+6\cdot4/(12\pi^2)$. Here and in this calculation “moment” is a signed two-point moment, distinct from a moment of the transferred spin in a measurement protocol.
