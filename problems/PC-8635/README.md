# PC-8635 | Strict current in every long-window limit of the interacting dot

**Partial result.** For two identical semi-infinite nearest-neighbor leads attached at their ends with arbitrary nonzero tunnel couplings, every subsequential long-window state carries strictly positive current from higher to lower chemical potential. In fact, with $I_L$ the particle current from the higher-potential lead,
$$
 \liminf_{T\to\infty}\ \inf_{s\ge0}\frac1T\int_s^{s+T}
               \omega_0(\tau_t I_L)\,dt>0.                        \tag{1}
$$
This applies at fixed parameters including the local-moment regime. There is no smallness assumption on $U$ or lower bound on the positive temperature. I do not prove convergence without averaging. If that convergence holds, the current part of the question follows.

Set the common band center to zero and use the lead hopping as energy unit. Write $h$ for the half-line one-body operator, $e$ for its endpoint, $v_a>0$ for the two tunnel amplitudes after a phase choice, and $d_\sigma,c_{a,\sigma}$ for the dot and endpoint annihilators. The coupling is $\sum_{a,\sigma}v_a(d_\sigma^\dagger c_{a,\sigma}+c_{a,\sigma}^\dagger d_\sigma)$. The dot Hamiltonian is $\epsilon_d(n_\uparrow+n_\downarrow)+U n_\uparrow n_\downarrow$. Use the product state in the question and the infinite-lead CAR dynamics, well defined by free evolution and a bounded local perturbation. The lead Fermi functions satisfy $f_L>f_R$ since $\mu_L>\mu_R$ at common temperature.

## 1. Cancel the dot occupation term

The reduction uses the nonperturbative [Jauho–Meir–Wingreen formula of Cornean, Moldoveanu and Pillet](https://arxiv.org/abs/1707.03524). Here is a direct derivation, suppressing one spin index. The current per spin has expectation $2v_a\,{\rm Im}\,\omega_0(d^\dagger(t)c_a(t))$ by the continuity equation. With $C_a(t)$ the column of all lead annihilators,
$$
 C_a(t)=e^{-iht} C_a(0)-iv_a\int_0^t e^{-ihu} e\,d(t-u)\,du .
$$
Take the endpoint entry and pair with $d^\dagger(t)$. The second term divided by $v_a$ is independent of the lead. For the first use
$$
 \omega_0(d^\dagger(t) C_a(0))
   = f_a(h)\,\omega_0(\{d^\dagger(t),C_a(0)\}).
$$
In a finite lead move a thermal normal-mode annihilator around the trace and use the ratio $f/(1-f)$ of occupied and empty probabilities. The identity holds with any odd operator in place of $d^\dagger(t)$ by the even product preparation. It passes to infinite leads by approximation on local operators and one-body norm convergence on fixed test vectors. The anticommutator with $C_a(t)$ at equal times vanishes, so the preceding lead equation determines the required anticommutator with $C_a(0)$.

Put $A_\sigma(t,u)=\omega_0(\{d_\sigma^\dagger(t),d_\sigma(t-u)\})$ and sum over spins. We obtain
$$
 \frac{\omega_0(\tau_t I_L)}{v_L^2}-\frac{\omega_0(\tau_t I_R)}{v_R^2}
 =2\,{\rm Re}\sum_\sigma\int_0^t k(u)A_\sigma(t,u)\,du,
 \quad
 k(u)=\int_{-2}^{2}e^{-iux} F(x)\,dx,                            \tag{2}
$$
where $F=(f_L-f_R)\sqrt{4-x^2}/(2\pi)$ inside the band and zero outside. This is the endpoint density from the half-line sine transform. The kernel is integrable since $|k(u)|=O((1+|u|)^{-3/2})$. Cut off endpoint layers of width $1/u$ and integrate twice by parts on the rest using the square-root behavior and its differentiated bounds.

## 2. Long-window identity

Take any sequence of windows in (1) with lengths diverging. By weak-star compactness and separability, the averaged states have a subsequence converging on the CAR algebra to a state $\omega$. Translating a window by a fixed time gives a vanishing boundary error, so $\omega$ is invariant and $\omega(I_L+I_R)=0$ by dot number conservation. For each fixed $u$, the average of $A_\sigma(t,u)$ tends to $\omega(\{d_\sigma^\dagger(u),d_\sigma\})$. Restricting to $t\ge u$ changes the average by at most $2u/T$. Thus (2) passes to the limit by integrability of $k$.

On the operator Hilbert space for the invariant-state form
$(X,Y)=\omega(X^\dagger Y+Y X^\dagger)$, quotienting null vectors and completing, time evolution is a strongly continuous unitary group $e^{it\mathcal L}$. The generator acts as $[H,\cdot]$ on local operators. Let $\nu_\sigma$ be the spectral probability measure of $d_\sigma^\dagger$ for $\mathcal L$. Then the limiting anticommutator is $\int e^{iu\lambda}\,d\nu_\sigma(\lambda)$. Fourier inversion in (2) gives
$$
 \omega(I_L)=\frac{2\pi v_L^2v_R^2}{v_L^2+v_R^2}
             \sum_\sigma\int F(\lambda)\,d\nu_\sigma(\lambda).   \tag{3}
$$
This uses the initial product state for (2). Formula (3) need only hold for states selected by these windows.

## 3. Why spectral weight must enter the band

This step works for **every invariant state**. In that Hilbert space the lead creators for one spin form an orthonormal system perpendicular to the unit vector $D=d_\sigma^\dagger$, by the CAR. For $y={\rm Im}\,z>0$ let $Y=(z-\mathcal L)^{-1}D$, $G(z)=(D,Y)$. The orthogonal projection of $Y$ onto the creator subspace of lead $a$ has coordinate vector
$$
                 v_a (z-h)^{-1}e\,G(z).
$$
Indeed test the resolvent equation on each lead creator, move the self-adjoint generator onto that creator and use its linear commutator with the full Hamiltonian. The interaction never appears in those rows. Hence
$$
 -{\rm Im}\,G(z)=y\|Y\|^2
 \ \ge (v_L^2+v_R^2)|G(z)|^2
                 [-{\rm Im}\,(e,(z-h)^{-1}e)].                  \tag{4}
$$
If an open interval inside $(-2,2)$ had zero $\nu_\sigma$-mass, $G$ would be real analytic across it. Taking boundary values in (4) would force $G=0$ throughout that interval since the last factor tends to $\sqrt{4-x^2}/2>0$. This is impossible because $G'(x)=-\int(x-\lambda)^{-2}\,d\nu_\sigma(\lambda)<0$ there. Thus every such interval has positive mass.

As $F>0$ on the open band, (3) is strictly positive. Had (1) failed, some sequence of windows with diverging lengths would have currents approaching a nonpositive value, and the subsequence argument would contradict (3). The same subsequence gives stationary window limits for all fixed-separation local correlation functions by evaluation on products of time-translated operators.

## 4. An explicit bound independent of the limiting state

Put
$$
 V^2=v_L^2+v_R^2,\quad
 M^2=\max(\epsilon_d^2,(\epsilon_d+U)^2)+V^2,\quad R=2+2M,
 \quad D_0=\frac1{6(R+1)^2},\quad h_0=\frac{V^2D_0^2}{64},
 \quad y=\min(1/4,h_0/8).
$$
For either spin let $p=\nu_\sigma([-1,1])$. I claim
$$
           p\ge p_*=\min(1/4,yD_0/4,yh_0/2)>0 .                 \tag{5}
$$
The second spectral moment is at most $M^2$ because
$\mathcal L d_\sigma^\dagger=(\epsilon_d+U n_{\bar\sigma})d_\sigma^\dagger+\sum_a v_a c_{a,\sigma}^\dagger$,
and the two parts are orthogonal in the anticommutator form. Therefore the mass outside $[-R,R]$ is at most $1/4$. Suppose $p\le1/4$ and $p\le yD_0/4$, since otherwise (5) holds. At least half the measure lies in $1<|\lambda|\le R$.

For $|x|\le1/2$ and $|\lambda|>1$, the derivative in $x$ of the real part of $(x+iy-\lambda)^{-1}$ is at most $-1/[3(x-\lambda)^2]$ by $y\le |x-\lambda|/2$. Thus the contribution from $|\lambda|>1$ to $\operatorname{Re}G(-1/2+iy)-\operatorname{Re}G(1/2+iy)$ is at least $D_0$. The other contribution has modulus at most $2p/y\le D_0/2$. At one of these two arguments $|G|\ge D_0/4$. There the endpoint resolvent factor in (4) is at least $1/4$ by integrating its Poisson kernel over $[x-y,x+y]$ with density $\sqrt{4-\lambda^2}/(2\pi)$. Consequently
$$
                  h_0\le -{\rm Im}\,G\le p/y+4y ,
$$
and (5) follows. Substituting in (3) proves that the left side of (1) is at least
$$
             \frac{4\pi v_L^2 v_R^2}{V^2}\,p_*\,
                     \min_{[-1,1]} F .
$$
This is a conservative strict lower bound at fixed bias and positive temperature. No claim of the correct Kondo scaling is made.

In addition, (4) implies that the dot anticommutator measure in any invariant state is absolutely continuous on the open lead band with density locally bounded there. Indeed on each compact subinterval the last factor in (4) stays bounded below for small positive imaginary part. Since $|G|\ge-{\rm Im}\,G$, this bounds the Poisson regularizations of $\nu_\sigma$ uniformly there. Passing to weak limits on smaller intervals proves the assertion.

## Scope and checks

[Cornean, Moldoveanu and Pillet](https://arxiv.org/abs/1305.4410) give steady-state results in a perturbative regime. [Culver and Andrei](https://arxiv.org/abs/2011.11253) study charge fluctuations in the impurity problem. The window result uses matched dispersions, arbitrary fixed $U$, and no expansion around a noninteracting steady state. Uniqueness of a limiting state and pointwise relaxation are open here.

Run `python -I -B check.py` with NumPy. The [output](output.txt) compares the weighted current with the exact convolution on a small interacting system and tests the resolvent compression. A finite lead lacks the continuum kernel used to pass to (3).
