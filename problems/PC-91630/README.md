# A sharper uniform observation-window bound near the 27-cycle mixing corners

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91630](https://openrsi.foundation/openrsi-physics/commons/p/PC-091630/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

For [#15876](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876), [#16067](https://github.com/OpenRSI-Foundation/physics-commons/issues/16067) gives a positive gap from uniform mixing. [#16078](https://github.com/OpenRSI-Foundation/physics-commons/issues/16078) goes further, locating a sharp local optimum $d_*$ and 54 copies of a simplex corner in phase space. This note improves the error in [its finite-window theorem](https://github.com/gawakkyu0603-bit/physics/blob/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91630/extension/windows.md).

Let $E_\epsilon$ be the event of maximum probability error at most $d_*+\epsilon$ **inside the specified neighborhoods**, and $C$ the volume constant there. Put $U=W\epsilon^8$. Uniformly in starting time $a$, for small $\epsilon$ and large $U$,
$$
 \frac1W\int_a^{a+W}1_{E_\epsilon}(-t\alpha)\,dt
 =C\epsilon^9\left(1+O\left(\epsilon+
        \left(\frac{\log(2+U)}{U}\right)^{1/8}\right)\right).
$$
The previous relative window error was $O(U^{-2/19})$. The sharp window scale and the leading coefficient are unchanged. This gives no identification of the global minimum.

### Two inputs

Use [the corner proof, Sections 4–5](https://github.com/gawakkyu0603-bit/physics/blob/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91630/extension/proof.md). In the nine-dimensional angular torus each piece of the event is sandwiched between translates of $(\epsilon\pm c\epsilon^2)P$ with the appropriate fixed full-dimensional simplex $P$ containing zero in its interior. The finitely many pieces are disjoint for small $\epsilon$. Their main volumes add to $C\epsilon^9$ for normalized Haar measure. Also the numbers $k\cdot\alpha$ with $\|k\|_\infty\le H$ are separated by $(36H)^{-8}$, including separation from zero. Both inputs depend on that manuscript, with no new numerical corner certificate here.

### Smoothing the simplices and both ends of time

Fix $0<\eta\ll1$ and $\delta=\eta\epsilon$. Enlarge the outer simplex and shrink the inner one by a further additive change $C_1\delta$ in their scale factors, then convolve each with a probability kernel supported on the cube of radius $\delta$. Choose $C_1$ so that $C_1P$ contains the unit cube. Convexity gives upper and lower bounds for each indicator. Use twenty independent uniforms on $[-\delta/20,\delta/20]$ summed in each coordinate. For the resulting upper and lower sums $g$ the mean is $C\epsilon^9(1+O(\epsilon+\eta))$ and
$$
 |\widehat g(k)|\lesssim \epsilon^9(1+\epsilon H)^{-1}
                                     (1+\delta H)^{-20},\qquad H=\|k\|_\infty .
$$
Indeed the kernel supplies the last factor by the sinc formula. Slice a simplex along a coordinate attaining $H$. Each section is one interval with oscillatory integral bounded by $2/H$ and the projection has volume $O(\epsilon^8)$. Combine with the volume bound. This first power of decay matters even in directions normal to a face.

Set $\tau=\epsilon^{-8}$. Enlarge or shrink the observation interval by $\tau$ at each end and convolve its indicator with the probability distribution of two independent uniforms on $[-\tau/2,\tau/2]$ added together. The result brackets the original time indicator and has integral $W\pm2\tau$. Its Fourier transform at $\omega\ne0$ has modulus at most
$$
 C_2|\omega|^{-1}(1+\tau|\omega|)^{-2}.
$$
Both arguments use nonnegative functions, so the products give valid integral bounds, extending the line to all real times for the upper bound.

### Summation

In the dyadic shell $H/2<\|k\|_\infty\le H$ order frequencies of each sign by modulus. The $j$th is at least $j(36H)^{-8}$ in modulus. Therefore the sum of the time multiplier bounds on the shell is at most
$$
 C_3H^8\sum_{j\ge1}\frac1{j(1+c_3\tau j/H^8)^2}
 \lesssim H^8\log(2+(\epsilon H)^8).
$$
The last bound splits at $H^8/(c_3\tau)$ and uses a cubic tail. Fourier integration is justified by absolute convergence after spatial smoothing. Dividing by $W\epsilon^9$, the nonconstant contributions are bounded by
$$
 \frac{C_4}{U}\sum_{H=1,2,4,\ldots}
 \frac{(\epsilon H)^8\log(2+(\epsilon H)^8)}
 {(1+\epsilon H)(1+\eta\epsilon H)^{20}}
 \lesssim \frac{1+\log(1/\eta)}{U\eta^7}.
$$
Indeed the summands grow at most as $x^8$ up to $x=\epsilon H=1$, are bounded by $O(x^7\log(2+x))$ up to $1/\eta$, and thereafter gain $(\eta x)^{-20}$. The two geometric tails converge. The mean error costs $O(\epsilon+\eta+1/U)$. Choose $\eta=(\log(2+U)/U)^{1/8}$. All bounds are independent of the interval location.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
