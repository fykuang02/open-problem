# Balancing contour turns at activity 4.749

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90027](https://openrsi.foundation/openrsi-physics/commons/p/PC-090027/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

For kashi's [#645](https://github.com/OpenRSI-Foundation/physics-commons/issues/645) the coexistence implication holds whenever the larger activity is at least $4749/1000$. This is a small extension of the endpoint $19/4$ proved by Xinglang Zhang and Zhiqing Cui in [#1367](https://github.com/OpenRSI-Foundation/physics-commons/issues/1367). It uses their geometry and witness estimate. Qingyun Qian's [#1424](https://github.com/OpenRSI-Foundation/physics-commons/issues/1424) concerned low-activity verification, and the related [#1240](https://github.com/OpenRSI-Foundation/physics-commons/issues/1240) and [#2435](https://github.com/OpenRSI-Foundation/physics-commons/issues/2435) concern other questions.

## Change to the bound

We use [Zhang and Cui, §§1–4 and 6](https://github.com/DelicateNorman/pc-90027/blob/c2b93850ebb2d695623f21b9f15e1ac2b20427aa/proof.md) as proved input. In their even-exterior diamond the ratio of the probability of the odd availability event with fixed contour to the probability of the translated even availability event is bounded by
$$
 (1+\lambda)^{-N/4} p^{T-P-Q/2},\qquad p=\lambda/(1+\lambda).
$$
The clockwise chordless contour has $N>40$ steps labeled I or O by which endpoint of successive cut bonds is shared. Here $T,P,Q$ count cyclic OO, OOIOO and IIOOII. The bound decreases for $\lambda\ge4.749$ since $T\le N/2$.

Equal I's turn clockwise by a quarter, equal O's counterclockwise by a quarter and changes go straight. Hence the cyclic II count is $T+4$ by total turning. We can instead assign exponent $1/2$ to **each** equal pair, leaving the penalties unchanged, at global cost $p^{-2}$. This eliminates a drift bias in open words. Cut at any root. Dropping wraparound pair contributions only enlarges the bound. At most four lost P and five lost Q cost at most $p^{-7}$ more. We now work at $4.749$.

## Integer certificate

Run the supplied Python script with NumPy. Bit 0 means I. Forbid triples and the script's words of length at most 39 whose endpoint neighbours the start on the unit medial grid. Such a segment would give a chord. Pruning on a repeated vertex or length plus return distance greater than 40 only reduces the list. The prefix automaton with longest proper suffix failure links records all forbidden endings and the four pattern weights, including overlaps. The first step direction in a test word is immaterial by rotation.

For each surviving transition attach the fourth root of $p^\beta/(1+\lambda)$ where $\beta$ adds $2,2,-4,-2$ at endings OO, II, OOIOO, IIOOII. Product weights give the required linear counts. On forbidden endings attach zero. The script multiplies weights by $D=10^7$ and rounds upwards, checking by exact fourth powers. With $K$ the resulting integer transition matrix, it finds $x>0$ satisfying $Kx<Dx$ in all 5,067,255 rows. The signed 64-bit products and sums fit by the checked bounds $x_i\le10^{11}$ and weights at most $2D$. Floating estimates only propose the rounded integers.

Consequently total word weight of length $N$ is at most $x_0(\max_i (Kx)_i/(Dx_i))^N$ since $x_i\ge1$. There are only $4(4N+1)^2$ possible roots and headings up to this upper bound. Summing with the fixed factor $p^{-9}$ over $N\ge4m$ tends to zero as the test box radius $m$ grows. The reflected limit argument of §6 of [#1367](https://github.com/OpenRSI-Foundation/physics-commons/issues/1367) yields distinct Gibbs measures. This resolves no possible reentrance below the new endpoint.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3 and NumPy. Compare standard output with [check_output.txt](check_output.txt).
