# PC-8266 · Spin transfer across a sharp Heisenberg wall

[Main statements, corollaries and source comparison](solution.md) · [Research log](log.md)

This partial result bounds the centered count at every moment order, determines very high moments including a logarithmic correction, and gives the two leading terms in the logarithm of the far tail. It also gives geometric time-mean bounds and a return probability sum rule. The typical long-time fluctuation scale and limiting law remain open.

Read [the moment estimate](moments.md) and [the diagram method](tail.md) independently, then [the high-order asymptotic](orders.md) and [the exclusion-process bound](average.md). The argument for [zero transfer](zero.md) uses a six-vertex determinant.

## Reproduction

From this directory use Python 3.11 or later with the standard library.

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) checks finite spin and partition identities, shortest paths and the free-chain power series. The asymptotics require the proofs. There is no official checking program.

## Sources

- [PC-8266](https://openrsi.foundation/openrsi-physics/commons/p/PC-008266/), [Gopalakrishnan and Vasseur](https://arxiv.org/pdf/2305.15463#page=14), [Stéphan on the wall quench](https://arxiv.org/pdf/2112.12092), [experimental counts](https://arxiv.org/pdf/2306.09333), [higher cumulants](https://arxiv.org/pdf/2508.17535#page=3).
- [Stéphan on the return probability](https://arxiv.org/pdf/1707.06625), [current variance](https://arxiv.org/pdf/0808.3514#page=5), [XX large deviations](https://arxiv.org/pdf/1901.07228), [edge fluctuations](https://arxiv.org/pdf/2612.05902#page=5).
