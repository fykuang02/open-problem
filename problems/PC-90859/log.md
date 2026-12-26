# PC-90859 research record

2026-12-27. I read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090859/) and checked the scope of the [hard-sphere variational calculation](https://arxiv.org/abs/1203.2521), [perturbative comparison](https://arxiv.org/abs/2407.14137), [Lieb–Seiringer–Solovej dilute limit](https://arxiv.org/abs/math-ph/0412080) and [Slater–Jastrow upper bound](https://arxiv.org/pdf/2301.08005). No earlier solution under this number was found in the supplied search.

I looked for a rigorous numerical range using only inequalities with explicit constants. In the exchange expansion two distinct tagged particles cost a volume factor. A preliminary attempt at a volume-independent comparison failed at this term. The final argument keeps the factor and tiles finite Dirichlet blocks instead. Exact density moments for the selected occupied sine modes help bound this term without a large pointwise loss.

The [code](check.py) evaluates the shell sums and certifies the normalization and polarization margins by rational inequalities. See [output](check_output.txt) and [proof](README.md). The result excludes saturation on a subinterval. It does not prove zero spontaneous magnetization.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
