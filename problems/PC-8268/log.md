# PC-8268 · Research log

26 December 2026, UTC+8.

- 05:56–06:01. Read the equilibrium question, examined the exchange normalization and looked up the explicit Ishimori soliton. Differentiated the total energy current by grouping bond pairs. A direct second moment diverges at the Gibbs weight in this problem. A sharp bond cutoff also differentiates badly when two adjacent bonds nearly reverse.
- 06:53–06:55. Resumed with a logarithmic transition region for the current and a separate derivative cutoff. Computed the common-bond covariance and checked the leading coefficient at two quadrature orders. Ran `python -B -I -X utf8 check.py`. The bulk loss coefficient at exchange 0.5 was 0.2853241452. See [output](check_output.txt).
- 06:55–06:56. Used the relative gradient energy to remove the unsuppressed difference growth in the isolated-soliton estimate. Numerically checked the time convention for moving and stationary profiles. Kept thermal lifetime claims separate from the polarized-background comparison.

[Selected public tool records](trace/selected.jsonl)
