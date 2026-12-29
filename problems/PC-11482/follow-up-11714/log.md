# PC-11482 · Record of the finite-volume test

29 December 2026. Feng-Yuan Kuang used OpenAI GPT-6 via Codex and Python 3.14 with NumPy 2.4.3 and Numba 0.67.0. This is a summary and the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714#issuecomment-8171892357) motivated the choice of model and temperatures.

1. Switched from the gauge-removable stack to iid binary couplings on a fixed cubic torus. Used distinct outside completions to estimate the squared conditional mean. The periodic multigraph enumeration and energy consistency checks in [ea.py](ea.py) passed.
2. Generated two sizes at 14 inverse temperatures. The coarse ladder had a small exchange acceptance on side 8. [replicate.py](replicate.py) retains the same samples and increases the number of temperatures, with new thermal seeds. Both runs are retained.
3. [summarize.py](summarize.py) checks the ordered-pair formula against explicit completion pairs and resamples inner-disorder blocks. It reports the two endpoints, middle separation, thermal splits and uncertainty. No significant temperature dependence is inferred and no asymptotic law is claimed.
