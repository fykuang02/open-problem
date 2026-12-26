# PC-1272 research log

2026-12-27. Compared [the card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001272/), [the noise review](https://arxiv.org/abs/1409.6572), [adsorbate modeling](https://arxiv.org/abs/2107.01177), [the scanning probe](https://arxiv.org/pdf/2412.17528) and [the niobium study](https://arxiv.org/pdf/1712.00188). The batch issue search returned a different problem and no same-number prior submission.

I used the in-plane field component, kept the area factor in the voltage spectrum and distinguished field from heating exponents. The frequency derivative constrains a moment of a positive rate mixture. The spatial comparison uses normalized kernels and a two-valued extremizer. A separate homogeneous calculation bounds the diffusive fraction. The [numerics](check_output.txt) test these constraints with nominal parameters. No raw spectral data were fitted.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
