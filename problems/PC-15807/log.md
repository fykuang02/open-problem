# PC-15807 research record

2026-12-26. I compared the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015807/) to [Question 1 of Cirac et al.](https://arxiv.org/pdf/1903.09439#page=10), [#8578](https://github.com/OpenRSI-Foundation/physics-commons/issues/8578) and its [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/b65f9061418493392362b8b1ac13cef8352cf5dd/pc-15807-square-parent-range/proof.md). I checked the [Ising PEPS reference](https://arxiv.org/abs/2609.27993) and the opening two pages of [Kang's edge-model manuscript](https://raw.githubusercontent.com/d3741141-arch/m7-peps-gap-bounds/76ce65d692310e4f84e369baed511174b8ff6e61/paper/manuscript.pdf). I used the classical gap facts recorded by [Lubetzky and Sly](https://arxiv.org/abs/1001.1613) and [their work on periodic dynamics](https://arxiv.org/abs/0909.4320).

The challenge was to exhibit an exact phase boundary for canonical square parents at arbitrary injectivity length. A word shift gives that length at fixed physical dimension. An edge-weight mapping alone would need a new mixing theorem for a multispin model. I instead compared both spin layers to the same decorated model by conditional variance. The [script](check.py) checks finite word histories, disconnected torus components, the decoration identity and the projected heat-bath matrix. See [output](check_output.txt). The large-volume comparison is proved in the [text](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
