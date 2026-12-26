# PC-13622 research record

Read Biskup's formulation and Han's finite-graph results. Chose the perturbative target listed in the question. A bound by the maximum Boltzmann ratio grows with inverse temperature, so I used a gradient rather than a spin source and estimated a normalized density. Independently centered changes remove the linear cost before the product is integrated. For deletion the original graph projection and detour resistance control the Gaussian integral.

The numerical script sums all configurations of an asymmetric compact spin law on an odd torus and checks the transfer identity. It also enumerates the Ising states and 256 sign patterns, testing a stricter numerical comparison at the selected deleted edges and the denominator step. The proven deletion estimate includes the factor of Euler's number. I have retained the qualification concerning positivity of the homogeneous Gaussian kernel.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
