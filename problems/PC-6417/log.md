# PC-6417 research record

I checked the degree-free Gaussian contraction in Pei's preprint and kept its summation argument. Projecting only onto linear cavity fields drops some useful sign information at small degree. The numerical search instead suggested separate diagonal costs for one, three and five incident edges. I replaced the search by exact positive-pivot tests, allowing for scalar quadrature error, and used a heat derivative to cover the intervals between Gaussian test points. The binary case can be checked entirely over the rationals. These sufficient conditions do not locate a transition.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
