# PC-90703 research record

I checked the role of periodic harmonic surfaces in the cited discussion of the random-field XY problem. I used the exact stationary equation with the tangent projection instead. Applying the inverse Laplacian directly loses a power of box size on first-order noise. Subtracting the projected free field recovers a bound on the small branch. I checked global minimality separately because local invertibility alone would not exclude a second lower minimum.

For the coefficient check I integrated a Cartesian expansion on three pinned-chain sites using product Gaussian quadrature exact through degree five in every variable. I compared it with the angle formula and also tested the product rule and global energy identity on a nonuniform stationary field in five dimensions. These checks test algebra and normalization. Neither tests the existence of a magnetized phase at fixed disorder.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
