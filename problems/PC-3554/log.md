# PC-3554 research record

I compared the original normalization and Pei's short-list argument. Using a list selected from the observed ball directly in the global maximum would invalidate the derivative estimate. Clipping the Gaussian score first forces localization while preserving all gauge transformations. The argument compares first Gaussian coefficients only after fixing the observed ball. The final variance estimate uses a maximum over all test configurations so its distance function stays Lipschitz as the original optimizer changes.

The check uses a free chain with seven corridors. A min-plus calculation over individual edges verifies all sector distances independently of the weakest-edge formula. The probes check clipping, parity covariance, the overlap identity and the distance penalty. This finite graph tests the selection mechanism only.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
