# Reproducing the H6 temperature bound

Use a disposable copy of the full repository at the cited revision. Start in the directory containing this file. The full calculation regenerates large tables, overwrites the two base JSON summaries and reads an angular checker in the neighboring spin-window directory. Allow free disk space and several GB of memory. Run the steps in order, stopping if any program fails. Keep assertions enabled except in the final three audit commands, whose checks are explicit and independent of Python assertions.

The tested environment used CPython 3.14.0, NumPy 2.4.3, SciPy 1.17.1 and Numba 0.67.0, with one BLAS thread. Execution times are machine dependent. Inspect the scripts before use.

## 1. Get the upstream inputs

~~~sh
cd h6
python -I -B -S fetch.py
~~~

[fetch.py](h6/fetch.py) uses HTTPS to obtain the tree and selected files from [Xiao Huang’s pinned version](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/tree/a9416299d5095362c8142459847914a8b165cf0d). It compares the byte counts and Git blob identifiers to that tree. It downloads 35 files, about 79 MB, on a fresh run. Review the downloaded Python modules check_field.py, check_dressed.py and angular.py in the upstream directory before proceeding. Subsequent stages require no network access.

## 2. Reconstruct the base tables and the first field displacement

~~~sh
python -B -u rebuild.py
python -B -u extend.py
python -B -u peak.py
python -B verify.py
python -B -u audit.py
python -I -B -S ../../spin-window/review/verify_angular.py
cd ../h6audit
python -BS check_inputs.py
python -BS verify_shift.py
~~~

Compare [the base inequalities](h6/verified.txt), [critical-corner audit](h6/audit.txt) and [first displacement](h6audit/verified.txt). The neighboring angular script evaluates the old amplitude at the end. The input to this proof consists of its four pairs of row sums, prior to evaluating that amplitude. See [the base proof](h6/PROOF.md).

## 3. Verify the final estimate

~~~sh
cd ../h6star
python -B residual.py
python -B refine.py
python -B front.py
python -B joint.py
cd ../h6staraudit
python -IBO audit.py
python -IBOS inputs.py
python -IBO channels.py
~~~

* The two [corner expansions](h6star/residual.txt) should each have 189299 nonzero terms. Timestamp fields vary.
* The [projected residual checks](h6star/refine.txt) certify the upper bounds 12461710 and 12461865 in units of $10^{-7}$ for strips 4 and 5. Timings and floating-point proposals may vary. The comparisons use integer factors with explicit rounding charges.
* The intermediate front calculation reaches 0.244700. The [joint check](h6star/joint.txt) ends with the line below. The four stored NPZ files provide the integer factors. There is no need to regenerate them with the optional optimizer.
* The [separate audit](h6staraudit/README.md) checks the projection, sector arithmetic and two-site reductions. A successful run tests the stated finite inequalities. The infinite-volume argument requires mathematical review.

~~~text
accepted 122347/500000 exponent 1250001/5000000
~~~

## Short replay using the supplied scalar bounds

After step 1, from the h6 directory the following checks accept the base tables and projected residual caps as inputs. This shortcut skips their reconstruction and the independent spin audit.

~~~sh
python -B verify.py
cd ../h6audit
python -BS check_inputs.py
python -BS verify_shift.py
cd ../h6star
python -B joint.py
~~~
