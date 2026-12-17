# IRBEK verification

Run Python 3 without optimization so that assertions are enabled.

- Run `python3 check_example.py` for the exact calculation. Only the Python standard library is used.
- Run `python3 audit.py` with NumPy installed to enumerate conditional two-step transitions on five test systems. The initial errors use seed 1729. The tests are numerical illustrations of the inequality.
- The Jupyter notebook contains both checks and the execution results.

The example fixes the first column and initial centroid U when demonstrating the conditional contradiction. The script also averages over both centroids. The article's proof is self-contained and uses no external dataset.

## Reproduction

Tested with Python 3.12.14 and NumPy 2.3.5. In an isolated environment run

```sh
python3 -m pip install -r requirements.txt
python3 check_example.py
python3 audit.py
```

Compare with [expected.txt](expected.txt). The squared error doubles for the specified initialization. Uniformly averaging the two starting centroids for that column order gives 5/4. This distinction is essential when interpreting the conditional estimate. The numerical audit tests 480 conditional expectations by summing over pairs of row draws.

## Reference

The algorithm studied is IRBEK from X.-L. Jiang, C.-C. Xie and K. Zhang, Applied Mathematics Letters 186 (2027), 110175, [doi:10.1016/j.aml.2026.110175](https://doi.org/10.1016/j.aml.2026.110175).

## Software citation

H. Hamam (2026). IRBEK verification: exact counterexample and two-step convergence checks. Version 1.0.0. MIT license. See CITATION.cff.
