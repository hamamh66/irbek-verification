# IRBEK verification

Habib Hamam · Version 1.1.0 · MIT license · [Zenodo](https://doi.org/10.5281/zenodo.25397731)

This release reproduces the three-equation counterexample, 480 conditional expectations on five systems and Table 1 of *Failure of a conditional error bound and a two-step proof of linear convergence for the IRBEK method*.

## Reproduction

Use Python 3.12.14 and NumPy 2.3.5 in a writable working directory with assertions enabled. Run the executed notebook from top to bottom or use these commands.

    python3 -m pip install -r requirements.txt
    python3 check_example.py
    python3 audit.py
    python3 random_systems.py

Compare the first two outputs with expected.txt and the last with random_expected.txt. The final command and final notebook cell each regenerate runs.csv in the working directory, overwriting any previous copy there. Small differences may arise across linear algebra libraries.

## Table 1

Each configuration uses NumPy default_rng seeds 0 through 49. The entries of A, the generating solution and noise are independent standard normal draws. The noise scale is 0.5. The reference solution is the least-squares fit. Runs start at zero and stop at relative solution error at most 1e-6. A run reaching the 20,000-step limit without satisfying the tolerance raises an error.

| Matrix | Row blocks | Column blocks | Runs with an increase | Median observed factor |
|---|---:|---:|---:|---:|
| 200 × 50 | 4 | 5 | 7/50 | 0.569 |
| 500 × 100 | 8 | 10 | 26/50 | 0.700 |
| 1000 × 200 | 10 | 10 | 16/50 | 0.710 |

In runs.csv, m and n give the matrix shape, k and q give the row and column block counts, and seed identifies the run within a configuration. Increases counts individual steps that raised squared solution error. Count rows with increases above zero to recover 49 runs. The min_delta column records the smallest projected error fraction over effective updates. The mu and bound_coefficient columns give the two-step spectral constant and 1−μ/5. The observed_factor column gives the squared error ratio raised to 2/steps. The final_relative_error column gives the final error norm divided by the least-squares solution norm. The conditional bound includes a separate column perturbation term.

## Reference

The algorithm studied is IRBEK from X.-L. Jiang, C.-C. Xie and K. Zhang, Applied Mathematics Letters 186 (2027), 110175, [doi:10.1016/j.aml.2026.110175](https://doi.org/10.1016/j.aml.2026.110175).

## Software citation

H. Hamam (2026). IRBEK verification: exact counterexample, two-step convergence checks and 150 numerical experiments. Version 1.1.0. Zenodo. https://doi.org/10.5281/zenodo.25397731
