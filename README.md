# Where should the scattering screens lie?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) · Equal proposer credit · 26 December 2026

[Research note](proof.pdf) · [Source](proof.tex) · [Screen positions and delay fractions](screens.png)

A positive root defined by a determinant gives the normalized product of mean delay and scintillation bandwidth. This project asks whether the maximizing configuration of at most N independent Gaussian screens on a prescribed interval is unique. The note proves reflection symmetry, uniqueness for several regimes, the unrestricted limit and its approximation order. The general finite-cardinality case remains unresolved.

## Reproduction

In a fresh Python 3.12 environment, install the tested packages and run the checks.

~~~sh
python3 -m pip install sympy==1.14.0 numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
sh run.sh
~~~

- [four.py](four.py) reads [four.json](four.json) and verifies the four-screen benchmark of Section 8 using rational arithmetic. It tests positivity on closed boxes by subdivision, bounds the entire Hessian on the local parameter box and exercises nine negative controls.
- [independent.py](independent.py) computes the four-screen determinant separately from a symbolic matrix. It also verifies the failure of joint convexity in Section 11. These first two programs require only SymPy.
- [screens.py](screens.py) performs 18 numerical searches, with independent coordinates for the gaps and the masses. It checks the means, reconstructed ray slopes, one-sided stationarity identities and reversal symmetry. The general numerical examples do not certify global optimality.

The [reference output](output.txt) was generated with a single OpenBLAS thread. Floating-point last digits can vary. The image and paper are included. Optional rebuilds use **python3 -B figure.py** and **latexmk -pdf proof.tex** with a TeX installation including newtx.

See the [audit](audit.md) and the [development record](log.md) for checks and limits. Materials released under CC BY 4.0.
