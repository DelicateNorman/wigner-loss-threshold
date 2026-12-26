# Wigner negativity at half transmission

[Research note](proof.pdf) · [Scope and checks](audit.md) · [Development record](log.md)

For a bosonic mode sent through vacuum loss just above half transmission, the output negative volume admits a uniform expansion over all pure inputs. Its leading term depends on the slopes at the zeros of the analytic state function. Does a triangular pattern of zeros give the largest possible coefficient?

![Square and triangular periodic intensities](zeros.png)

## Reproduce

Run **sh run.sh** and compare with [output.txt](output.txt). Tested on Python 3.12.3 with python-flint 0.9.0, mpmath 1.3.0, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Keep Python assertions enabled for diagnostics. Floating optimizers can settle at different local extrema. Rebuild the graphic with **python3 figure.py** and compile **proof.tex** twice with pdflatex and newtx.

## Test a strict violation

Use **python3 verify.py data.json**. The input is a JSON array [precision in bits, product cutoff, roots]. The first two integers must be at least 64 and 1, respectively. Each root is an integer triple [a,b,d] giving (a+ib)/d with d positive. The root list is nonempty and may contain repetitions. Use trusted sizes and limit resources for large degrees. The test computes the score of that polynomial, with no fitted state or extrapolation. For example [192,24,[[1,0,1],[-1,0,1]]] is expected to fail. A successful result gives a strict counterexample subject to the analytic reduction. Rejection includes invalid and inconclusive inputs.

## Attribution

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer shares of 50% each including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with literature, mathematical work, computation, verification, illustration and writing. Original text, figures and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
