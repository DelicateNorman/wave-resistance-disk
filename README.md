# Wave resistance of an optimized circular footprint

The sharp exponential decay rate of the least drag is the open target. Read [proof.pdf](proof.pdf) for the statement, normalization, proposed partial theorem and proof. The radial exponent equals one. The unrestricted exponent is at least 500/373 and below 733/200.

## Reproduce

Tested in a Python 3.12.3 environment with python-flint 0.9.0, NumPy 2.5.5 and mpmath 1.3.0.

    sh run.sh

Compare with [output.txt](output.txt). The [proof checker for numerical inequalities](verify.py) runs with Python and python-flint alone. [Independent diagnostics](independent.py) use NumPy and mpmath. They are separate from the acceptance test.

## Try a certificate

    python3 -B verify.py widths.json

The input is a nonempty JSON array of strictly increasing index and weight pairs. Both entries are integers. The index lies from 1 to 96, and the weight from 1 to 10000000. Index i with weight n means length 10001 n / 10^11. Indices through 32 select longitudinal factors with band endpoint 1+i/32. Remaining indices give transverse factors reaching saturation at longitudinal frequency i/32.

The checker evaluates a sufficient test at fixed radius 373/500. It covers 3200 frequency intervals, the infinite tail and 33 angular moment inequalities. It also verifies the simple two-band baseline and the strip estimate. Every acceptance inequality must hold strictly by ball arithmetic. A different design may be valid even when this certificate format rejects it. No code here verifies the analytic proofs automatically or supplies the unknown sharp constant.

## Rebuild the illustration and note

The [plot](bands.png) is included. To regenerate with Matplotlib 3.11.2 and compile with TeX Live, run

    python3 -B figure.py
    pdflatex -halt-on-error proof.tex && pdflatex -halt-on-error proof.tex

The [audit](audit.md) separates the proof from diagnostics. The [development record](log.md) describes the selected [technical excerpts](actions.jsonl).

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
