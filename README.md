# Choosing the path of a rope on a rough cylinder

[Read the note](proof.pdf) for the question, partial results and an exact reduction to two endpoint parameters. Rebuild [proof.tex](proof.tex) with two passes of pdflatex using [winding.png](winding.png).

The question concerns the static tension ratio at fixed axial rise and azimuthal wrap. The proposed cutoff in mean slope is about 0.883616. We offer proofs of failure below the cutoff and success at sufficiently high slopes. The interval between these regimes remains to be decided.

## Reproduction

In this directory run

    sh run.sh
    python3 -B figure.py

Compare the first command with [output.txt](output.txt). The second regenerates the figure. We used Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0 and Matplotlib 3.11.2.

* [verify.py](verify.py) needs only python-flint beyond the standard library. It checks [witness.json](witness.json) using ball arithmetic and rejects ten invalid variants. The witness is below the proposed cutoff, so it demonstrates the need for a slope restriction. Run python3 -B verify.py path-to-file.json to check another test path.
* [period.py](period.py) computes the two-parameter transit integrals and samples a section at the proposed cutoff. It needs NumPy and SciPy.
* [independent.py](independent.py) checks the contact geometry, integrates the Hamiltonian system separately and recomputes the fourth order identity. It also needs SymPy.
* [figure.py](figure.py) uses NumPy and Matplotlib. Only the indicated test point has a ball-arithmetic certificate. Curves and sampled transits are illustrative.
* [audit.md](audit.md), [log.md](log.md) and [actions.jsonl](actions.jsonl) describe the checks and selected development steps.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
