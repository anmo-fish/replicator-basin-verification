# Replicator basin probabilities — verification code

This repository accompanies Daisuke Hirota’s [*When Basin Probabilities Become Noncomputable in Replicator Dynamics* (English PDF)](paper.pdf). The scripts reproduce selected finite calculations in Appendices C–E, indexed in Appendix F.

## Run the checks

Run these commands from the repository root using Python 3.11.

```sh
python -m pip install -r requirements.txt
python run_checks.py
```

All seven scripts should pass. The three-row column check prints an upper bound of `1,263,137,344,014,758,062,545,435,428`.

| Paper | Checks |
| --- | --- |
| Appendix C | Three-row return map, branch separation, steering derivatives, and the column bound |
| Appendix D | Terminal payoff comparisons for the 32 × 32 and 33 × 33 constructions, and the carrier comparisons for the unique-equilibrium construction |
| Appendix E | Clock margins, sampled prefix and window examples, and terminal inequalities for multiplicative weights |

The column-bound check uses the 18,741 compiled transition labels in [`controller_transitions.json`](data/controller_transitions.json). Appendix C describes how the controller is built from Korec’s universal register machine using Morita’s reversible-machine constructions.

## Regenerate Figure 1

```sh
python -m pip install -r requirements-figure.txt
python figures/make_proof_figure.py
```

The figure is written to `figures/proof-figure.pdf`.

## Code provenance

The verification and figure-generation scripts were written with OpenAI Codex. The author reviewed all seven verification scripts and the figure-generation script.
