# A common random threshold for graph-state pairability with unequal edge probabilities

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Paper](proof.pdf) · [Proof source](submission/proof.md) · [Research log](log.md) · [Selected technical record](trace/actions.jsonl) · [PC-90328](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90328)

Consider a graph on n labelled vertices, with all edges independent and with individual probabilities between η and 1−η. When η n^(1/4) tends to infinity, the first-order threshold for producing all labelled graphs on each t-set is t ≈ √(2 log₂(3) n). It is the same for realizing all pairings on all even t-sets. The fixed-target obstruction needs only η√n/log n tending to infinity for t of order √n. The paper states exact asymptotic quantifiers and separate upper bounds on failure and success probabilities.

This extends [Titov's fair-edge result](https://github.com/OpenRSI-Foundation/physics-commons/issues/3282) and the [square-block review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3328). Our [earlier fair-edge matching window](https://github.com/OpenRSI-Foundation/physics-commons/issues/3305) is more precise in that specialization. The main deterministic quasi-linear construction question remains open.

## Checks

There is no official checking program for the asymptotic statement. The mathematical argument is in the paper. All three auxiliary programs are self-contained and use Python 3.12.3, standard library only. From the repository root:

```sh
python3 -I -B submission/pencil.py
python3 -I -B submission/polar.py
python3 -I -B submission/groups.py
```

Compare [check_output.txt](check_output.txt). The programs enumerate rank examples and a biased conditional Fourier transform, compare direct stabilizer projection with a singular Schur reduction, and stress spanning weights and group costs. The full-product rank failures are counterexamples to a stronger statement deliberately tested; the triangular lower bound always passes. To rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) was used for research, proof, verification, code and writing. Text and data CC BY 4.0; code Apache-2.0.
