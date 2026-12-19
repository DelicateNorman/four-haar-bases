# Four Haar bases lose uniform stability

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal problem proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC. The open question is due to Liehr, Omer, Pineau and Taylor [1].

[Proof for review](proof.pdf) · [source](proof.md) · [research log with references](log.md) · [32 selected research tool events](trace.jsonl)

How many settings are needed for stable pure-state tomography on a nonatomic configuration space? The minimum is 3, 4 or 5. We give partial results: instability of four independent Haar bases as dimension grows, transfer to typical one-vector limits, and an obstruction for groups of settings with simultaneous concentration. **Specially designed triples and quartets remain open here.**

![Finite experiments with four settings](rounds.png)

## Reproduction

CPython 3.12.3, NumPy 2.5.5, SciPy 1.18.1. Use one BLAS thread to avoid oversubscription.

```sh
OPENBLAS_NUM_THREADS=1 python -B verify.py
OPENBLAS_NUM_THREADS=1 python -B audit.py
```

- [Sample diagnostics](check_output.txt). Scalar moments, orthonormal image columns built sequentially, errors for one orthogonal pair in each dimension. The code only needs output columns; the matching input directions exist by the sampling rules in the note.
- [Cross-checks](audit_output.txt). Radial quadrature instead of the moment formulas, and an experiment using four explicit 512 by 512 complex unitary matrices. This second implementation shares the scalar correction routine and sign extraction with the first. It checks the inputs and all output arrays directly and rejects four mutations.
- These are floating-point checks, not probabilistic certificates. The proof does not rely on computed constants or seeds. In particular, the asymptotic bound is for fixed rounds as dimension grows. Check the sampling history in §7, cross correlations in §5, limit approximation in §§10–11 and the deterministic concentration obstruction independently.

To rebuild the plot and PDF, use Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
