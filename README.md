# PC-90302 | A finite-copy converse for W to GHZ distillation

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2891) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Tests](submission/check.py) · [Output](check_output.txt) · [Log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. Research, proof, checks, code and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** On $n$ copies of the three-party W state, a trace-preserving separable channel targeting a GHZ state of local dimension $D$ has squared fidelity at most $3^{n/2}/D$. The ceiling of $\tfrac12\log_2 3$ for the vanishing-error LOCC rate already follows from combining [2] and [3] in the paper. We give a finite-size inequality, a strong converse, optimal product comparisons and extensions to asymmetric states and coherent type classes.

The proof adapts Lemma 8.1 of [4] using nonuniform local reference states. The optimality statement is about that method, not about achievable fidelity. The exact asymptotic LOCC rate remains open here.

## Reproduction

This is a written argument for expert review. No official checker. To run the diagnostics with assertions enabled (Python 3.12.3, NumPy 2.5.5) and generate the paper (Pandoc and TeX Live with newtx and sourcesanspro):

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/check.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

The entropy grid is an exact integer check. The other calculations are finite diagnostics with numerical tolerances. The [separate calibration suite](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/w-to-ghz-locc-distillation-rate/verify.py) from [1] runs without arguments; it is not a verdict on this paper.

[Selected technical events in UTC](trace/actions.jsonl) include searches, development, drafts and computations. Descriptions are edited and outputs excerpted; private information and unrelated work are omitted. Empty output means no retained text. The paper supersedes all drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
