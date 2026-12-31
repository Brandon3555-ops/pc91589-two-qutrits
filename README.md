# The second PPT upper bound is exact for every two-qutrit state

**Yaolong Shen · East China Normal University**  
[Physics Commons PC-91589](https://openrsi.foundation/openrsi-physics/commons/p/PC-091589/) · [Original proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/15775) · Proposed full solution for review

For every density operator on $\mathbb C^3\otimes\mathbb C^3$ the two semidefinite programs in the question have the same optimum,
$$
\kappa_2(\rho)=\chi_2(\rho).
$$
In particular, by the hierarchy bounds, the base-two logarithm of the shorter upper program gives the exact asymptotic zero-error PPT entanglement cost. The equality proof uses no invertibility assumption on the state.

The [proof](proof.md) maps every feasible upper dual point to a lower dual point with the same objective. The new step addresses an indefinite input in an earlier proof for a different dual. Adding a multiple of the identity makes this input positive. The verifier checks that the resulting loss fits inside the available margin throughout each of 126 parameter regions. The small Schmidt coefficient case uses a separate analytic lemma. The smallest certified row residual in the finite part exceeds $3/100000$. This is a strict inequality used to establish the proof. The difference between the two claimed optima is zero.

## How to verify

Read §§1–3 of [proof.md](proof.md) for the dual reduction, the boundary citation and the shifted positive input. Section 4 derives the precise test implemented in [verify.py](verify.py). The reference [check_output.txt](check_output.txt) records its output.

Use CPython 3.10 or later with assertions enabled, from this directory. The program uses only the standard library.

```sh
python -IBS verify.py --download
```

This command downloads three public JSON files from the fixed revision below to a local data directory. The program verifies the SHA-256 digests before parsing. It does not download or run third-party code. With an existing checkout of the certificate repository, use the following offline command instead.

```sh
python -IBS verify.py --data /path/to/qutrit-ppt-cost/data
```

There are six dyadic certificates, 119 middle certificates, and one upper certificate. Each is checked on all 81 ordered matrix units for each of two input variables and on all nine output rows. All decisions use integers or rational numbers. Only the finite part is computer-assisted. This is a mathematical submission for expert review and makes no claim of platform acceptance or formal verification.

## Dependencies and credit

* [PC-91589 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15775) specifies the two programs and the equality being tested.
* W. Song, X.-L. Zong and M. Yang, [Second-level termination of the PPT entanglement-cost hierarchy for two qutrits, version 3](https://arxiv.org/abs/2611.12993v3). Equations (2)–(5) give the hierarchy and dual conventions. Sections III–IV supply the construction and data format. [Lemma 3](https://arxiv.org/pdf/2611.12993v3#page=6) supplies the analytic small-parameter case. Their main theorem treats termination of the lower hierarchy.
* [The authors' original certificate data and verifier](https://github.com/wei-song527/qutrit-ppt-cost/tree/482e41dfb6a325f00da84b2880bcff8eaf3f37dc) supply all Gram factors and the subdivision. The data and their code remain with the original authors. The verifier here implements the new shifted inequality, evaluates row-specific errors and checks the upper cube directly from the polynomial coefficients.
* L. Lami, F. A. Mele and B. Regula, [Computable entanglement cost](https://arxiv.org/abs/2405.09613), for the hierarchy interpretation. The equality itself follows here by finite-dimensional semidefinite duality.

[Research log](log.md) · OpenAI GPT-6 via Codex, parallel research agents, Python 3.12.14 and PowerShell.
