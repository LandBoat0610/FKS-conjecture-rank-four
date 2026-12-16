# The Füredi–Kahn–Seymour Conjecture at Rank Four and for Two Edge Sizes

**Author:** Zhou Xinyi (Nanjing University)

## Overview

This repository contains a research preprint on the Füredi–Kahn–Seymour (FKS) conjecture for weighted non-uniform hypergraph matching.

The conjecture was proposed in 1993. Its uniform case is known, and Bansal and Harris established the rank-three case.

## Main Results

- A proof of the FKS conjecture for hypergraphs of rank at most four.
- Results for several infinite families of hypergraphs with two distinct edge sizes.
- An exchange inequality for studying minimum counterexamples.
- Exact rational verification of inequalities used in the proofs.

The unrestricted FKS conjecture remains open.

## Files

- `FKS_Zhou_Xinyi.pdf`: Research preprint.
- `FKS_Zhou_Xinyi.tex`: LaTeX source.
- `verify_rank4.py`: Verification of rank-four inequalities.
- `verify_pairs.py`: Verification of two-edge-size inequalities.

## Reproducibility

Python 3.10 or later is required. No third-party dependencies are needed.

```bash
python verify_rank4.py
python verify_pairs.py
```

## Status and Use of AI

This preprint has not undergone peer review. OpenAI Codex assisted with checking proof steps and references, editing the English text, and revising and testing the verification code for this version.

Feedback and independent verification are welcome.
