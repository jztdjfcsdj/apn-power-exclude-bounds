# Three-Sidon-set inequalities and APN power bounds

Research archive · v0.1.0 · 13 December 2026

This AI-assisted research manuscript establishes a directed three-set coverage inequality for binary Sidon sets and derives improved uniform exclude-multiplicity bounds for APN power functions, including their CCZ-equivalent graphs. It is a quantitative refinement of the contemporaneous public all-power result of the Davis project, not a claim of priority for the qualitative result or the underlying two-square certificate. The unrestricted APN one-point modification conjecture remains open.

## Manuscript and evidence

- [Manuscript (PDF)](docs/manuscript.pdf) and [LaTeX source](docs/manuscript.tex).
- [Priority and literature correction](docs/PRIORITY_UPDATE_R02.md).
- [Initial audit](docs/REVIEW_v6_R01.md) (its preliminary priority assessment is superseded by the correction above).
- [Exact slack decomposition and follow-up checks](docs/REVIEW_R03.md) (historical report; its proposed Lean workflow has been discontinued and is not included in this archive).
- `scripts/`: numerical checks and their recorded outputs.

## Verification status

Written mathematical proof, AI-assisted review and finite computational cross-checks. The checks cover 139 APN dimension/exponent combinations (dimensions 3–8), 120 general Sidon triples in the initial audit, and 480 general and 112 synchronized triples in the follow-up check. The written argument does not rely on these finite tests. Neither Lean kernel verification nor human peer review is claimed. Originality beyond the explicitly compared sources is not established. The manuscript retains its authorship placeholder; this is a research archive, not a journal submission or a claim of human authorship.

To reproduce the numerical checks using Python 3:

```sh
python -m pip install numpy
python scripts/independent_check.py
python scripts/check_slack.py
```

## Related work

- Mihaila and Thornburgh, *On lower bounds for the distances between APN functions*, DOI: [10.1007/s12095-026-00908-9](https://doi.org/10.1007/s12095-026-00908-9).
- Davis project, [A two-square bound for every APN power](https://itsdavis.com/solved-conjectures/results/dobbertin-exclude-multiplicities/all-powers/), public record [#1722](https://github.com/1337isnot1337/solved-conjectures/issues/1722), 12 December 2026 UTC.
