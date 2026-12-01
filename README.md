# Sharp dry-spell risk bounds under quota-constrained wet-day corrections

Research note v0.1. Jingkun Zhang (Independent Researcher, ORCID 0009-0002-5055-2527). For a fixed 21-day, 21-member raw precipitation ensemble, two monotone wet-day corrections have identical date and member quotas, daily rainfall distributions and member totals, yet seven-day dry spell probabilities zero and one. Exact endpoints for feasible one-edit schedules reduce to integer-cost assignment; general edit schedules admit two binary optimization formulations. Feasible counts can have gaps, with single-row interval-hitting screening. Direct and exhaustive solver checks corroborate the algorithms. Correction sensitivity, not a confidence interval or empirical forecast evaluation; bounded novelty screen, no peer review.

## Reproduction
Extract the exact versioned ZIP. Python 3 with NumPy, SciPy, SymPy and Matplotlib: run verify.py and make_figure.py; compile main.tex with Tectonic. Verify SHA256SUMS. Results are mathematical constructions with no observed rainfall data. No external peer review. See PRIOR_ART.md and scoped licenses.

Astra supplied the initial construction and arguments; ChatGPT independently checked, refined, and prepared the proof and reproducibility package. AI contributors are not scholarly authors.

## Archived release

[GitHub v0.1](https://github.com/kiritozjk/quota-constrained-dry-spell-risk/releases/tag/v0.1) · [Zenodo DOI](https://doi.org/10.5281/zenodo.24705613)

[Research note PDF](main.pdf) · [Exact reproducibility archive](B07_result_v0.1.zip)

Zenodo outer archive downloaded and independently checked: CRC, recorded MD5 and all 15 Git blob hashes match the immutable v0.1 tag.
