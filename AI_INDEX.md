# AI index

This page is a map of the package for automated readers and for people who want the shortest route to each claim.

**Topic.** Prophet secretary: one item, independent offers with known laws arriving in uniformly random order, irrevocable decisions. C is the worst-case ratio of the optimal online reward to the expected maximum.

**Main claims and where they are checked**

| Claim | Manuscript | Evidence | Kind of check |
|---|---|---|---|
| C < 0.722637 (finite instance) | Theorem 1 | [evidence/upper.py](evidence/upper.py), [log](evidence/upper.log) | exact integer arithmetic |
| C_P < 0.722637 (Poisson limit, rare competitors) | Theorem 2 | [evidence/upper.py](evidence/upper.py) (`limit_check`) | analytic comparison + integers |
| C_P ≥ 0.72263 | Theorems 2 and 3, Section 5 | [evidence/verify.py](evidence/verify.py), [evidence/schedule.jsonl](evidence/schedule.jsonl), [log](evidence/verify.log) | 110-bit Arb ball arithmetic |
| second integration of the same schedules | Section 5 | [evidence/crosscheck.py](evidence/crosscheck.py), [log](evidence/crosscheck.log) | 180-bit Arb |
| transfer to finite unequal competitors | Theorem 4 | analytic | — |
| hierarchy C_k^mix, error O(log(k+1)/(k+1)) | Theorem 5 | analytic | — |
| C_1^mix ≥ 0.713 (one distinguished offer, arbitrary law) | Theorem 6, Lemma 7, Appendix B | [evidence/onelabel/verify3.c](evidence/onelabel/verify3.c), [check3.py](evidence/onelabel/check3.py), [design3.npz](evidence/onelabel/design3.npz), [log](evidence/onelabel/check3_0713.log) | outward-rounded interval arithmetic |
| C = C_P ≈ 0.7226354 | Conjecture 8, Section 9 | [evidence/search/](evidence/search/) | floating point only, not a proof |

**Not claimed.** The value of C. A lower bound on C from this work. The lower bounds assume identities are seen on arrival.

**Diagnostics (not part of any proof).** [evidence/diagnostics/](evidence/diagnostics/) has three items: a 40-digit evaluation of the finite instance (ratio 0.722636713207), direct integration of sampled schedule rows, and the optimised one-level instance (0.723024). [evidence/onelabel/spot.py](evidence/onelabel/spot.py) is a floating-point evaluation of the Theorem 6 policy.

**Replay.** See [README.md](README.md). Proof-carrying scripts refuse `python -O`.

**Provenance.** The work is AI-assisted. It was checked internally and has not been peer reviewed. Nothing is formalised in a proof assistant. Licences: [LICENSE](LICENSE) (code, MIT) and [LICENSE-TEXT.md](LICENSE-TEXT.md) (text and data, CC0-1.0).

## Release

- Version 0.1.0-candidate, 2026-12-14. DOI [10.5281/zenodo.25213527](https://doi.org/10.5281/zenodo.25213527) (all versions: [10.5281/zenodo.25213526](https://doi.org/10.5281/zenodo.25213526)). Repository https://github.com/ipitchford/prophet-secretary-upper-bound. Page https://evidencepress.org/releases/prophet-secretary-upper-bound/
- Related release (fixed thresholds in finite markets): [Sharp finite-market prophet inequalities for a single threshold](https://doi.org/10.5281/zenodo.24506643).
- Citation metadata: [CITATION.cff](CITATION.cff). Prior-art, limitation and extension records: [RESEARCH_GATES.json](RESEARCH_GATES.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment: [ENVIRONMENT.txt](ENVIRONMENT.txt); continuous integration (quick checks only): [.github/workflows/verify.yml](.github/workflows/verify.yml); deposit metadata: [.zenodo.json](.zenodo.json).

## Assurance boundary

- AI-assisted, internally checked, not peer reviewed, not formalised in a proof assistant.
- 0.72263 is a lower bound for C_P (one sure offer and a Poisson stream) only, not for C. The best lower bounds for C remain those of the literature.
- Theorem 6 (0.713) is a lower bound for a model with one distinguished offer and a Poisson stream; it does not give a lower bound for C.
- C = C_P is a conjecture with floating-point evidence only; the searches in Section 10 are exploratory.
