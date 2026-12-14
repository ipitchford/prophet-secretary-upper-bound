# A sharper upper bound for prophet secretary and a near-exact value for one sure offer

Start with `manuscript.pdf` (source `manuscript.tex`, figures `fig_bounds.pdf`, `fig_schedule.pdf`).

Version 0.1.0-candidate. DOI [10.5281/zenodo.25213527](https://doi.org/10.5281/zenodo.25213527) (all versions: [10.5281/zenodo.25213526](https://doi.org/10.5281/zenodo.25213526)). Repository https://github.com/ipitchford/prophet-secretary-upper-bound. Page https://evidencepress.org/releases/prophet-secretary-upper-bound/

## The question

Offers for one item arrive in uniformly random order. Their distributions are known and independent, and each offer must be accepted or refused on the spot. The prophet secretary constant C is the worst-case ratio between the best online policy's expected reward and the expected maximum offer. Before this work the published bounds were roughly 0.688 ≤ C < 0.7235.

## Results

* **Upper bound (Theorem 1).** One sure offer at 0.82221 and 250,000 identical rare competitors, each with 32 intermediate payoff levels and a tiny jackpot, give C < 0.722637. The proof is an exact integer computation. The previous best published upper bound is 0.72349 (Giambartolomei, Mallmann-Trenn and Saona, arXiv:2304.04024).
* **The one-sure-offer family is pinned down to 7 × 10⁻⁶ (Theorem 2).** With one sure offer and individually rare competitors (equivalently, a sure offer and a Poisson stream), the worst-case ratio C_P satisfies 0.72263 ≤ C_P < 0.722637. The lower bound is an explicit two-state schedule, verified with 110-bit interval arithmetic. This is a statement about that family only. It is not a lower bound on C.
* **Tools (Theorems 3–5).** Theorem 3 is a necessary and sufficient two-state schedule test. Theorem 4 transfers a schedule to finite unequal competitors with loss factor (1 − e^−δ)/δ. Theorem 5 is a hierarchy C_k^mix with error O(log(k+1)/(k+1)).
* **One distinguished offer with an arbitrary law (Theorem 6, Lemma 7).** A policy that first draws one sample of that offer guarantees 0.713. The check now uses outward-rounded interval arithmetic (`evidence/onelabel/verify3.c`); see below.
* **Conjecture 8.** C = C_P ≈ 0.7226354. This rests on floating-point evidence only.

## Status

The research, code and checks are AI-assisted. The analytic proofs were checked internally, and the computer-assisted parts can be replayed with the commands below. The work has not been peer reviewed, and nothing is formalised in a proof assistant.

## Replaying the certificates

Plain `python3` may be unavailable or differ by platform. The commands below use `uv` with pinned packages. Any Python ≥ 3.10 with the listed packages works the same way. All proof-carrying scripts refuse to run under `python -O`, because their assertions carry the proof. Times were measured with one thread on an Apple-silicon Mac.

```sh
cd evidence
PY="uv run --no-project --python 3.12 --with python-flint==0.9.0 --with numpy==2.2.6 python3 -I"
$PY upper.py        # Theorems 1 and 2 (upper half): integer arithmetic, about 30–40 s; compare upper.log
$PY verify.py       # Theorem 2 (lower half): 110-bit Arb balls, 2,282 rows, about 4 s; compare verify.log
$PY crosscheck.py   # second integration at 180 bits, about 4 s; compare crosscheck.log
```

Theorem 6, from `evidence/onelabel/` (C compiler, NumPy, about 1.6 GB of memory, about 13 to 19 minutes per constant on one core):

```sh
cd onelabel
$PY check3.py design3.npz 713 1000      # must print PASS; compare check3_0713.log
$PY check3.py design3.npz 7138 10000    # prints FAIL (128 negative sums): the table cannot certify 0.7138; compare check3_07138.log
```

`check3.py` always rebuilds `libverify3.so` from `verify3.c` with `cc -O2 -ffp-contract=off -fno-fast-math -shared -fPIC verify3.c -o libverify3.so -lm`. It records the hashes of the source, the driver and the library, and the compiler version, in its first two output lines (the library hash and compiler line depend on the machine; the result lines that follow should match). `-ffp-contract=off` matters, because the interval arithmetic assumes each operation is rounded separately. Elapsed time goes to standard error.

## What each file is

* `evidence/upper.py`: integer upper bounds for the finite instance (`check`) and the limiting comparison (`limit_check`).
* `evidence/verify.py`, `evidence/schedule.jsonl`: the Poisson lower-bound certificate and its rational schedules (integers only).
* `evidence/crosscheck.py`: an independent integration of the same schedules. It shares the schedule, the clipping step and Theorem 3 with `verify.py`.
* `evidence/onelabel/verify3.c`, `check3.py`, `design3.npz`: the outward-rounded check of Theorem 6 and the tabulated policy (specified in Appendix B of the manuscript).
* `evidence/onelabel/verify2.c`, `check.py`, `check.log`: the earlier binary64 check of the same table, kept for comparison. Its log comes from the bundle version of the code. Since then only a comment, an OpenMP include guard and an `-O` guard were added. It needs about 2.8 GB.
* `evidence/onelabel/spot.py`, `ev.c`: a floating-point evaluation of the policy at random pairs of ranks (diagnostic). In this release `spot.py` uses the first node below the first node, as the policy does, and its log was regenerated.
* `evidence/onelabel/design2.py`, `redo_inf.py`, `add_nodes.py`, `lp2.py`, `design_notes.txt`: the linear programmes that proposed the table (SciPy with HiGHS, about 25 minutes). They are not part of the proof.
* `evidence/generate.py`, `policy.py`, `fcheck.py`: the heuristic construction of `schedule.jsonl` (about 25 minutes). It is not part of the proof.
* `evidence/search/`: the exact limiting solver for several labelled offers and the floating-point searches behind Section 9 (exploratory).
* `evidence/diagnostics/`: independent floating-point diagnostics (40-digit evaluation of the finite instance, direct integration of sampled schedule rows), the optimised one-level instance, and the figure script.

## Licences

Text and data: CC0-1.0 (`LICENSE-TEXT.md`). Original code: MIT (`LICENSE`).
