# Release replay

Date: 14 December 2026. Machine: macOS on Apple silicon, one thread (OMP, OpenBLAS, MKL, vecLib, NumExpr and FLINT
thread variables set to 1). Interpreter: uv 0.10.4 resolving CPython 3.12.11 with python-flint 0.9.0 and numpy 2.2.6,
PYTHONOPTIMIZE unset.

The approved candidate (60 files) was zipped and extracted afresh; `SHA256SUMS` passed before the run and the extracted
tree was byte-identical afterwards.

| Command (from `evidence/`) | Result | Time |
|---|---|---|
| `upper.py` | output equals `upper.log` byte for byte | 28 s |
| `verify.py` | output equals `verify.log` byte for byte (`PASS 2282 intervals 456400 quadratics`) | 2 s |
| `crosscheck.py` | output equals `crosscheck.log` byte for byte | 3 s |
| `python -O` on each of the three | refused (`Requires assertions`) | |

Negative controls, each on a separate extracted copy:

* `upper.py` asked to show C < 0.722636 instead of 0.722637 (the constant 7226370 in the final comparison of `check`
  replaced by 7226360): fails with `AssertionError`.
* `verify.py` asked for the guarantee 0.72264 instead of 0.72263: fails with `AssertionError` at the base test.

`manuscript.tex` was rebuilt with pdfLaTeX (three passes, `-halt-on-error`) on a separate copy; the text of the rebuilt
PDF equals the text of the approved PDF (17 pages). The release version and DOI line was then added under the author
line, and the PDF rebuilt; nothing else in the paper changed.

Not rerun at release: `onelabel/check3.py` (Theorem 6; 756 s and 1.6 GB). It was run on these exact source bytes before
release; `check3_0713.log` records the hashes of `design3.npz`, `verify3.c`, `check3.py` and the compiled library, and
prints PASS. The diagnostics, the searches and the LP scripts are not part of any proof and were not rerun.
