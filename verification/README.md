# Sharp minimax error for pass@N extrapolation

Wonho Kim  
Pohang University of Science and Technology (POSTECH)  
huwinaro@postech.ac.kr

## Reading the paper

Two populations yield exactly the same distribution of 16-attempt failure counts. Their pass@1000 probabilities differ by 50.86 percentage points. At a known count law, 58 attempts are necessary and sufficient for worst-case ambiguity of at most one percentage point.

These are constructed probability laws with conditionally independent attempts. This paper uses no observations of deployed models. An exactly known count law gives one percentage point of worst-case absolute error at depth 53. With 128 tasks and 256 attempts per task the manuscript strengthens a previous population error lower bound from 0.00790706 to over 0.0511 and obtains the latter bound for fixed tasks. See Section B.14.

## Verification

Python 3.12 with its standard library for all verification. Optional proposal generation uses mpmath.

Run the following commands in this directory after extraction. The second command also covers the first set of checks. The larger integer computations can take tens of minutes.

    python3 replicate.py
    python3 replicate.py --full

Use an ordinary interpreter with assertions enabled. Work from a writable copy. Check SHA256SUMS before generating new outputs. On macOS use `shasum -a 256 -c SHA256SUMS`. On Linux use `sha256sum -c SHA256SUMS`.

Appendix A is checked by hankel.py. For Appendix B the short run tests seven settings and expands the two 16-attempt laws. Both runs verify eight bounds for finite task counts with sample_floor.py. The full run checks 259 rational pairs and the matching polynomial upper certificates, then recomputes the six CSV tables, including the two figures' source data. The full run also certifies each of the eight task counts by direct binomial powers and Hellinger affinity in affinity.py. Files grid.py and grid_second.py check the seven product bounds in Sections B.14 and B.15. See finite/README.md for the order of the individual commands and the separate proposal stage.

Verification tests the supplied finite data and computations. Mathematical proofs, scope and priority require separate expert assessment.

## Article source

The editable source is paper.tex. Keep the figures alongside it. Use a standard LaTeX distribution with the packages listed in its preamble. To process cross-references, run `pdflatex paper.tex` twice in this directory. The distributed PDF was independently typeset from the same text and formulas. Pagination can differ. The LaTeX export was checked structurally and has not been compiled here.

The matching file is Kim_Pass_at_N.pdf (36 pages). Its SHA-256 digest is `d509b8706464a225f241002bc314080495ae8a6eadb6b5c24da4af1110bcb04b`.
