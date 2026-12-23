# Sharp minimax error for pass@N extrapolation

**Wonho Kim** · Pohang University of Science and Technology (POSTECH)  
[**Interactive demo**](https://huwinaro.github.io/pass-at-n-extrapolation/#demo) · [Zenodo preprint](https://doi.org/10.5281/zenodo.25556987) · [Paper](Kim_Pass_at_N.pdf) · [Verification archive](Kim_Pass_at_N_supplement.zip) · [Source](verification/paper.tex) · [BibTeX](reference.bib)

**How much can 16 attempts tell us about 1,000?** Two explicit populations give exactly the same probability for every possible count of failures in 16 attempts. Yet their pass@1000 values are **35.89%** and **86.75%**. [Check all 17 equalities in your browser](https://huwinaro.github.io/pass-at-n-extrapolation/#verify) by selecting **Verify the two laws**. The calculation uses exact integers. To run it offline, download the repository and open [index.html](index.html).

The question concerns what a benchmark can identify. For a task with per-attempt failure probability *p*, fresh attempts are conditionally independent. We observe one failure count per task and want to estimate the mean of 1 − *p*ᴺ. All examples use constructed distributions. The paper contains no measurements of deployed models.

## Finite benchmarks

At 500 million tasks with 128 attempts each, every count-based estimator still has worst-case expected absolute error above one percentage point for pass@1000. The allocation matters. This is a worst-case statement under the model, with no prediction about the actual error on a particular benchmark.

The four comparisons below use the same budgets as [Zhang, Wen and Chen, Table 2](https://arxiv.org/pdf/2612.08876#page=4). The columns give lower bounds on worst-case expected absolute error, in **percentage points**. The earlier column concerns the population problem. The right column applies both to the population problem and to fixed benchmarks.

| Tasks | Attempts per task | Earlier lower bound | Bound in Appendix B.14 |
| ---: | ---: | ---: | ---: |
| 128 | 16 | 31.929690 | > 33.82 |
| 128 | 64 | 13.400174 | > 18.80 |
| 10,000 | 64 | 6.756767 | > 12.23 |
| 128 | 256 | 0.790706 | > 5.11 |

![Earlier and new lower bounds for pass@1000 at the four sampling budgets in the table.](pass-at-1000-bounds.png)

A higher lower bound places a stricter limit on the accuracy any estimator can guarantee. The paper also studies the asymptotic minimax error and the transition between consistent and inconsistent extrapolation. The example at 16 attempts illustrates the phenomenon. For earlier work on identification and consistency, see [Dewasurendra](https://andotheror.github.io/p/extrapolation-is-an-assumption-sharp-limits-for-pass-k-forecasting.html), [Singh and Singh](https://arxiv.org/abs/2609.09245), and [Zhang, Wen and Chen](https://arxiv.org/abs/2612.08876).

## Reproduce the numbers

Use Python 3.12 with assertions enabled. The checks below require only the standard library. Run them from the root of a writable copy of this repository.

```sh
# Expand both discrete distributions and compare all 17 count probabilities.
(cd verification/finite && python3 literal.py 1000,16)

# Check the seven bounds in Sections B.14 and B.15 using two implementations.
(cd verification/finite && python3 grid.py && python3 grid_second.py)

# Run the entire verification suite, including the checks above.
python3 verification/replicate.py --full
```

The full run checks the supplied numerical certificates and reconstructs the six CSV tables. A successful run ends with `PASS all selected checks`. See the [verification notes](verification/README.md) for details and the [finite-sample guide](verification/finite/README.md) for the optional search code. The computational checks do not certify the general proofs.

## Citation

Kim, W. (2026). *Sharp minimax error for pass@N extrapolation* [Preprint]. Zenodo. [10.5281/zenodo.25556987](https://doi.org/10.5281/zenodo.25556987)

See [reference.bib](reference.bib) and [CITATION.cff](CITATION.cff) for the manuscript citation.

## Contributions and use of AI

Wonho Kim initiated and directed this study to sharpen existing lower bounds on the error of pass@N extrapolation. OpenAI Codex developed the mathematical arguments, wrote and ran the search and verification code, and drafted the proofs and manuscript. The author takes responsibility for the paper and the accompanying materials. This work has not been peer reviewed.

For questions about a bound, please include the target horizon, number of tasks and attempts per task. Contact [Wonho Kim](mailto:huwinaro@postech.ac.kr).
