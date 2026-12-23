# Identification at finite horizons

These files support Appendix B. They contain 259 records for N attempts at prediction time and depth B at observation time. A row gives a pair of rational population laws with exactly the same count distribution and a second, independent certificate bounding the maximum possible gap from above. The bounds refer to identification assuming the count law is known exactly.

The reported runs used Python 3.12.16 on Apple Silicon. Only the standard library is required. Run the following from this directory.

## Quick check

    python3 -B verify.py 100,10 100,64 1000,16 1000,32 1000,57 1000,58 1000,64
    python3 -B literal.py 1000,16

The first command checks both lower bounds and the upper bound. The second expands one rational pair with a common integer denominator. It verifies equality of all moments and all 17 count probabilities by integer arithmetic. The displayed success probabilities and curve coordinates are rounded for reading.

## Full check and figure data

    python3 -B verify.py --out replay > replay-verify.log
    python3 -B literal.py --out replay > replay-literal.log
    python3 -B report.py --dir replay --out replay > replay-report.log
    diff -u verify.log replay-verify.log
    diff -u literal.log replay-literal.log
    diff -u report.log replay-report.log
    for name in bounds.csv thresholds.csv curve.csv digits.csv hidden.csv observed.csv
    do
        diff -u "$name" "replay/$name"
    done

The independent checks took about 22–25 seconds for all intervals and 1.4 seconds for the four expanded examples in the recorded runs. The generators are unnecessary for verification. The acceptance tests and table rounding use integers. Decimal arithmetic is used for plot coordinates after the decisions have been made.

The file **curve.csv** is arranged by N and then B. Plot diameter against B, or use B_over_sqrt_N for a common horizontal scale. The N = 100 series has all depths 1 through 99 and the N = 1,000 series has all depths 1 through 128 followed by 160, 192 and 256. For a two-panel illustration, filter **hidden.csv** and **observed.csv** at N = 1,000 and B = 16. In the first panel plot the mass of each population against its success probability. In the second, plot the single common count law against the number of failures. Both populations have nine atoms. Their pass@1000 values are about 0.359 and 0.868.

Plot coordinates are rounded to 20 significant digits. Very close success probabilities can print identically there. The certified diameter in **digits.csv** uses 60 significant digits, tested by rounding both endpoints independently. The complete rational bounds remain in **bounds.csv**.

## Recover a witness exactly

A record in **certificates.jsonl** has the following fields.

| Field | Interpretation |
|---|---|
| N, B | Prediction horizon and observation depth |
| bits | Exponent b of the site denominator Q = 2^b |
| nodes | Ordered integer numerators a_i for the probabilities of failure |
| coeff | Exponent t of the polynomial coefficient denominator C = 2^t |
| c | Numerators of the coefficients multiplying T_j(2p−1), in ascending degree |

For each site form d_i as the product of a_i−a_j over the other sites. The plus population uses positive d_i and the minus population uses negative d_i. On each side normalize the raw masses 1/abs(d_i) to sum to one. These expressions describe exact rational probabilities. The integer coefficients c play no role in this construction. The polynomial upper bound uses c and brackets centered at the sites, with no use of the mixing weights.

To export one pair and its common observation law in full, including the exact masses, run

    python3 -B literal.py 1000,16 --hex expanded.jsonl

The integer fields are strings in hexadecimal. Decode one with int(value, 16) in Python. Divide each sites entry by site_den and the corresponding plus or minus entry by mass_den. The array common_counts divided by count_den gives count probabilities for 0 through B failures. Expanding the largest cases this way is unnecessary and can use substantial time and space.

## Read the rational bounds

In each **bounds.csv** row all probability and gap integers use the common denominator 2^bits. Here bits is the output precision t. The lower and pair_hi fields enclose the exact gap of the constructed pair. The true maximum gap is between lower and upper. The alternate_lower field uses signed polynomial residuals. The plus_lo, plus_hi, minus_lo and minus_hi fields enclose the two means of the Nth power of the failure probability. Subtract each mean from one for the corresponding pass@N value.

Across the archive the interval from the smaller of the two lower bounds through the upper bound has width at most 2^(-204) times that smaller bound. **thresholds.csv** reports crossings certified by opposite comparisons at consecutive depths. The verifier also tests the known exact endpoint values at B = N−1 and, for N at most 1,000, at B = 1. At B = N−1 the diameter is 4^(1−N) by the leading Chebyshev mode. At B = 1 it is (1−1/N)N^(−1/(N−1)) by translating the secant of p^N halfway to its maximum deviation.

## Optional candidate search

    python3 -B propose.py 1000,16 > candidate.jsonl
    grep '^{"N":1000,"B":16,' certificates.jsonl | diff -u - candidate.jsonl

For the complete manifest the search takes much longer than the checks, about 15 CPU minutes on one core in the development runs. The million-attempt example at B = 1,000 accounts for most of this cost.

    python3 -B propose.py > fresh.jsonl
    diff -u certificates.jsonl fresh.jsonl
    python3 -B verify.py --input fresh.jsonl

The search uses Decimal exchange, Newton interpolation and safeguarded steps. Precision choices are empirical. Agreement of its proposals with the archive is a reproducibility test. Validity rests on independently passing the two integer bounds. To inspect the recorded checksums before any regeneration, run

    shasum -a 256 -c SHA256SUMS

## Finite task counts

Run `python3 sample_floor.py` in this directory to check the eight strict finite-sample lower bounds of Sections B.12 and B.13. This test uses only the rational sites in certificates.jsonl and the Python standard library. It does not rely on the proposed upper certificates. The corresponding terminal output appears in sample_floor.log.

An independent run of `python3 affinity.py` checks the risk conclusion of every row by direct powers, without using the c column. At each site it bounds the relative Lagrange weight by two adjacent grid points and evaluates each binomial mass numerator using an integer power product. Denote the resulting lower probabilities by a_k and b_k. The sum of the downward rounded square roots of a_k b_k is a lower bound r on one-row affinity. Hence the one-row squared Hellinger distance is at most 2(1-r). In the proof of Proposition B.4 replace the bound c/4 by this quantity. All rounding uses integer operations at scale 2^240.

## Likelihood ratios in products

Run `python3 grid.py` and `python3 grid_second.py` beside grid.json to check all seven strict lower bounds of Section B.14. Each row supplies two lists of integer (site, weight) pairs. Divide each site by D to get the one-trial failure probability and normalize the weights within each list. The arrays are rational proposals. The file contains no observations from an AI model. Parameters m and B specify the number of rows and the per-row depth. Parameters H and L specify the ratio grids of Section B.15. The target field is the claimed strict lower bound, stated as a decimal string.

The check computes the two target values, signed posterior bound and an overlap lower bound for the product experiments. The logarithmic number of block sizes avoids enumerating all possible datasets. The output in grid.log rounds every lower endpoint downward at eight decimals. File grid_second.log expresses each downward rounded value in units of 1e-8. The four comparisons in the paper are to the displayed population lower bounds of Zhang, Wen and Chen, arXiv:2612.08876v1, Table 2. The new constructions use different pairs. The comparison concerns certification of unavoidable estimation error within the binomial model.
