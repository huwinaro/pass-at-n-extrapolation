"""Independently bracket the finite identification diameters.

Run without arguments for the archived sample. All acceptance decisions
use integers. The Decimal formatting routine writes figure coordinates.
"""
import argparse
import csv
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

from pairs import targets
from upper import certify


def check(row):
    N, B, bits, x, t, c = (row[k] for k in ["N", "B", "bits", "nodes", "coeff", "c"])
    upper, alt = certify(N, B, bits, x, t, c)
    (pl, ph), (ml, mh) = targets(N, B, bits, x, t)
    lower, pair_hi = pl-mh, ph-ml
    # Compare both independent lower certificates with the upper bound.
    # Demand relative slack below 2^-190 even for the weaker lower one.
    if not (0 < min(lower, alt) <= max(lower, alt) <= upper <= 1 << t
            and lower <= pair_hi and alt <= pair_hi
            and ((upper-min(lower, alt)) << 190) < min(lower, alt)):
        raise ArithmeticError(("Bounds or precision", N, B))
    if not (0 <= ml <= mh < pl <= ph <= 1 << t):
        raise ArithmeticError(("Mixture targets", N, B))

    # Independent analytic controls at the ends of each degree range.
    if B == N-1:
        if not ((lower << (2*N-2)) <= 1 << t <= (upper << (2*N-2))):
            raise ArithmeticError(("Top degree control", N, B))
    if B == 1 and N <= 1000:
        value = ((N-1) << t)**(N-1)
        factor = N**N
        if not lower**(N-1)*factor <= value <= upper**(N-1)*factor:
            raise ArithmeticError(("Degree one control", N, B))
    return [N, B, t, lower, upper, pair_hi, alt, pl, ph, ml, mh]


def plot_line(row):
    # Plotting only. The bounds file has the unrounded rational endpoints.
    N, B, t, lo, hi, _, _, pl, ph, ml, mh = row
    with localcontext() as context:
        context.prec = 60
        Q = 2 << t
        gap = D(lo+hi)/Q
        data = (D(B)/D(N).sqrt(), gap, gap/2, D(Q-pl-ph)/Q, D(Q-ml-mh)/Q)
        return [N, B] + [format(z, ".19E") for z in data]


def crossing_rows(records):
    data = {(r[0], r[1]): r for r in records}
    for n in (100, 1000):
        limits = ["0.9", "0.75", "0.5", "0.25", "0.2", "0.1", "0.05", "0.02"]
        limits += ["0."+"0"*k+"1" for k in range(1, 8)]
        for limit in limits:
            a = int(limit.replace(".", ""))
            b = 10**(len(limit)-2)
            # The neighboring rows alone certify this integer crossing.
            for N, B in data:
                if N == n and (N, B-1) in data:
                    p, q = data[N, B-1], data[N, B]
                    if p[3]*b > (a << p[2]) and q[4]*b <= (a << q[2]):
                        yield [N, limit, B-1, B]
                        break
            else:
                raise ArithmeticError(("Missing crossing", n, limit))


def write_csv(path, headings, data):
    with path.open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(headings.split())
        out.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("certificates.jsonl"))
    parser.add_argument("--cases", type=Path, default=Path("cases.csv"))
    parser.add_argument("--out", type=Path, help="Directory for regenerated data")
    parser.add_argument("sample", nargs="*", help="Subset such as 1000,32 100,10")
    args = parser.parse_args()
    with args.cases.open() as source:
        jobs = [(int(v["N"]), int(v["B"])) for v in csv.DictReader(source)]
    examples = [json.loads(s) for s in args.input.read_text().splitlines()]
    keys = [(v["N"], v["B"]) for v in examples]
    if keys != jobs or keys != sorted(set(keys)):
        raise ValueError("Cases do not match the ordered input manifest")
    sample = {tuple(map(int, r.split(","))) for r in args.sample}
    if not sample.issubset(set(keys)):
        raise ValueError("Unknown example")
    results = [check(obj) for key, obj in zip(keys, examples)
               if not sample or key in sample]
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        write_csv(args.out/"bounds.csv",
                  "N B bits lower upper pair_hi alternate_lower plus_lo plus_hi minus_lo minus_hi",
                  results)
        write_csv(args.out/"curve.csv",
                  "N B B_over_sqrt_N diameter half_diameter witness_pass_low witness_pass_high",
                  map(plot_line, results))
        if not sample:
            write_csv(args.out/"thresholds.csv",
                      "N maximum_diameter last_failing_B first_sufficient_B",
                      crossing_rows(results))

    print("PASS", len(results), "rational pairs and uniform error certificates")
    print("derivative brackets", sum(r[1] for r in results))
    print("dyadic sites", sum(r[1]+2 for r in results))
    for N in sorted({r[0] for r in results}):
        rows = [r for r in results if r[0] == N]
        print("N", N, "cases", len(rows), "largest B", rows[-1][1])
    bits = min((min(r[3],r[6])//(r[4]-min(r[3],r[6]))).bit_length()-1
               for r in results if r[4] != min(r[3],r[6]))
    print("worst relative slack at most 2^-"+str(bits))
    if sample:
        print("N,B,B/sqrt(N),gap,gap/2,witness pass low,witness pass high")
        for row in results:
            print(*plot_line(row), sep=",")


if __name__ == "__main__":
    main()
