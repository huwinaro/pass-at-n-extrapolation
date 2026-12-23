"""Expand selected rational mixtures and check every count probability.

The direct checks use no interval or approximation code. Decimal columns
are only for plotting. The optional --hex argument emits every integer
needed for the masses and common count law in compact hexadecimal.
"""
from decimal import Decimal as D, localcontext
from math import comb, lcm, prod
from pathlib import Path
import argparse
import csv
import json


def counts(B, Q, x, weights):
    """Use power sums and Q M(k,l) - M(k+1,l) = M(k,l+1)."""
    values = list(weights)
    moments = []
    for _ in range(B+1):
        moments.append(sum(values))
        values = [a*v for a, v in zip(x, values)]
    row = moments
    out = [0]*(B+1)
    for k in range(B, -1, -1):
        out[k] = comb(B, k)*row[-1]
        row = [Q*a-b for a, b in zip(row, row[1:])]
    return moments, out


def literal(obj):
    N, B, bits, x = (obj[k] for k in ["N", "B", "bits", "nodes"])
    Q = 1 << bits
    if not (0 < B < N and x == sorted(set(x)) and len(x) == B+2
            and x[0] == 0 and x[-1] == Q):
        raise ValueError("Invalid pair")
    den = [prod(abs(a-b) for b in x if b != a) for a in x]
    mult = lcm(*den)
    plus = [mult//d if (B+1-i) % 2 == 0 else 0 for i, d in enumerate(den)]
    minus = [mult//d if (B+1-i) % 2 else 0 for i, d in enumerate(den)]
    mass = sum(plus)
    ma, ca = counts(B, Q, x, plus)
    mb, cb = counts(B, Q, x, minus)
    if not (ma == mb and ca == cb and min(ca) >= 0 and sum(ca) == (mass << (bits*B))):
        raise ArithmeticError(("Direct count equality failed", N, B))
    return Q, mass, x, plus, minus, ca


def write_csv(path, headings, rows):
    with path.open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(headings.split())
        out.writerows(rows)


def fmt(a, b):
    # Avoid converting a common integer denominator with 100,000+
    # decimal digits just to display a 20-digit ratio.
    if a == 0:
        return "0.0000000000000000000E+0"
    h = max(192, 192+b.bit_length()-a.bit_length())
    return format(D((a << h)//b)/D(1 << h), ".19E")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample", nargs="*", help="Selected N,B pairs")
    parser.add_argument("--input", type=Path, default=Path("certificates.jsonl"))
    parser.add_argument("--out", type=Path, help="Directory for plot coordinates")
    parser.add_argument("--hex", type=Path, help="Output expanded integer arrays")
    args = parser.parse_args()
    sample = args.sample or ["100,10", "1000,16", "1000,32", "1000,64"]
    cases = [json.loads(line) for line in args.input.read_text().splitlines()]
    data = {(r["N"], r["B"]): r for r in cases}
    atoms, observed, archive = [], [], []
    for pair in sample:
        N, B = map(int, pair.split(","))
        Q, mass, x, plus, minus, ca = literal(data[N, B])
        cd = mass*Q**B
        print("PASS", N, B, "mass denominator bits", mass.bit_length(),
              "moments", B+1, "count probabilities", B+1, flush=True)
        if args.hex:
            archive.append({
                "N": N, "B": B, "site_den": hex(Q), "sites": list(map(hex, x)),
                "mass_den": hex(mass), "plus": list(map(hex, plus)),
                "minus": list(map(hex, minus)), "count_den": hex(cd),
                "common_counts": list(map(hex, ca))
            })
        if args.out:
            with localcontext() as ctx:
                ctx.prec = 65
                for i, (a, pl, mi) in enumerate(zip(x, plus, minus)):
                    atoms.append([N, B, i, "plus" if pl else "minus",
                                  fmt(a, Q), fmt(Q-a, Q), fmt(pl+mi, mass),
                                  format(1-(D(a)/Q)**N, ".19E") if a < Q else "0"])
                for i, v in enumerate(ca):
                    observed.append([N, B, i, fmt(v, cd)])
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        write_csv(args.out/"hidden.csv",
                  "N B index population failure_probability success_probability mass pass_N",
                  atoms)
        write_csv(args.out/"observed.csv", "N B failure_count common_probability", observed)
    if args.hex:
        args.hex.write_text("".join(json.dumps(a, separators=(",", ":"))+"\n"
                                   for a in archive))


if __name__ == "__main__":
    main()
