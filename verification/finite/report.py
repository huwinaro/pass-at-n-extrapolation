"""Recover the printed values from bounds.csv using integers only."""
from pathlib import Path
import argparse
import csv


def rounded(lo, hi, divisor, digits=11):
    """Common nearest significant digits of an interval, ties rounded up."""
    k = len(str(lo))-len(str(divisor))
    if lo*10**max(0, -k) < divisor*10**max(0, k):
        k -= 1
    scale = 10**(digits-1-k)
    a = (2*lo*scale+divisor)//(2*divisor)
    b = (2*hi*scale+divisor)//(2*divisor)
    if a != b:
        raise ArithmeticError("Rounded digits differ")
    t = str(a)
    if k < -4:
        return t[0]+"."+t[1:]+"e"+str(k)
    if k < 0:
        return "0."+"0"*(-k-1)+t
    return t[:k+1]+"."+t[k+1:]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir", type=Path, default=Path("."))
    parser.add_argument("--out", type=Path, help="Directory for certified decimal summaries")
    args = parser.parse_args()
    with (args.dir/"bounds.csv").open() as f:
        rows = [{k:int(v) for k,v in r.items()} for r in csv.DictReader(f)]
    data = {(r["N"], r["B"]): r for r in rows}
    digits = [(r["N"], r["B"], rounded(r["lower"], r["upper"], 1 << r["bits"], 60))
              for r in rows]
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        with (args.out/"digits.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["N", "B", "diameter_60_significant_digits"])
            writer.writerows(digits)
    print("Rows", len(rows), "pass the rounding test at 60 significant digits")
    print("B N=100 N=1000")
    for b in (1,2,4,8,10,16,20,32,50,64):
        both = [data[n,b] for n in (100,1000)]
        print(b, *(rounded(r["lower"], r["upper"], 1 << r["bits"]) for r in both))
    print("Selected values with 60 common significant digits")
    for key in ((100,99), (1000,16), (1000,57), (1000,58), (1000,128),
                (1000,256), (10000,100), (10**6,1000), (10**9,64), (10**12,64)):
        r = data[key]
        print(*key, rounded(r["lower"], r["upper"], 1 << r["bits"], 60))
    for key in ((1000,16), (1000,32), (1000,64)):
        r = data[key]
        c = 1 << r["bits"]
        print(*key, "witness pass",
              rounded(c-r["plus_hi"], c-r["plus_lo"], c),
              rounded(c-r["minus_hi"], c-r["minus_lo"], c))
    r = data[10**6,1000]
    d = 2 << r["bits"]
    s = 10**12
    a = (r["lower"]*s)//d-s//(5*10**6)
    b = -((-r["upper"]*s)//d)+s//10**6
    print("A(1) in", "[0."+str(a).zfill(12)+", 0."+str(b).zfill(12)+"]")


if __name__ == "__main__":
    main()
