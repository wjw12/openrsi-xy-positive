"""Report per-field replicate statistics using the Python standard library."""
import csv, sys
from pathlib import Path
from statistics import mean, stdev
for L in (8,16,32,64,96,128):
    with open(Path(sys.argv[1]) / f"L{L}.csv") as f:
        rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    n=len(rows)
    def col(key):
        return [r[key] for r in rows]
    print(f"L={L} N={n} cpu ns/site={1e9*mean(col('cpu'))/L**3:.2f}",
          "totals", {k:int(sum(col(k))) for k in ("proposals","closed","open","trials")})
    assert n == max(64, (8000000+L**3-1)//L**3)
    def fmt(vals):
        return f"{mean(vals):.8g} ± {stdev(vals)/n**.5:.3g}"
    for t in '01':
        r,i,sq=(col(k+t) for k in ('re','im','sq'))
        rb=[v/L**3 for v in col('rb'+t)]
        print(t, 're',fmt(r),'im',fmt(i),'sq',fmt(sq),'rb',fmt(rb))
        print('  local variances direct, conditional',
              f"{mean(sq)-mean(r)**2-mean(i)**2:.8g}",
              f"{mean(rb)*(1-mean(rb)):.8g}")
