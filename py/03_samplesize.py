"""03_samplesize.py — Riley et al. criteria via pmsampsize (Python port, Whittle & Ensor, v0.1.0)."""
import json, math, io, contextlib
from pmsampsize.pmsampsize import pmsampsize
inp = json.load(open("output/ss_inputs.json"))
n, E, PT, fu = inp["n"], inp["events"], inp["persontime"], inp["meanfup"]
rate = E / PT                                   # events per person-day
lnLnull = E * math.log(E / n) - E               # exponential null model, as in pmsampsize_surv
max_r2cs = 1 - math.exp(2 * lnLnull / n)
r2_from_data = 1 - math.exp(-inp["LR"] / n)     # Cox-Snell R2 of FULL11 in these data
r2_nag15 = 0.15 * max_r2cs                      # Riley 2020 default when no prior estimate
out = []
print(f"rate={rate:.6f}/day  meanfup={fu:.2f} d  max R2cs={max_r2cs:.4f}  R2cs(FULL11)={r2_from_data:.4f}  R2cs(Nag 0.15)={r2_nag15:.4f}")
for label, r2 in [("Nagelkerke 0.15 (conservative)", r2_nag15), ("FULL11 apparent (optimistic)", r2_from_data)]:
    for p in (11, 13, 17):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            res = pmsampsize(type="s", csrsquared=round(r2, 4), parameters=p, rate=rate, timepoint=100, meanfup=fu)
        txt = buf.getvalue()
        print(f"\n### R2cs input: {label} = {r2:.4f}; parameters = {p}\n{txt}")
        out.append({"r2_label": label, "r2cs": r2, "parameters": p, "printed": txt})
# expected heuristic shrinkage at n=299 (van Houwelingen & le Cessie): (LR - df)/LR
for p in (11, 13):
    print(f"heuristic shrinkage, df={p}: {(inp['LR'] - p) / inp['LR']:.3f}")
print(f"events per candidate parameter: 11 -> {E/11:.1f}; 13 -> {E/13:.1f}")
json.dump(out, open("output/T_samplesize.json", "w"), indent=1)
