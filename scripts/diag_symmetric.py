"""Post hoc simulator check (no detection result involved). For the worst table-vs-sampled residuals found by diag_tables.py,
replace the asymmetric calibrated readout errors used in the tables by the symmetric per-qubit error that
NoiseModel.from_backend applies (mean of P(1|0) and P(0|1)) and recompute the standardised residual against the
200,000-shot frequencies. Writes results/a6/diag_symmetric.json."""
import json, math, os

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "a6")
out = {}
for b in ("brisbane", "torino"):
    meta = json.load(open(os.path.join(RES, f"noise_tables_{b}.json")))
    d = json.load(open(os.path.join(RES, f"diag_tables_{b}.json")))
    rows = []
    for basis in ("Z", "X"):
        e0 = meta["transpiled"][basis]["readout_p1_given_0"]
        e1 = meta["transpiled"][basis]["readout_p0_given_1"]
        for r in d[basis + "_worst"]:
            q = r["qubit"]
            a0, a1 = e0[q], e1[q]
            s = (a0 + a1) / 2
            pg = (r["table"] - a0) / (1 - a0 - a1)          # gate-noise-only probability recovered from the table
            sym = pg * (1 - s) + (1 - pg) * s
            se = math.sqrt(sym * (1 - sym) / 200000)
            rows.append({"basis": basis, "qubit": q, "table": r["table"], "table_symmetric": sym, "freq_200000": r["freq_200000"],
                         "z_table": (r["freq_200000"] - r["table"]) / se, "z_symmetric": (r["freq_200000"] - sym) / se})
    out[b] = {"rows": rows,
              "max_abs_z_table": max(abs(r["z_table"]) for r in rows),
              "max_abs_z_symmetric": max(abs(r["z_symmetric"]) for r in rows),
              "max_abs_prob_diff": max(abs(r["table"] - r["table_symmetric"]) for r in rows)}
json.dump(out, open(os.path.join(RES, "diag_symmetric.json"), "w"), indent=1)
print({b: {k: v for k, v in o.items() if k != "rows"} for b, o in out.items()})
