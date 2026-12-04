"""Evaluate the comparison designs for P1-19 with check.py and write comparison.json / comparison.md.

Usage: python -I compare.py designs.json
designs.json: {"name": {"r": [...], "note": "..."}, ...}
"""
import json
import os
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check  # noqa: E402


def main(path):
    with open(path, encoding="utf-8") as fh:
        designs = json.load(fh)
    out = {}
    for name, d in designs.items():
        t0 = time.time()
        v = check.check({"instance": "P1-19", "radii": d["r"]})
        v["seconds"] = round(time.time() - t0, 1)
        v["note"] = d.get("note", "")
        v["radii"] = d["r"]
        v["sum_r"] = sum(d["r"])
        out[name] = v
        print("%-22s valid=%s J=%.7f err=%.1e t_peak=%.1f t_end=%.0f (%.0f s)" % (
            name, v["valid"], v.get("J", float("nan")), v.get("error_estimate", float("nan")),
            v.get("t_peak", float("nan")), v.get("t_end", float("nan")), v["seconds"]), flush=True)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "comparison.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    rows = ["| Design | J (benchmark) | error estimate | sum r_i | length (mm, 5 mm striker) | note |",
            "|---|---|---|---|---|---|"]
    for name, v in sorted(out.items(), key=lambda kv: kv[1].get("J", 9)):
        rows.append("| %s | %s | %s | %.4f | %.4f | %s |" % (
            name, "%.6f" % v["J"] if v["valid"] else "no benchmark value",
            "%.0e" % v["error_estimate"] if "error_estimate" in v else "", v["sum_r"], 10.0 * v["sum_r"],
            v["note"]))
    with open(os.path.join(here, "comparison.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
