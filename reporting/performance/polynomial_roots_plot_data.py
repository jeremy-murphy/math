#  Copyright Jeremy W. Murphy 2026.
#  Distributed under the Boost Software License, Version 1.0.
#  (See accompanying file LICENSE_1_0.txt or copy at https://www.boost.org/LICENSE_1_0.txt)
#
#  Data files for polynomial_roots_performance.gp.
#
#  1. Run the benchmark with JSON output (see polynomial_roots_performance.cpp for building it):
#        polynomial_roots_performance --benchmark_out=results.json --benchmark_out_format=json
#  2. Write the data files, from one or more JSON files (the fastest run of each benchmark is used):
#        python3 polynomial_roots_plot_data.py plots results.json
#  3. Draw doc/graphs/polynomial_roots_benchmark.png, polynomial_roots_literature.png and polynomial_roots_accuracy.png:
#        cd plots && gnuplot ../polynomial_roots_performance.gp

"""Write gnuplot data files from the polynomial_roots_performance JSON (one or more files; the fastest run of each
benchmark is used)."""
import json
import math
import os
import re
import sys

FAMILIES = {0: "kac", 1: "unity", 2: "chebyshev", 3: "wilkinson", 4: "graded", 5: "mandelbrot",
            6: "truncated_exponential", 7: "laguerre", 8: "mignotte", 9: "kameny", 10: "zeng_four", 11: "zeng_three",
            12: "reverse_wilkinson", 13: "shifted_powers"}
out = sys.argv[1]
os.makedirs(out, exist_ok=True)

rows = {}
for path in sys.argv[2:]:
    for b in json.load(open(path))["benchmarks"]:
        if b.get("run_type") == "aggregate":
            continue
        m = re.match(r"(\w+)<([^>]*)>/(\d+)/(\d+)", b["name"])
        func, targs, fam, deg = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
        parts = [p.strip() for p in targs.split(",")]
        real = parts[0].replace("boost::multiprecision::", "")
        if func == "HyperCatalan":
            strat = parts[1].split("::")[-1].replace("newton_polygon_seeds", "seeds")
            trunc = parts[2].split("::")[-1].replace("_layers", "")
            ev = parts[3].split("::")[-1].replace("geode_factorization", "geode").replace("direct_sum", "direct")
            solver = f"{strat}/{trunc}/{ev}/{parts[4]}"
            if len(parts) > 5:
                # A polish other than the default.
                solver += "/" + parts[5].split("::")[-1].replace("_polish", "")
        else:
            solver = {"PolynomialRoots": "polynomial_roots", "CompanionMatrix": "companion_matrix"}[func]
            if len(parts) > 1:
                # A polish other than the default.
                solver += "/" + parts[1].split("::")[-1].replace("_polish", "")
        scale = {"ns": 1e-3, "us": 1.0, "ms": 1e3, "s": 1e6}[b["time_unit"]]
        key = (real, solver, FAMILIES[fam], deg)
        # The accuracy counters are the same in every run, so only the time depends on which run is kept.
        if key not in rows or b["real_time"] * scale < rows[key]["us"]:
            rows[key] = dict(us=b["real_time"] * scale, bwd=b.get("backward_ulps", float("nan")),
                             fwd=b.get("forward_error", float("nan")), fallback=b.get("fallback", 0))

def get(real, solver, family, degree, key="us"):
    r = rows.get((real, solver, family, degree))
    return r[key] if r else float("nan")

def fmt(x):
    return "NaN" if x != x else f"{x:.6g}"

# Time against degree, per family.
lines = ["polynomial_roots", "companion_matrix", "deflation/vertex/direct/1", "seeds/vertex/direct/1"]
for real in ("double", "cpp_bin_float_50"):
    for family in ("kac", "unity", "chebyshev"):
        degrees = sorted({k[3] for k in rows if k[0] == real and k[2] == family})
        if not degrees:
            continue
        with open(f"{out}/time_{real}_{family}.dat", "w") as f:
            f.write("# degree " + " ".join(lines) + "  (microseconds)\n")
            for d in degrees:
                f.write(f"{d} " + " ".join(fmt(get(real, s, family, d)) for s in lines) + "\n")

# Accuracy per case: backward error in ulps and forward error, for the two existing solvers and the defaults, in the
# order of the graph's x tics: the benchmark's families, then those from the literature. The forward error goes up to
# degree 1024 (see polynomial_roots_performance.cpp).
acc_cases = [("kac", 64), ("kac", 1024), ("unity", 1024), ("chebyshev", 16), ("chebyshev", 64), ("wilkinson", 15),
             ("graded", 12), ("mandelbrot", 63), ("mandelbrot", 255), ("truncated_exponential", 100), ("laguerre", 40),
             ("mignotte", 20), ("kameny", 9), ("zeng_four", 50), ("zeng_three", 44), ("reverse_wilkinson", 20),
             ("shifted_powers", 20)]
labels = {"kac": "Kac", "unity": "z^n - 1", "chebyshev": "Chebyshev", "wilkinson": "Wilkinson", "graded": "Graded",
          "mandelbrot": "Mandelbrot", "truncated_exponential": "Truncated exp", "laguerre": "Laguerre",
          "mignotte": "Mignotte", "kameny": "Kameny", "zeng_four": "Zeng", "zeng_three": "Zeng",
          "reverse_wilkinson": "Reverse Wilkinson", "shifted_powers": "2^j - 3"}
acc = ["polynomial_roots", "companion_matrix", "deflation/vertex/direct/1"]
for key in ("bwd", "fwd"):
    with open(f"{out}/accuracy_{key}.dat", "w") as f:
        f.write("# case " + " ".join(acc) + "\n")
        for fam, d in acc_cases:
            # Floor at a tiny positive value so an exact result still shows on a log axis.
            floor = 0.01 if key == "bwd" else 1e-17
            vals = [max(get("double", s, fam, d, key), floor) for s in acc]
            f.write(f"\"{labels[fam]} {d}\" " + " ".join(fmt(v) for v in vals) + "\n")

# Time per case for the polynomials from the literature, each at one or two degrees, so a dot plot rather than lines,
# with the solvers of the time panels.
with open(f"{out}/time_literature.dat", "w") as f:
    f.write("# case " + " ".join(lines) + "  (microseconds)\n")
    for fam, d in acc_cases[7:]:
        f.write(f"\"{labels[fam]} {d}\" " + " ".join(fmt(get("double", s, fam, d)) for s in lines) + "\n")

# Summary numbers for the captions.
summary = {}
for s in ("companion_matrix", "deflation/vertex/direct/1", "seeds/vertex/direct/1"):
    pairs = [(get("double", s, f, d), get("double", "polynomial_roots", f, d))
             for f in ("kac", "unity", "chebyshev") for d in (4, 16, 64, 256, 1024, 4096)]
    ratios = [t / r for t, r in pairs if not (math.isnan(t) or math.isnan(r))]
    summary[s] = (math.exp(sum(map(math.log, ratios)) / len(ratios)), len(ratios))
json.dump(summary, open(f"{out}/summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
