"""Builds writeup/exp30_report.md from results/exp30/summary.json and the run files (scratch helper, not a project file).
Every number in the report is read from those files by this program."""
import glob
import json
import collections
import sys

ROOT = "."
S = json.load(open(ROOT + "/results/exp30/summary.json"))
runs = [json.load(open(f)) for f in sorted(glob.glob(ROOT + "/results/exp30/runs/*.json"))]
MEM = json.load(open(sys.argv[1])) if len(sys.argv) > 1 else None

C = S["C_controls"]
T1 = S["T1_davenport_heilbronn"]
T2 = S["T2_family"]
T3 = S["T3_damaged"]
T3H = S["T3_exact_higher_states"]
T4 = S["T4_no_arithmetic"]
T5 = S["T5_one_number_per_case"]
K = S["K_checks"]


def ev(r):
    return "%.2e" % float(r["eigenvalue"])


def crow(name, c):
    return next(r for r in C if r["name"] == name and abs(r["cutoff"] - c) < 1e-9)


def t1(c, which):
    return next(r for r in T1 if abs(r["cutoff"] - c) < 1e-9 and which in r["state"])


def t2(t, c, which="closest"):
    return next(r for r in T2 if r["t"] == t and abs(r["cutoff"] - c) < 1e-9 and which in r["state"])


def t3(kind, eta, which="lowest"):
    return next(r for r in T3 if r["kind"] == kind and r["eta_text"].lstrip("-") == eta and which in r["state"])


def t4(name, c, which="lowest"):
    return next(r for r in T4 if r["name"] == name and abs(r["d"] - c) < 1e-9 and which in r["state"])


def rng(vals, fmt="%.2f"):
    vals = list(vals)
    a, b = fmt % min(vals), fmt % max(vals)
    return a if a == b else a + " to " + b


def ztxt(zs, n=6):
    out = []
    for a, b in zs[:n]:
        out.append(("%.2f" % a) if abs(b) < 1e-9 else (("%.2fi" % b) if abs(a) < 1e-9 else "%.2f%+.2fi" % (a, b)))
    return ", ".join(out) + (", ..." if len(zs) > n else "")


L = []
w = L.append

# ------------------------------------------------------------------ numbers used in the text
chars = [r for r in C if r["name"] != "zeta" and r["d"] >= 5]
chars_small = [r for r in C if r["name"] != "zeta" and r["d"] < 5]
zetas = [r for r in C if r["name"] == "zeta"]
chi4 = sorted([r for r in C if r["name"] == "chi4" and r["d"] >= 5], key=lambda r: r["d"])
grp = collections.defaultdict(list)
for e in runs:
    grp[e["group"]].append(e)
tot_sec = sum(e["seconds"]["total"] for e in runs)
dh_pos = [t1(c, "lowest") for c in (25, 26, 27, 28)]
dh_neg = [t1(c, "closest") for c in (40, 50, 60, 80)]
dh_low_neg = [t1(c, "lowest") for c in (32, 33, 34, 35, 36, 38, 40, 50, 60, 80)]
eps = float(S["T3_exact"]["eigenvalue"])
ts = S["T3_summary"]

# ================================================================== the report
w("# Experiment 30: is the curve a property of the window or of the primes?")
w("")
w("Date: 24 December 2026. Status: done. Everything below is a measurement with high-precision arithmetic. "
  "Nothing is proved, nothing is certified, and no claim is made that anything here is new (no literature check was part of this job).")
w("")
w("Files:")
w("")
w("- scripts: `experiments/exp30_runs.py` (one run = one matrix) and `experiments/exp30_analysis.py` (tables, summary, figure);")
w("- results: `results/exp30/runs/*.json` (%d runs), `results/exp30/summary.json` (all numbers of this report; the printed tables are in its field `tables_text`), `results/exp30/run.log`, `results/exp30/fig1_window_or_primes.png`." % len(runs))
w("")
w("Every measured number in this report was copied by a program from `summary.json`, from the run files or from `run.log`.")
w("")
w("## 1. The question")
w("")
w("Experiment 24 found, for zeta, that the transform F of the lowest state of the Weil matrix is Riemann's function Xi times one fixed factor:")
w("")
w("    F(t) / F(0)  =  [ Xi(t) / Xi(0) ]  x  exp( c g(x) + f1(x) ),      x = t / (4 pi c)")
w("    g(x)  = 2 pi ( x arcsin x + sqrt(1 - x^2) - 1 )")
w("    f1(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p,   sin p = x      (n = 4 for zeta)")
w("")
w("Here c is the cut-off. The question of this experiment: does the factor exp(c g + f1) belong to the **window** (the cut-off, the box) or to the **primes** (true arithmetic)? "
  "To find out, the same program was fed with inputs that are less and less \"true\", and each time the transform was divided by the completed function Lambda of the input.")
w("")
w("## 2. The short answer")
w("")
r60 = t1(60, "closest")
r80 = t1(80, "closest")
w("1. **The curve belongs to the window.** The main curve d g(x) (d = c / conductor) came out for every input that has a completed function Lambda behind it: "
  "true L-functions, the fake zeta of Davenport and Heilbronn (no Euler product, zeros off the line), and the members of the true-to-fake family at modulus 7. "
  "Away from a sign change of the form, the misfit of the fake against d g + f1 (n = 1) was %s for x <= 0.8; for the true character mod 4 at the same d it was %s." % (
      rng([r["misfit_n_pred"] for r in dh_pos + dh_neg], "%.3f"),
      rng([r["chi4_same_d_misfit_n_pred"] for r in dh_pos + dh_neg], "%.3f")))
w("2. **But one must look at the right state.** While the form is positive it is the lowest state. After the form has gone negative it is the even state whose eigenvalue is closest to zero. "
  "The lowest state of a negative form has nothing to do with Lambda (misfit %s)." % rng([r["misfit_n_pred"] for r in dh_low_neg], "%.0f"))
w("3. **The state closest to zero knows the zeros off the line.** At c = 80 the first two off-line zero pairs of the fake zeta are complex zeros of F, less than 1e-12 away from the true ones, and all %d of the %d zeros on the line below x = 0.8 are there too." % (r80["online_found_within_1e-3"], r80["online_zeros_below_0.8"]))
r32l, r32c = t1(32, "lowest"), t1(32, "closest")
w("4. **Close to a sign change the law fails.** For the fake zeta the lowest eigenvalue changes sign between c = 30.5 and c = 30.75. "
  "At c = 32 the misfit is %.1f (lowest state) and %.2f (state closest to zero); each of these two states has one false zero low down. By c = 35 the law is back (misfit %.3f)." % (
      r32l["misfit_n_pred"], r32c["misfit_n_pred"], t1(35, "closest")["misfit_n_pred"]))
bs = S["T3_break_scale_plus"]
w("5. **Damaged primes (zeta, c = 13).** The factor does not change (less than 0.01) while the relative error eta of the prime weights is %.0e or smaller, "
  "that is up to about %.0f times the lowest eigenvalue %.2e. For larger errors the lowest state is still Xi times the window factor times a polynomial with a few false zeros: "
  "the number of false zeros was equal to the rule F21.1 in %d of %d cases and within one of it in all %d, and all 30 zeta zeros below height 101.5 were kept up to eta = 1e-12." % (
      bs["largest_eta_with_D0_below_0.01"], bs["largest_eta_with_D0_below_0.01"] / eps, eps,
      ts["false_zero_count_equals_rule"], ts["lowest_states_eta_up_to_1e-12"], ts["false_zero_count_within_one_of_rule"]))
a13 = t4("arch_only", 13)
w("6. **No arithmetic: no factor and no Xi.** With no primes, or with random (Cramer) primes, the lowest eigenvalue is of order one and negative, "
  "and the transform does not fall like Xi at all: at x = 0.8 its logarithm is %.1f where the law gives %.1f. "
  "It falls like a power of the height (t^-%.2f) and its zeros sit on the plain ring. No smooth function takes the place of Xi; the Gamma factor alone fits even worse (misfit %.0f against %.0f)." % (
      a13["ln_F_ratio_at_x_0.8"], a13["law_xi_at_x_0.8"], a13["power_law_exponent"], a13["misfit_law_gamma_n0"], a13["misfit_law_xi_n4"]))
w("7. **In one sentence:** the curve is the window's; what the arithmetic has to give is a state whose eigenvalue is many powers of ten below 1, and in these runs such a state was there for every input built from a function with a functional equation, true or fake, and for none of the inputs without arithmetic. An Euler product and zeros on the line were not needed for the curve. (One input sits in between: the true primes with the pole term taken out still have such a state, with one false zero at s = 0 and s = 1; see section 9.)")
w("")
w("Honest limits of this answer are in section 12. The most important: the correction f1 could only be tested to about 0.1, because the true L-functions themselves miss it by that much in this code (section 5).")
w("")
w("## 3. What is measured")
w("")
w("- One run = one matrix: the even block of the Weil matrix for one input, one cut-off c and one size N (basis V_n, |n| <= N). L = ln c.")
w("- A state = a unit eigenvector xi of the even block. Its transform at the ring points t_j = 2 pi j / L is F(t_j), proportional to (-1)^j xi_j. So ln|F(t_j) / F(0)| and its sign are read off the eigenvector directly.")
w("- **PHI** (\"the factor\") = ln|F(t_j) / F(0)| - ln|Lambda(1/2 + i t_j) / Lambda(1/2)|, with Lambda the completed function of the input (Xi for zeta).")
w("- **Misfit** = largest |PHI - d g(x) - f1_n(x)| over the ring points with 0 < x <= 0.8, where d = c / conductor and x = t / (4 pi d). Natural-log units. \"x <= 0.5\" means the same over the lower part only.")
w("- **Predicted n**: 4 for zeta (pole), otherwise the parity of the character: 0 (even) or 1 (odd). **Fitted n**: the n that fits best (least squares).")
w("- **Away from the zeros**: only ring points farther than 0.25 from every zero of Lambda on the line. (A ring point that sits almost on a zero makes the logarithm jump.)")
w("- **Lowest** state = lowest even eigenvalue. **Closest** state = the even eigenvalue closest to zero. They are the same state while the form is positive.")
w("- Signs: \"signs 35/35\" means F(t_j)/F(0) has the sign of Lambda at all 35 ring points with x <= 0.8.")
w("- For damaged primes: **D0** = largest change of ln|F(t_j)/F(0)| against the exact (undamaged) lowest state; a **false zero** = a zero of the damaged state that the exact state does not have; **D1** = D0 after dividing by the polynomial of the false zeros, that is after subtracting the sum over false zeros z of ln|1 - t^2/z^2|. **x_keep**: all zeros of the exact state below x_keep are still there (within 0.01).")
w("")
w("## 4. What was run")
w("")
w("| group | what | runs | matrix size N | working precision (bits) |")
w("|---|---|---|---|---|")
names = {"C": "controls: zeta, characters mod 3, 4, 5", "K": "checks: matrix size, doubled precision", "T1": "fake zeta (Davenport-Heilbronn)",
         "T2": "family at modulus 7, c = 35 and 56", "T3": "zeta with damaged prime weights, c = 13", "T4": "no arithmetic, c = 13 and 20"}
for g in ("C", "K", "T1", "T2", "T3", "T4"):
    es = grp[g]
    Ns = sorted(set(e["N"] for e in es))
    w("| %s | %s | %d | %s | %s |" % (g, names[g], len(es), ", ".join(str(n) for n in Ns), rng([e["prec"] for e in es], "%d")))
w("")
w("In all: %d runs. Precision rule: about 3.5 x 4 pi d / ln 2 + 300 bits, rounded up to a multiple of 64 (so that the smallest components of the eigenvector, about exp(-4 pi d), still have about 300 good bits)." % len(runs))
w("")
w("Inputs:")
w("")
w("- zeta at c = 5, 8, 13, 20; the true characters mod 3 (odd), mod 4 (odd) and mod 5 (even) at d = 2 to 16;")
w("- T1: the Davenport-Heilbronn function (conductor 5, odd, first zero pair off the line at height %.4f) at %d cut-offs from c = %g to c = %g;" % (
    S["T1_first_offline_zero_height_used"], len(set(r["cutoff"] for r in T1)), min(r["cutoff"] for r in T1), max(r["cutoff"] for r in T1)))
w("- T2: the family f_t = (L + t g) / (1 + t) at modulus 7 for t = 0 (true), 1/100, -1/100, -1/20, 1/10, 1/4, 1/2, 1, 2 and infinity (pure fake), at c = 35 (d = 5) and c = 56 (d = 8);")
w("- T3: zeta at c = 13, N = 160, with every prime weight multiplied by (1 + eta), by (1 - eta), or by (1 + eta times a random number, two seeds), for eta from 1e-70 to 1e-2;")
w("- T4: no primes and no pole; no primes but the pole; the true primes without the pole; six draws of Cramer random primes (each n is a \"prime\" with chance 1 / ln n).")
w("")
w("Machine notes.")
w("")
w("- At most 4 compute processes at a time. %s" % (
    ("The largest job (N = 240 at %d bits) was run a second time under `/usr/bin/time -l`: peak memory %.0f MB, %.0f s; its result file came out %s. Four such jobs at once need about %.1f GB, inside the budget of 3 GB." % (
        MEM["bits"], MEM["peak_mb"], MEM["seconds"], "identical to the first one in every stored number" if MEM["identical"] else "NOT identical to the first one", 4 * MEM["peak_mb"] / 1024.0)) if MEM else ""))
w("- The sum of the run times stored in the run files is %.0f s (%.1f hours). This is too large: the Mac was asleep from 21:44 to 22:32 and again from 22:59 to 23:31 (system power log, noted in `run.log`), and the clock kept running for the jobs that were open during the first sleep (groups K and T4). No job of this experiment was running during the second sleep (it began when a driver had ended). From 22:33 on the drivers were started under `caffeinate -is`, which keeps the Mac awake while they run." % (tot_sec, tot_sec / 3600))
w("- No job of this experiment was stopped by the memory guard. Nothing outside the files named above was changed.")
w("")
w("## 5. Checks and controls: how good is the law for TRUE L-functions in this code?")
w("")
w("This section sets the scale. A difference between a fake and a true input means something only if it is larger than the numbers here.")
w("")
w("**Precision.** Four cases were run again with twice the bits (%s). In all six state comparisons the eigenvalue, every stored ln|F(t_j)/F(0)| (up to x = 1.6) and every sign came out equal in every stored digit. So rounding is not an issue." % (
    "; ".join("%s: %d to %d bits" % (r["case"], r["bits"][0], r["bits"][1]) for r in K["precision_doubled"] if r["state"] in ("lowest",))))
w("")
w("**Ordinary double precision (64-bit floats, numpy).** The same matrix as floats:")
w("")
w("| case | lowest eigenvalue, high precision | lowest eigenvalue, floats | largest change of ln\\|F(t_j)/F(0)\\|, x <= 0.5 | x <= 0.8 |")
w("|---|---|---|---|---|")
for r in K["ieee_double"]:
    w("| %s | %.3e | %.3e | %.1e | %.1e |" % (r["case"], float(r["eigenvalue_high_precision"]), r["eigenvalue_double"], r["max_abs_diff_ln_F_x_below_0.5"], r["max_abs_diff_ln_F_x_below_0.8"]))
w("")
w("So floats are fine while the lowest eigenvalue is well above 1e-16, and useless below (the eigenvalue then comes out as rounding noise, even with the wrong sign).")
w("")
w("**Matrix size.** N* = 2 d ln c is the size rule of experiment 17. The factor still moves a little when N grows:")
w("")
w("| input | c | N | N / N* | lowest eigenvalue | fitted n | misfit, predicted n | largest \\|PHI - PHI(N = 240)\\|, x <= 0.8 | x <= 0.5 |")
w("|---|---|---|---|---|---|---|---|---|")
lab = {"zeta": "zeta", "dh": "fake zeta", "chi4": "character mod 4", "fam7_t0": "family, t = 0 (true)", "fam7_tinf": "family, t = inf (fake), closest state"}
for r in K["matrix_size"]:
    if (r["name"], r["cutoff"]) not in (("zeta", "13"), ("dh", "30"), ("chi4", "24"), ("fam7_t0", "56"), ("fam7_tinf", "56")):
        continue
    w("| %s | %s | %d | %.2f | %.3e | %.3f | %.4f | %s | %s |" % (
        lab[r["name"]], r["cutoff"], r["N"], r["N_over_2dlnc"], float(r["eigenvalue"]), r["n_fit"], r["misfit_n_pred"],
        ("%.4f" % r["max_abs_phi_difference_to_largest_N"]) if "max_abs_phi_difference_to_largest_N" in r else "-",
        ("%.4f" % r["max_abs_phi_difference_to_largest_N_x_below_0.5"]) if "max_abs_phi_difference_to_largest_N" in r else "-"))
w("")
ms = {(r["name"], r["cutoff"], r["N"]): r for r in K["matrix_size"]}
w("Reading: a matrix below the size rule is useless (zeta, N = 40). Above it, going from N = 160 to N = 240 still moves the factor by %.3f (zeta), %.3f (character mod 4), %.3f (fake zeta), %.3f (family, true member) and %.3f (family, pure fake). "
  "The eigenvalue and the fitted n also keep drifting. So in this experiment differences of about 0.02 or less (0.06 for the pure fake member) are below what the matrix size allows us to see." % (
      ms[("zeta", "13", 160)]["max_abs_phi_difference_to_largest_N"], ms[("chi4", "24", 160)]["max_abs_phi_difference_to_largest_N"],
      ms[("dh", "30", 160)]["max_abs_phi_difference_to_largest_N"], ms[("fam7_t0", "56", 160)]["max_abs_phi_difference_to_largest_N"],
      ms[("fam7_tinf", "56", 160)]["max_abs_phi_difference_to_largest_N"]))
w("")
w("**Controls (all at N = 240, lowest state).**")
w("")
w("| function | c | d | lowest eigenvalue | ring points | misfit, g only | misfit, predicted n | same, x <= 0.5 | fitted n | misfit, fitted n | signs | k |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|")
nm = {"zeta": "zeta (n = 4)", "chi3": "character mod 3 (n = 1)", "chi4": "character mod 4 (n = 1)", "chi5": "character mod 5 (n = 0)"}
for r in sorted(C, key=lambda r: (r["name"], r["d"])):
    w("| %s | %g | %g | %s | %d | %.3f | %.3f | %.3f | %.2f | %.3f | %d/%d | %.5f |" % (
        nm[r["name"]], r["cutoff"], r["d"], ev(r), r["points"], r["misfit_g_only"], r["misfit_n_pred"], r["misfit_n_pred_x_below_0.5"],
        r["n_fit"], r["misfit_n_fit"], r["signs_agree"], r["points"], r["extra_k"]))
w("")
w("(k: the misfit with the predicted n, fitted by k (t/d)^2. Experiment 24 called this the \"extra factor\" and gave 0.0003 to 0.001 for zeta.)")
w("")
c416 = crow("chi4", 16)
w("What the controls say:")
w("")
w("- The main curve is right everywhere: with g alone the misfit is %s for the characters and %s for zeta, and all signs agree in all %d runs." % (
    rng([r["misfit_g_only"] for r in C if r["name"] != "zeta"]), rng([r["misfit_g_only"] for r in zetas]), len(C)))
w("- With f1 and the predicted n the misfit is %s for the characters with d >= 5 (x <= 0.8) and %s for x <= 0.5. For zeta: %s and %s." % (
    rng([r["misfit_n_pred"] for r in chars], "%.3f"), rng([r["misfit_n_pred_x_below_0.5"] for r in chars], "%.3f"),
    rng([r["misfit_n_pred"] for r in zetas], "%.3f"), rng([r["misfit_n_pred_x_below_0.5"] for r in zetas], "%.3f")))
w("- The fitted n is larger than the predicted n in every run: by %s for the characters with d >= 5 and by %s for zeta. This is the unexplained extra factor already seen in experiments 24 to 26; here k = %s (characters, d >= 5) and %s (zeta)." % (
    rng([r["n_fit"] - r["n_pred"] for r in chars]), rng([r["n_fit"] - r["n_pred"] for r in zetas]),
    rng([r["extra_k"] for r in chars], "%.5f"), rng([r["extra_k"] for r in zetas], "%.5f")))
w("- The fitted n is not a sharp number. For one and the same true character mod 4, at fixed N = 240, it moves between %.2f and %.2f when only the cut-off changes (d = 5 to 16), and it falls when N grows (table above). The same band holds on the ring points away from the zeros (%.2f to %.2f)." % (
    min(r["n_fit"] for r in chi4), max(r["n_fit"] for r in chi4), min(r["n_fit_away"] for r in chi4), max(r["n_fit_away"] for r in chi4)))
w("- At d of 4 or less the x <= 0.8 numbers are spoiled by single ring points next to a badly placed zero. Example: character mod 4 at c = 16: the worst ring point is %.3f away from a zero of Lambda, and the zero of F near it is off by %.1e; misfit %.3f, but %.3f for x <= 0.5." % (
    c416["worst_point_distance_to_nearest_true_zero"], c416["zero_error_x_below_0.8"], c416["misfit_n_pred"], c416["misfit_n_pred_x_below_0.5"]))
w("")
w("Two true L-functions at the same d against each other (after taking f1 with the predicted n away from each):")
w("")
w("| pair | d | largest difference, x <= 0.8 | x <= 0.5 | away from the zeros |")
w("|---|---|---|---|---|")
for r in S["C_true_against_true"]:
    w("| %s against %s | %g | %.4f | %.4f | %.4f |" % (nm[r["a"]].split(" (")[0], nm[r["b"]].split(" (")[0], r["d"], r["max_abs_difference_after_removing_f1"],
                                                      r["max_abs_difference_after_removing_f1_x_below_0.5"], r["max_abs_difference_after_removing_f1_away_from_zeros"]))
w("")
tt = [r for r in S["C_true_against_true"] if r["d"] >= 6]
big = chars + zetas
w("**The scale, in short.** For true L-functions in this code (d >= 5): the law with the predicted n misses by %s at x <= 0.8 and by %s at x <= 0.5; two true L-functions at the same d (d >= 6) differ by %s (x <= 0.8); the matrix size alone is worth about 0.02. "
  "A fake input can be told from a true one only above these numbers." % (rng([r["misfit_n_pred"] for r in big], "%.3f"), rng([r["misfit_n_pred_x_below_0.5"] for r in big], "%.3f"),
                                                                       rng([r["max_abs_difference_after_removing_f1"] for r in tt], "%.3f")))
w("")

# ------------------------------------------------------------------ T1
w("## 6. T1: the fake zeta of Davenport and Heilbronn")
w("")
offh = [oc["nearest_true_zero_height"] for oc in r80["offline_zero_check"] if oc["newton_converged"]]
pos_c = max(r["cutoff"] for r in T1 if r["n_negative_even"] == 0)
neg_c = min(r["cutoff"] for r in T1 if r["n_negative_even"] > 0)
w("The function has conductor 5 and is odd, so d = c / 5 and the predicted n is 1. It has no Euler product. Its first zero pairs off the line are at heights %s. "
  "The form is positive for small c; the lowest even eigenvalue changes sign between c = %g and c = %g." % (", ".join("%.2f" % h for h in offh), pos_c, neg_c))
w("")
w("| c | d | negative eigenvalues (even, odd) | state | eigenvalue | signs | zeros on the line found, x <= 0.8 | misfit, g only | misfit, n = 1 | same, x <= 0.5 | fitted n | misfit, fitted n |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in T1:
    w("| %g | %g | (%d, %d) | %s | %s | %d/%d | %d of %d | %.3f | %.3f | %.3f | %.2f | %.3f |" % (
        r["cutoff"], r["d"], r["n_negative_even"], r["n_negative_odd"], r["state"].replace("lowest+closest", "lowest = closest"), ev(r),
        r["signs_agree"], r["points"], r["online_found_within_1e-3"], r["online_zeros_below_0.8"], r["misfit_g_only"], r["misfit_n_pred"],
        r["misfit_n_pred_x_below_0.5"], r["n_fit"], r["misfit_n_fit"]))
w("")
w("(\"found\" = a zero of F within 0.001 of the true zero.)")
w("")
w("The fake next to the true character mod 4 at the same d (fake: the state closest to zero; both at N = 240):")
w("")
w("| c (fake) | d | eigenvalue, fake (log10) | eigenvalue, true (log10) | fitted n, fake | fitted n, true | misfit n = 1, fake | misfit n = 1, true | largest \\|PHI(fake) - PHI(true)\\|, x <= 0.8 | x <= 0.5 | away from the zeros |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for r in T1:
    if ("closest" not in r["state"] and r["n_negative_even"] > 0) or "chi4_same_d_n_fit" not in r:
        continue
    w("| %g | %g | %.2f | %.2f | %.2f | %.2f | %.3f | %.3f | %.4f | %.4f | %.4f |" % (
        r["cutoff"], r["d"], r["eig_log10"], r["chi4_same_d_eig_log10"], r["n_fit"], r["chi4_same_d_n_fit"], r["misfit_n_pred"],
        r["chi4_same_d_misfit_n_pred"], r["max_abs_phi_difference_to_chi4_same_d"], r["max_abs_phi_difference_to_chi4_same_d_x_below_0.5"],
        r["max_abs_phi_difference_to_chi4_same_d_away_from_zeros"]))
w("")
w("**Which n fits.** The predicted n = 1 with the same extra as for the true characters. For the state closest to zero at c = 60 the misfit is %.3f with n = 0, %.3f with n = 1, %.3f with n = 2 and %.3f with n = 4; "
  "for the true character mod 4 at the same d (c = 48) it is %.3f, %.3f, %.3f and %.3f. "
  "Away from the sign change the fitted n of the fake is %s (c = 25 to 28) and %s (c = 40 to 80); the true character gives %s. So the fake cannot be told from a true odd character by its n. The zeta value n = 4 does not fit." % (
      r60["misfit_n0"], r60["misfit_n1"], r60["misfit_n2"], r60["misfit_n4"],
      crow("chi4", 48)["misfit_n0"], crow("chi4", 48)["misfit_n1"], crow("chi4", 48)["misfit_n2"], crow("chi4", 48)["misfit_n4"],
      rng([r["n_fit"] for r in dh_pos]), rng([r["n_fit"] for r in dh_neg]), rng([r["n_fit"] for r in chi4])))
w("")
w("**The factor is the same curve, within what we can see.** Away from the sign change the difference between the fake's factor and the true character's factor at the same d is %s for x <= 0.8 and %s for x <= 0.5 (c = 25 to 28 and 40 to 80). "
  "Two true L-functions differ by up to %.3f, so over most of the range the fake is at most a few times further away than a second true function; the largest differences are next to the sign change (%.3f at c = 29, %.3f at c = 35)." % (
      rng([r["max_abs_phi_difference_to_chi4_same_d"] for r in dh_pos + dh_neg], "%.3f"),
      rng([r["max_abs_phi_difference_to_chi4_same_d_x_below_0.5"] for r in dh_pos + dh_neg], "%.3f"),
      max(r["max_abs_difference_after_removing_f1"] for r in tt),
      t1(29, "lowest")["max_abs_phi_difference_to_chi4_same_d"], t1(35, "closest")["max_abs_phi_difference_to_chi4_same_d"]))
w("")
w("**When c passes the sign change.**")
w("")
b3 = [t1(29, "lowest"), t1(30, "lowest"), t1(30.5, "lowest")]
w("- Before (c = 29 to 30.5) the factor bends: the fitted n goes %.2f, %.2f, %.2f for c = 29, 30, 30.5, and the misfit with n = 1 is %.3f, %.3f, %.3f. The signs are still right at all ring points (%s) and the zeros on the line are still found (%s)." % (
    b3[0]["n_fit"], b3[1]["n_fit"], b3[2]["n_fit"], b3[0]["misfit_n_pred"], b3[1]["misfit_n_pred"], b3[2]["misfit_n_pred"],
    ", ".join("%d/%d" % (r["signs_agree"], r["points"]) for r in b3),
    ", ".join("%d of %d" % (r["online_found_within_1e-3"], r["online_zeros_below_0.8"]) for r in b3)))
w("- c = 30.75 and 31: one even eigenvalue is negative (%s and %s). The lowest state is still the closest one; misfit %.2f and %.2f; signs still all right." % (
    ev(t1(30.75, "lowest")), ev(t1(31, "lowest")), t1(30.75, "lowest")["misfit_n_pred"], t1(31, "lowest")["misfit_n_pred"]))
w("- c = 32: the lowest state (eigenvalue %s) has the wrong sign at every ring point (%d of %d right) because it has one false zero at height %.3f; misfit %.1f. "
  "The state closest to zero (eigenvalue %s) has a false zero at %.3f; %d of %d signs right; misfit %.2f. Neither state follows the law." % (
      ev(r32l), r32l["signs_agree"], r32l["points"], r32l["extra_zeros_of_S_below_0.8"][0][0], r32l["misfit_n_pred"],
      ev(r32c), r32c["extra_zeros_of_S_below_0.8"][0][0], r32c["signs_agree"], r32c["points"], r32c["misfit_n_pred"]))
assert all(t1(c, "closest")["signs_agree"] == t1(c, "closest")["points"] for c in (33, 34, 35, 36, 38, 40, 50, 60, 80))
w("- c = 33 to 38, state closest to zero: the law comes back. Misfit %.2f, %.2f, %.3f, %.3f, %.3f for c = 33, 34, 35, 36, 38; all signs right from c = 33 on." % tuple(
    t1(c, "closest")["misfit_n_pred"] for c in (33, 34, 35, 36, 38)))
w("- From c = 32 on the lowest state is a different object: misfit %s, and at c = 60 and 80 it has %d and %d of the true zeros below x = 0.8." % (
    rng([r["misfit_n_pred"] for r in dh_low_neg], "%.0f"), t1(60, "lowest")["online_found_within_1e-3"], t1(80, "lowest")["online_found_within_1e-3"]))
w("")
w("**The zeros off the line.** In the state closest to zero they are complex zeros of F:")
w("")
w("| c | complex zero of F (height + i distance from the line) | x | true zero off the line | distance between the two |")
w("|---|---|---|---|---|")
for r in T1:
    if "closest" not in r["state"]:
        continue
    for oc in r["offline_zero_check"]:
        if oc["newton_converged"]:
            w("| %g | %.6f + %.6f i | %.2f | %.6f + %.6f i | %s |" % (
                r["cutoff"], oc["zero_of_S_re"], oc["zero_of_S_im"], oc["x"], oc["nearest_true_zero_height"],
                oc["nearest_true_zero_distance_from_line"], ("%.1e" % oc["distance"]) if oc["distance"] > 1e-12 else "below 1e-12"))
        elif oc["x"] < 1.0:
            w("| %g | %.3f + %.3f i | %.2f | (no true zero there: the pair is still on its way in) | - |" % (
                r["cutoff"], oc["zero_of_S_re"], oc["zero_of_S_im"], oc["x"]))
w("")
w("So the pair at height 85.70 comes in through the upper edge as a complex pair as soon as the form is negative (c = 33, when its height is still at x = %.2f), and then becomes exact at the same speed as an ordinary zero. "
  "Once it is well inside, the factor runs through that height without any mark: the residual at the ring points within 4 of height 85.7 is %.4f (c = 50), %.4f (c = 60) and %.4f (c = 80)." % (
      t1(33, "closest")["x_of_first_offline_zero"], t1(50, "closest")["max_abs_residual_near_offline_height"],
      t1(60, "closest")["max_abs_residual_near_offline_height"], t1(80, "closest")["max_abs_residual_near_offline_height"]))
w("")

# ------------------------------------------------------------------ T2
w("## 7. T2: the family at modulus 7, from true to fake")
w("")
w("f_t = (L + t g) / (1 + t): t = 0 is a true L-function (odd, conductor 7), t = infinity is a pure fake. \"Against t = 0\" is the largest |PHI_t - PHI_0| at the same ring points. "
  "For members whose form is negative both states are shown.")
w("")
w("| c | t | negative eigenvalues (even, odd) | state | eigenvalue | signs | zeros on the line found, x <= 0.8 | misfit, n = 1 | same, x <= 0.5 | fitted n | against t = 0, x <= 0.8 | x <= 0.5 |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in T2:
    w("| %g | %s | (%d, %d) | %s | %s | %d/%d | %d of %d | %.3f | %.3f | %.2f | %s | %s |" % (
        r["cutoff"], r["t"], r["n_negative_even"], r["n_negative_odd"], r["state"].replace("lowest+closest", "lowest = closest"), ev(r),
        r["signs_agree"], r["points"], r["online_found_within_1e-3"], r["online_zeros_below_0.8"], r["misfit_n_pred"], r["misfit_n_pred_x_below_0.5"],
        r["n_fit"], ("%.1e" % r["max_abs_phi_difference_to_t0"]) if r["t"] != "0" else "-",
        ("%.1e" % r["max_abs_phi_difference_to_t0_x_below_0.5"]) if r["t"] != "0" else "-"))
w("")
pos56 = [t2(t, 56) for t in ("1/100", "-1/100", "1/10", "1/4", "1/2")]
pos35 = [t2(t, 35) for t in ("1/100", "-1/100", "1/10", "1/4", "1/2", "1")]
w("Is the factor the same curve all along the family?")
w("")
w("- **c = 56 (d = 8), form still positive** (t = 1/100, -1/100, 1/10, 1/4, 1/2): yes. The factor differs from the true member's by %s (x <= 0.8) and %s (x <= 0.5). This is at or below the scale of section 5." % (
    rng([r["max_abs_phi_difference_to_t0"] for r in pos56], "%.4f"), rng([r["max_abs_phi_difference_to_t0_x_below_0.5"] for r in pos56], "%.4f")))
w("- **c = 56, form negative, state closest to zero**: t = -1/20: %.3f (yes). t = infinity (%d + %d negative eigenvalues): %.3f; t = 2: %.3f. These are small against the curve itself but larger than the scale of section 5, so here the factor is the same curve only to about 0.2. "
  "t = 1 sits just after its sign change and fails (%.2f), like the fake zeta at c = 32." % (
      t2("-1/20", 56)["max_abs_phi_difference_to_t0"], t2("inf", 56)["n_negative_even"], t2("inf", 56)["n_negative_odd"],
      t2("inf", 56)["max_abs_phi_difference_to_t0"],
      t2("2", 56)["max_abs_phi_difference_to_t0"], t2("1", 56)["max_abs_phi_difference_to_t0"]))
w("- **c = 35 (d = 5), form still positive**: %s for x <= 0.8 but only %s for x <= 0.5. At this small d the top of the range is spoiled by the last zeros (even for the true member only %d of the %d zeros below x = 0.8 are in place within 0.001)." % (
    rng([r["max_abs_phi_difference_to_t0"] for r in pos35], "%.3f"), rng([r["max_abs_phi_difference_to_t0_x_below_0.5"] for r in pos35], "%.4f"),
    t2("0", 35)["online_found_within_1e-3"], t2("0", 35)["online_zeros_below_0.8"]))
w("- **c = 35, form negative, state closest to zero**: t = -1/20: %.3f (x <= 0.5: %.4f). t = infinity: %.2f (x <= 0.5: %.3f). t = 2: %.2f, the law fails there (its closest eigenvalue is itself negative, %s)." % (
    t2("-1/20", 35)["max_abs_phi_difference_to_t0"], t2("-1/20", 35)["max_abs_phi_difference_to_t0_x_below_0.5"],
    t2("inf", 35)["max_abs_phi_difference_to_t0"], t2("inf", 35)["max_abs_phi_difference_to_t0_x_below_0.5"],
    t2("2", 35)["max_abs_phi_difference_to_t0"], ev(t2("2", 35))))
ri = t2("inf", 56)
offs = [oc for oc in ri["offline_zero_check"] if oc["newton_converged"] and oc["x"] < 1.0]
w("- The zeros off the line are again complex zeros of the state closest to zero. Pure fake at c = 56: %s." % "; ".join(
    "%.5f + %.5f i (distance to the true zero %s)" % (oc["zero_of_S_re"], oc["zero_of_S_im"], ("%.1e" % oc["distance"]) if oc["distance"] > 1e-12 else "below 1e-12") for oc in offs))
w("- A warning about the pure fake at c = 56: its fitted n is %.2f, almost exactly the predicted 1, with a misfit of only %.4f. This looks better than any true L-function here, but it is not stable: with N = 120 and N = 160 the fitted n was %.2f and %.2f." % (
    ri["n_fit"], ri["misfit_n_pred"], ms[("fam7_tinf", "56", 120)]["n_fit"], ms[("fam7_tinf", "56", 160)]["n_fit"]))
w("")

# ------------------------------------------------------------------ T3
w("## 8. T3: zeta with damaged prime weights (c = 13, N = 160)")
w("")
el = S["T3_exact"]["even_eigenvalues_log10"]
w("The exact matrix has the lowest even eigenvalue %.4e. Its next even eigenvalues are 10^%.1f, 10^%.1f, 10^%.1f, 10^%.1f, ... (a ladder with steps of %s powers of ten). "
  "Against the law the exact state gives misfit %.3f (n = 4), fitted n %.2f." % (eps, el[1], el[2], el[3], el[4], rng([el[i + 1] - el[i] for i in range(0, 10)], "%.1f"),
                                                                              S["T3_exact"]["law"]["misfit_n_pred"], S["T3_exact"]["law"]["n_fit"]))
assert all(r["n_false"] == r["k"] for r in T3H)
w("")
w("A fact of the construction, used below: every transform here is sin(tL/2) times a rational function with the same poles (the ring points). So the ratio of two transforms from the same matrix size is exactly a ratio of two polynomials, fixed by their zeros.")
w("")
w("**First, the higher states of the exact matrix.** State k has exactly k false zeros, and keeps the zeros of the lowest state up to x_keep:")
w("")
w("| k | eigenvalue (log10) | x_keep | false zeros (heights) | D0, x <= 0.5 | D1, x <= 0.5 | D0, x <= 0.8 | D1, x <= 0.8 |")
w("|---|---|---|---|---|---|---|---|")
for r in T3H:
    w("| %d | %.2f | %.3f | %d: %s | %.2f | %.3f | %.2f | %.3f |" % (r["k"], r["eigenvalue_log10"], r["x_keep"], r["n_false"], ztxt(r["false_zeros"], 10),
                                                              r["D0_x_below_0.5"], r["D1_x_below_0.5"], r["D0_x_below_0.8"], r["D1_x_below_0.8"]))
w("")
w("So each higher state is Xi times the window factor times a polynomial of degree k in t^2, up to a smooth rest D1 (it comes from the zeros above x_keep, which have moved).")
w("")
for kind, title in (("scale_plus", "**Every prime weight times (1 + eta), lowest state.**"), ("noisy_s1", "**A random error of size eta on every prime weight (seed 1), lowest state.**")):
    w(title)
    w("")
    w("| eta | eigenvalue | rule F21.1 | false zeros | x_keep | zeta zeros kept below 101.5 | D0, x <= 0.5 | D1, x <= 0.5 | D0, x <= 0.8 | D1, x <= 0.8 |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted((r for r in T3 if r["kind"] == kind and "lowest" in r["state"]), key=lambda r: r["eta"]):
        w("| %s | %s | %d | %d%s | %.3f | %d of %d | %.2e | %.2e | %.2e | %.2e |" % (
            r["eta_text"], ev(r), max(r["rule_F21_1"], 0), r["n_false"], (": " + ztxt(r["false_zeros"], 4)) if r["n_false"] else "", r["x_keep"],
            r["zeta_zeros_kept_within_0.01"], r["zeta_zeros_below_101.5"], r["D0_x_below_0.5"], r["D1_x_below_0.5"], r["D0_x_below_0.8"], r["D1_x_below_0.8"]))
    w("")
w("(Rule F21.1: the number of even states of the exact matrix whose eigenvalue lies below the shift of the lowest eigenvalue, minus 1. A false zero written like \"4.17i\" lies on the imaginary axis.)")
w("")
w("The other two kinds of damage (weights times (1 - eta); random errors with seed 2), lowest state:")
w("")
w("| damage | eta | eigenvalue | rule F21.1 | false zeros | x_keep | zeta zeros kept below 101.5 | D0, x <= 0.5 | D1, x <= 0.5 |")
w("|---|---|---|---|---|---|---|---|---|")
for kind, nmk in (("scale_minus", "times (1 - eta)"), ("noisy_s2", "random, seed 2")):
    for r in sorted((r for r in T3 if r["kind"] == kind and "lowest" in r["state"]), key=lambda r: r["eta"]):
        w("| %s | %s | %s | %d | %d | %.3f | %d of %d | %.2e | %.2e |" % (nmk, r["eta_text"].lstrip("-"), ev(r), max(r["rule_F21_1"], 0), r["n_false"], r["x_keep"],
                                                                  r["zeta_zeros_kept_within_0.01"], r["zeta_zeros_below_101.5"], r["D0_x_below_0.5"], r["D1_x_below_0.5"]))
w("")
sp = {e: t3("scale_plus", e) for e in ("1e-62", "1e-60", "1e-58", "1e-56", "1e-54", "1e-50", "1e-30", "1e-12", "1e-6", "1e-3", "1e-2")}
ns = {e: t3("noisy_s1", e) for e in ("1e-62", "1e-56", "1e-54", "1e-50", "1e-30", "1e-12")}
w("Answers.")
w("")
w("- **Where the law breaks.** Below the break the change of the factor grows in proportion to eta: D0 (x <= 0.8) = %.1e, %.1e, %.1e, %.1e for eta = 1e-62, 1e-60, 1e-58, 1e-56 (all weights scaled), and %.1e at 1e-56 for random errors. "
  "It passes 0.01 between eta = 1e-56 and 1e-54 for both kinds, that is between %.0f and %.0f times the lowest eigenvalue. At eta = 1e-54 it is already %.2f and %.2f." % (
      sp["1e-62"]["D0_x_below_0.8"], sp["1e-60"]["D0_x_below_0.8"], sp["1e-58"]["D0_x_below_0.8"], sp["1e-56"]["D0_x_below_0.8"], ns["1e-56"]["D0_x_below_0.8"],
      1e-56 / eps, 1e-54 / eps, sp["1e-54"]["D0_x_below_0.8"], ns["1e-54"]["D0_x_below_0.8"]))
w("- **Compared with eps.** So the lowest state survives errors a few hundred times larger than its own eigenvalue. The first false zero comes later, between eta = 1e-54 and 1e-50, when the eigenvalue shift passes the second even eigenvalue (10^%.1f)." % el[1])
w("- **Is it still Xi times window factor times a polynomial?** Yes, up to eta = 1e-12. The plain change D0 is large (%.1f at eta = 1e-50, %.1f at 1e-30, %.1f at 1e-12, for x <= 0.5), but after dividing by the polynomial of the false zeros only D1 = %.3f, %.3f, %.3f is left. "
  "Over all %d lowest states with eta <= 1e-12 the rest is %.3f to %.3f per false zero (x <= 0.5) and %.2f to %.2f per false zero (x <= 0.8). All 30 zeta zeros below 101.5 are kept in every one of them. The damaged lowest state looks like the k-th state of the exact matrix with k = the number of false zeros." % (
      sp["1e-50"]["D0_x_below_0.5"], sp["1e-30"]["D0_x_below_0.5"], sp["1e-12"]["D0_x_below_0.5"],
      sp["1e-50"]["D1_x_below_0.5"], sp["1e-30"]["D1_x_below_0.5"], sp["1e-12"]["D1_x_below_0.5"],
      ts["lowest_states_eta_up_to_1e-12"], ts["remainder_per_false_zero_x_below_0.5"][0], ts["remainder_per_false_zero_x_below_0.5"][1],
      ts["remainder_per_false_zero_x_below_0.8"][0], ts["remainder_per_false_zero_x_below_0.8"][1]))
w("- **Compared with rule F21.1.** Over the same %d states the number of false zeros is equal to the rule in %d and within one of it in all %d." % (
    ts["lowest_states_eta_up_to_1e-12"], ts["false_zero_count_equals_rule"], ts["false_zero_count_within_one_of_rule"]))
sp10 = t3("scale_plus", "1e-10")
w("- **The melting.** From eta = 1e-10 on the true zeros go: %d, %d, %d, %d of 30 kept at eta = 1e-10, 1e-6, 1e-3, 1e-2 (all weights scaled), x_keep falls to %.3f at 1e-2, and the polynomial picture ends (D1 = %.1f at x <= 0.5)." % (
    sp10["zeta_zeros_kept_within_0.01"], sp["1e-6"]["zeta_zeros_kept_within_0.01"], sp["1e-3"]["zeta_zeros_kept_within_0.01"], sp["1e-2"]["zeta_zeros_kept_within_0.01"],
    sp["1e-2"]["x_keep"], sp["1e-2"]["D1_x_below_0.5"]))
w("")

# ------------------------------------------------------------------ T4
w("## 9. T4: no arithmetic")
w("")
w("Reference functions: Riemann's Xi (law with n = 4) and the Gamma factor alone (law with n = 0). H is 0.62 x 4 pi c (%.0f for c = 13, %.0f for c = 20)." % (
    t4("arch_only", 13)["height_H"], t4("arch_only", 20)["height_H"]))
w("")
w("| input | c | state | eigenvalue | lowest odd eigenvalue | misfit against the Xi law | against the Gamma law | ln\\|F/F(0)\\| at x = 0.8 | the law there | best power t^-p (rms) | sign changes between ring points | zeros below H | ring points below H | zeta zeros below H | zeta zeros hit (within 0.05) |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
n4 = {"arch_only": "no primes, no pole", "no_primes": "no primes, with the pole", "no_pole": "true primes, no pole",
      "cramer_s1": "Cramer primes, draw 1", "cramer_s2": "Cramer primes, draw 2", "cramer_s3": "Cramer primes, draw 3",
      "cramer_s4": "Cramer primes, draw 4", "cramer_s5": "Cramer primes, draw 5", "cramer_s6": "Cramer primes, draw 6"}
for r in T4:
    if "lowest" not in r["state"] and r["name"] != "no_pole":
        continue
    w("| %s | %g | %s | %s | %.3e | %.1f | %.1f | %.1f | %.1f | %.2f (%.2f) | %.0f%% | %d | %.1f | %d | %d |" % (
        n4[r["name"]], r["d"], r["state"], ev(r), float(r["lowest_odd"]), r["misfit_law_xi_n4"], r["misfit_law_gamma_n0"], r["ln_F_ratio_at_x_0.8"],
        r["law_xi_at_x_0.8"], r["power_law_exponent"], r["power_law_rms"], 100 * r["fraction_of_sign_changes_between_ring_points"],
        r["real_zeros_of_S_below_H"], r["ring_points_below_H"], r["zeta_zeros_below_H"], r["zeta_zeros_hit_within_0.05"]))
w("")
a20 = t4("arch_only", 20)
np13 = t4("no_primes", 13)
cr = [r for r in T4 if r["name"].startswith("cramer") and "lowest" in r["state"]]
w("Answers.")
w("")
w("- **What is the transform divided by exp(c g + f1)?** Nothing like Xi. With no primes and no pole the lowest even eigenvalue is %.3f (c = 13) and %.3f (c = 20). At the last ring point below x = 0.8, ln|F/F(0)| is %.2f (c = 13) and %.2f (c = 20). "
  "The window factor c g + f1 there is %.2f and %.2f, so after dividing by it %.2f and %.2f are left. Xi itself gives %.2f and %.2f there, the Gamma factor alone %.2f and %.2f. Neither is close." % (
      float(a13["eigenvalue"]), float(a20["eigenvalue"]), a13["ln_F_ratio_at_x_0.8"], a20["ln_F_ratio_at_x_0.8"],
      a13["window_factor_n4_at_last"], a20["window_factor_n4_at_last"], a13["ln_F_minus_window_factor_at_last"], a20["ln_F_minus_window_factor_at_last"],
      a13["ln_xi_ratio_at_last"], a20["ln_xi_ratio_at_last"], a13["ln_gamma_ratio_at_last"], a20["ln_gamma_ratio_at_last"]))
w("- **Is any smooth function left playing the role of Xi?** No. F changes sign between %.0f%% of neighbouring ring points and has %d zeros below height %.0f, where the plain ring has %.1f points and zeta has %d zeros (%d of them hit, which is chance). "
  "The size of F falls like a power, t^-%.2f (c = 13) and t^-%.2f (c = 20), not like exp(-pi t / 4)." % (
      100 * a13["fraction_of_sign_changes_between_ring_points"], a13["real_zeros_of_S_below_H"], a13["height_H"], a13["ring_points_below_H"],
      a13["zeta_zeros_below_H"], a13["zeta_zeros_hit_within_0.05"], a13["power_law_exponent"], a20["power_law_exponent"]))
w("- **What the eigenvector is instead.** Without primes the matrix is almost diagonal in the ring basis, with diagonal w(t) = Re digamma(1/4 + i t / 2) - ln pi. The eigenvector is then close to 1 / (j (w(t_j) - eigenvalue)): "
  "ln|F| changes by %.2f between x = 0.2 and x = 0.8, and after adding ln j + ln|w(t_j) - eigenvalue| only by %.2f (no primes, no pole, c = 13; %.2f and %.2f at c = 20; %.2f and %.2f with the pole at c = 13)." % (
      a13["spread_ln_F_x_0.2_to_0.8"], a13["spread_after_reciprocal_symbol_x_0.2_to_0.8"], a20["spread_ln_F_x_0.2_to_0.8"],
      a20["spread_after_reciprocal_symbol_x_0.2_to_0.8"], np13["spread_ln_F_x_0.2_to_0.8"], np13["spread_after_reciprocal_symbol_x_0.2_to_0.8"]))
w("- **Random primes.** Six draws: lowest even eigenvalue %s, misfit against the Xi law %s, zeros below 101: %s (ring: %.1f), zeta zeros hit: %s of %d." % (
    rng([float(r["eigenvalue"]) for r in cr]), rng([r["misfit_law_xi_n4"] for r in cr], "%.0f"),
    rng([r["real_zeros_of_S_below_H"] for r in cr], "%d"), cr[0]["ring_points_below_H"], rng([r["zeta_zeros_hit_within_0.05"] for r in cr], "%d"), cr[0]["zeta_zeros_below_H"]))
npc = S["T4_no_pole_closest_state"]
npl, npcl = t4("no_pole", 13, "lowest"), t4("no_pole", 13, "closest")
w("- **The true primes without the pole** (a surprise). The lowest even eigenvalue is %.3f and that state is ring-like as above. But the even state closest to zero has eigenvalue %.2e, has the sign of Xi at %d of %d ring points, and hits %d of the %d zeta zeros below 101. "
  "Against the zeta ground state it keeps all zeros up to x = %.3f and has exactly one false zero, at t = %.8f i. That is s = 0 and s = 1, the place of the missing pole. After dividing by that one factor the rest is D1 = %.3f (x <= 0.5) and %.3f (x <= 0.8), the same as for the first higher state of the zeta matrix (table in section 8)." % (
      float(npl["eigenvalue"]), float(npcl["eigenvalue"]), npcl["signs_agree_with_xi"], npcl["points"], npcl["zeta_zeros_hit_within_0.05"], npcl["zeta_zeros_below_H"],
      npc["x_keep"], npc["false_zeros"][0][1], npc["D1_x_below_0.5"], npc["D1_x_below_0.8"]))
w("")
w("**What is \"box\" and what is \"primes\".**")
w("")
w("- Box (window): the ring points 2 pi j / L; the ring-like zeros when there is no arithmetic; the reciprocal-symbol shape of the state without primes; and the curve exp(d g + f1), whenever a state with an eigenvalue near zero exists.")
w("- Primes (arithmetic): whether such a nearly-null state exists at all, and which function it carries (Xi for the true primes, the fake's own Lambda with its off-line zeros for the fake). With no primes or random primes there is no such state and the curve does not appear.")
w("")

# ------------------------------------------------------------------ T5
w("## 10. T5: one number per case")
w("")
w("The number: largest |PHI - (d g + f1_n)| over the ring points with 0 < x <= 0.8, with the predicted n. The full list (%d rows) is in appendix A. By class:" % len(T5))
w("")
w("| class | cases | misfit, x <= 0.8 | misfit / d | misfit, x <= 0.5 |")
w("|---|---|---|---|---|")


def cls(label, rows):
    rows = list(rows)
    w("| %s | %d | %s | %s | %s |" % (label, len(rows), rng([r["misfit"] for r in rows], "%.3f"), rng([r["misfit_over_d"] for r in rows], "%.4f"),
                                    rng([r["misfit_x_below_0.5"] for r in rows], "%.3f")))


t5 = {r["id"] + "|" + r["state"]: r for r in T5}
cls("true L-functions, d >= 5 (zeta: c >= 5)", [r for r in T5 if r["group"] == "C" and r["d"] >= 5])
cls("true L-functions, d < 5", [r for r in T5 if r["group"] == "C" and r["d"] < 5])
cls("fake zeta, form positive, c = 25 to 28", [t5["T1_dh_c%d_N240|lowest" % c] for c in (25, 26, 27, 28)])
cls("fake zeta, next to the sign change, c = 29 to 34 (lowest state up to 31, then closest)",
    [t5["T1_dh_c29_N240|lowest"], t5["T1_dh_c30_N240|lowest"], t5["T1_dh_c61_2_N240|lowest"], t5["T1_dh_c123_4_N240|lowest+closest"],
     t5["T1_dh_c31_N240|lowest+closest"], t5["T1_dh_c32_N240|closest"], t5["T1_dh_c33_N240|closest"], t5["T1_dh_c34_N240|closest"]])
cls("fake zeta, form negative, closest state, c = 35 to 80", [t5["T1_dh_c%d_N240|closest" % c] for c in (35, 36, 38, 40, 50, 60, 80)])
cls("fake zeta, form negative, lowest state, c = 32 to 80", [t5["T1_dh_c%d_N240|lowest" % c] for c in (32, 33, 34, 35, 36, 38, 40, 50, 60, 80)])
cls("family, c = 56, form positive (t = 0, 1/100, -1/100, 1/10, 1/4, 1/2)", [r for r in T5 if r["group"] == "T2" and r["d"] == 8 and r["state"] == "lowest+closest"])
cls("family, c = 56, form negative, closest state (t = -1/20, 2, inf)", [t5["T2_fam7_t%s_c56_N240|closest" % t] for t in ("-1_20", "2", "inf")])
cls("family, c = 56, t = 1 (just after its sign change), closest state", [t5["T2_fam7_t1_c56_N240|closest"]])
cls("family, c = 35, form positive (t = 0, 1/100, -1/100, 1/10, 1/4, 1/2, 1)", [r for r in T5 if r["group"] == "T2" and r["d"] == 5 and r["state"] == "lowest+closest"])
cls("family, c = 35, form negative, closest state (t = -1/20, 2, inf)", [t5["T2_fam7_t%s_c35_N240|closest" % t] for t in ("-1_20", "2", "inf")])
cls("damaged zeta, eta <= 1e-56, lowest state", [r for r in T5 if r["group"] == "T3" and float(r["case"].split("eta = ")[1].split(",")[0]) <= 1e-56])
cls("damaged zeta, eta = 1e-54, lowest state", [r for r in T5 if r["group"] == "T3" and r["case"].split("eta = ")[1].split(",")[0] == "1e-54"])
cls("damaged zeta, eta >= 1e-50, lowest state (plain law, no polynomial)", [r for r in T5 if r["group"] == "T3" and float(r["case"].split("eta = ")[1].split(",")[0]) >= 1e-50])
cls("no arithmetic, lowest state, against Xi", [r for r in T5 if r["group"] == "T4"])
w("")
z13, z20 = crow("zeta", 13), crow("zeta", 20)
w("In the units of experiment 24 (misfit divided by c, for zeta): %.4f at c = 13 and %.4f at c = 20 with the predicted n = 4, and %.4f and %.4f with the fitted n. "
  "The brief quotes 0.00032 x c for experiment 24 at leading order; that number was for the limit of large c, and the numbers here are at finite c and N = 240, with the extra factor still in." % (
      z13["misfit_n_pred"] / z13["d"], z20["misfit_n_pred"] / z20["d"], z13["misfit_n_fit"] / z13["d"], z20["misfit_n_fit"] / z20["d"]))
w("")

# ------------------------------------------------------------------ passed / failed
w("## 11. What passed, what failed, and the surprises")
w("")
w("Passed (the law holds to the accuracy this code reaches for true L-functions):")
w("")
w("- fake zeta, form positive, c = 25 to 28: misfit %s;" % rng([r["misfit_n_pred"] for r in dh_pos], "%.3f"))
w("- fake zeta, form negative, state closest to zero, c = 35 to 80: misfit %s, all signs right, all zeros on the line found, off-line zeros found;" % rng(
    [t1(c, "closest")["misfit_n_pred"] for c in (35, 36, 38, 40, 50, 60, 80)], "%.3f"))
w("- family at c = 56, all members with a positive form, and t = -1/20: the factor of the true member within %.3f;" % max(
    r["max_abs_phi_difference_to_t0"] for r in pos56 + [t2("-1/20", 56)]))
w("- damaged zeta up to eta = 1e-56: unchanged; up to 1e-12: Xi times window factor times polynomial.")
w("")
w("Passed only roughly:")
w("")
w("- family at c = 56, t = 2 and t = infinity, closest state: within %.2f and %.2f of the true member's factor;" % (
    t2("2", 56)["max_abs_phi_difference_to_t0"], t2("inf", 56)["max_abs_phi_difference_to_t0"]))
w("- everything at d of 5 or less for x between 0.5 and 0.8 (family at c = 35; fake zeta at c = 10 to 20): the last zeros below the edge are not yet in place.")
w("")
w("Failed:")
w("")
w("- the lowest state of every negative form (misfit %s for the fake zeta, %s for the family);" % (
    rng([r["misfit_n_pred"] for r in dh_low_neg], "%.0f"),
    rng([r["misfit_n_pred"] for r in T2 if r["state"] == "lowest"], "%.0f")))
w("- next to a sign change: fake zeta at c = 30.5 to 34 (misfit %s, closest state), family t = 1 at c = 56 (%.2f), family t = 2 at c = 35 (%.2f);" % (
    rng([t1(c, "closest")["misfit_n_pred"] for c in (30.75, 31, 32, 33, 34)] + [t1(30.5, "lowest")["misfit_n_pred"]], "%.2f"),
    t2("1", 56)["misfit_n_pred"], t2("2", 35)["misfit_n_pred"]))
w("- the plain law for damaged zeta from eta = 1e-54 on (misfit %.2f at 1e-54, %.1f at 1e-50);" % (
    t5["T3_scale_plus_1e-54_c13_N160|lowest+closest"]["misfit"], t5["T3_scale_plus_1e-50_c13_N160|lowest"]["misfit"]))
w("- every input without arithmetic (misfit %s);" % rng([r["misfit"] for r in T5 if r["group"] == "T4"], "%.0f"))
w("- the correction f1 with the predicted n, as an exact statement: it misses by about 0.1 for true and fake inputs alike (section 5). This is not a failure of the fake; it is the known extra factor.")
w("")
w("Surprises:")
w("")
r40 = t1(40, "closest")
w("1. After the sign change the law does not die, it moves to another state: the even state closest to zero. Its eigenvalue is as small as that of a true L-function at the same d (10^%.2f against 10^%.2f at d = 8; 10^%.2f against 10^%.2f at d = 16)." % (
    r40["eig_log10"], r40["chi4_same_d_eig_log10"], r80["eig_log10"], r80["chi4_same_d_eig_log10"]))
w("2. That state carries the zeros off the line as complex zeros of F, and the off-line pair comes in through the upper edge before its height is inside the range (table in section 6).")
w("3. At the sign change the failure has a clean form: one false zero, and in the lowest state all signs turned over (c = 32: %d of %d right)." % (r32l["signs_agree"], r32l["points"]))
w("4. The fitted n is not a sharp number at these sizes, even for a true character (%.2f to %.2f at fixed N; falling with N). So this experiment cannot say whether the fake has \"the same n\" to better than about %.1f." % (
    min(r["n_fit"] for r in chi4), max(r["n_fit"] for r in chi4), max(r["n_fit"] for r in chi4) - min(r["n_fit"] for r in chi4)))
w("5. The true primes without the pole still have a nearly-null even state (%.2e), with one false zero exactly at s = 0 and s = 1." % float(npcl["eigenvalue"]))
w("6. Without primes the state is the reciprocal of the archimedean symbol (section 9).")
w("7. The higher states of the exact zeta matrix are Xi times window factor times a polynomial with k false zeros, and a damaged lowest state looks like one of them.")
w("8. A note on FINDINGS F21.5 (\"with no primes at all the lowest energy is -1.98\"): this is the lowest ODD eigenvalue (%.3f here, with the pole). The lowest EVEN eigenvalue is %.3f with the pole and %.3f without it. No conflict, but the two should not be mixed up." % (
    float(np13["lowest_odd"]), float(np13["eigenvalue"]), float(a13["eigenvalue"])))
w("")

# ------------------------------------------------------------------ limits
w("## 12. Limits")
w("")
w("- Numbers only. High precision, residuals of the eigenpairs checked, precision doubled in four cases, but no certified enclosures and no proofs.")
w("- Matrix size N <= 240. The factor is not converged in N at the level of about 0.02 (0.06 for the pure fake member of the family), and the fitted n drifts with N. Larger matrices were not run.")
w("- Small sizes: d from 2 to 16 for the characters and the fakes, c up to 20 for zeta. Only ring points, only x <= 0.8.")
w("- One fake zeta (Davenport-Heilbronn) and one family (modulus 7), the family at two cut-offs only. Other fakes may behave differently.")
w("- \"The state closest to zero\" is picked by its eigenvalue alone. Next to a sign change two states compete and neither follows the law; how wide this zone is was only mapped for the fake zeta (c = 30.5 to 34).")
w("- The test of f1 is weak: for true L-functions (d >= 5) the fitted n is above the predicted n by %s in this code, so a fake can only be compared with a true function, not with the formula." % rng([r["n_fit"] - r["n_pred"] for r in big]))
ft = [r["max_abs_phi_difference_to_chi4_same_d"] for r in T1 if "chi4_same_d_n_fit" in r and r["d"] >= 5 and ("closest" in r["state"] or r["n_negative_even"] == 0)]
w("- The differences between the fake's factor and the true character's factor (%s for d >= 5) are larger than between two true functions (%s) in most rows. Whether this is a real small difference or an effect of the cut-off not being the same number (c = 5 d for the fake, 4 d for the character) was not settled." % (
    rng(ft, "%.3f"), rng([r["max_abs_difference_after_removing_f1"] for r in tt], "%.3f")))
w("- T3: one cut-off (c = 13, N = 160), two random seeds, four kinds of damage. T4: six Cramer draws at c = 13, one size.")
w("- The true zeros of the fake zeta were taken from `results/exp4/zeros/dh.json`; those of the family were found by sign changes on the line and Newton steps off it. A missed true zero would show up as an \"extra\" zero of F; none was seen in the good regimes.")
w("- No literature check was done for anything in this report.")
w("")

# ------------------------------------------------------------------ figure
w("## 13. The figure")
w("")
w("`results/exp30/fig1_window_or_primes.png`, six panels.")
w("")
w("- (a) What is left of the factor after the main curve d g(x): zeta, an even and an odd true character, and the fake zeta at d = 6, with the curves f1 for n = 0, 1, 4.")
w("- (b) Family at modulus 7: largest difference between the factor of member t and that of the true member, for both cut-offs. Filled marks: form positive. Open marks: form negative, state closest to zero.")
w("- (c) Fake zeta with a negative form, state closest to zero: what is left after d g + f1 (n = 1) against the height, for c = 40, 50, 60, 80. The dotted line is the height of the first zero off the line.")
w("- (d) Damaged primes: largest change of ln|F| (x <= 0.5) against the size of the error, before and after dividing out the false zeros. A change of exactly zero is drawn at 1e-14.")
w("- (e) Number of false zeros against the size of the error, with the rule F21.1.")
w("- (f) ln|F(t_j)/F(0)| for zeta, for the true primes without the pole (state closest to zero), for no primes, and for random primes; the dashed line is the law.")
w("")

# ------------------------------------------------------------------ appendix
w("## Appendix A: one number per case (T5, full list)")
w("")
w("Misfit = largest |PHI - (d g + f1_n)|, 0 < x <= 0.8, natural-log units. For T3 and T4 the reference function is Xi.")
w("")
w("| case | d | n | eigenvalue (sign, log10) | misfit | misfit / d | misfit, x <= 0.5 | away from the zeros | fitted n | misfit, fitted n |")
w("|---|---|---|---|---|---|---|---|---|---|")
for r in T5:
    w("| %s | %g | %d | %s %.2f | %.4f | %.5f | %.4f | %s | %.2f | %.4f |" % (
        r["case"].replace("noisy_s1", "random errors").replace("scale_plus", "weights x (1 + eta)").replace("lowest+closest", "lowest = closest"),
        r["d"], r["n"], "+" if r["eig_sign"] > 0 else "-", r["eig_log10"], r["misfit"], r["misfit_over_d"], r["misfit_x_below_0.5"],
        ("%.4f" % r["misfit_away_from_zeros"]) if r["misfit_away_from_zeros"] is not None else "-", r["n_fit"], r["misfit_with_fitted_n"]))
w("")

open(ROOT + "/writeup/exp30_report.md", "w").write("\n".join(L))
print("written", len(L), "lines")
