"""F1.6 & F1.7: Adversarial attacks, CLI edge cases, single-range timings, and planted-mistake tests on certify_all_m.py."""
import os, sys, time, subprocess

PY = "/workspace/SQ2_review/SQ2_venv/bin/python"
SCRIPT = "/workspace/SQ2_review/SQ2_part_e_input/certify_all_m.py"
WORKDIR = "/workspace/SQ2_review/SQ2_part_e_input"

def run_cli(args, label, script=SCRIPT):
    t0 = time.time()
    p = subprocess.run([PY, script] + args, cwd=WORKDIR, capture_output=True, text=True, timeout=180)
    dt = time.time() - t0
    out_oneline = " | ".join(line.strip() for line in p.stdout.strip().splitlines())
    err_tail = p.stderr.strip().splitlines()[-1] if p.stderr.strip() else ""
    print(f"[{label}] ({dt:.2f}s, rc={p.returncode})", flush=True)
    if out_oneline:
        print(f"  STDOUT: {out_oneline}", flush=True)
    if err_tail:
        print(f"  STDERR: {err_tail}", flush=True)
    return p, dt

print("=== F1.7: Standalone single-range timings (7-arg CLI) ===")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"], "F1.7 c=0.5 m>=20 (1 range)")
run_cli(["1", "1", "-0.672", "0.670", "-0.011", "40", "inf"], "F1.7 c=1 m>=40 (1 range)")

print("\n=== F1.6(1): Ranges where H5 fails ===")
run_cli(["1", "1", "-0.672", "0.670", "-0.011", "20", "inf"], "H5-fail c=1 m in [20, inf)")
run_cli(["1", "1", "-0.672", "0.670", "-0.011", "20", "25"], "H5-fail c=1 m in [20, 25]")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "10", "inf"], "H5-fail c=0.5 m in [10, inf)")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "10", "15"], "H5-fail c=0.5 m in [10, 15]")

print("\n=== F1.6(2): Loops breaking H2, H4, or H6 ===")
run_cli(["0.5", "1", "0.5", "0", "0", "20", "inf"], "H2-fail large circle p0=0.5")
run_cli(["0.5", "1", "-3.0", "0", "0", "20", "inf"], "H2/Q(x+)-fail tiny circle p0=-3.0")
run_cli(["0.5", "1", "-0.85", "0.30", "0.45", "80", "inf"], "H4-fail 3 sign changes (-0.85,0.30,0.45)")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "0.5", "1"], "H5/H6-fail tiny m in [0.5, 1]")

print("\n=== F1.6(3): Extreme / degenerate / invalid ranges and parameters ===")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "1", "inf"], "Very wide range m in [1, inf)")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "20", "20"], "Degenerate point range m in [20, 20]")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "0", "inf"], "Invalid m_lo=0")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "-20", "inf"], "Invalid m_lo=-20")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "40", "20"], "Invalid m_lo > m_hi")
run_cli(["-0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"], "Invalid c=-0.5")
run_cli(["0.5", "0", "-0.408", "0.472", "-0.072", "20", "inf"], "Invalid beta=0")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "20", "INF"], "Invalid m_hi=INF")
run_cli(["0.5", "1", "-0.408", "0.472", "-0.072", "1e2", "inf"], "Invalid m_lo=1e2")

print("\n=== F1.6(4): Planted-mistake tests on temporary copy SQ2_part_f1_planted.py ===")
src = open(SCRIPT).read()
PLANTED = "/workspace/SQ2_review/SQ2_part_f1_planted.py"

def test_planted(label, old_s, new_s, args):
    assert old_s in src, f"Pattern not found: {old_s}"
    with open(PLANTED, "w") as f:
        f.write(src.replace(old_s, new_s, 1))
    run_cli(args, label, script=PLANTED)

# Planted A: corrupt OLD string -> assert _src.count(OLD) == 1 must catch it
test_planted(
    "Planted A: wrong OLD patch string",
    'OLD = "if J.rad() > arb(\'0.02\')*J.mid()+arb(\'1e-9\')*w: raise Fail(\'J too wide\')"',
    'OLD = "if J.rad() > arb(\'0.03\')*J.mid()+arb(\'1e-9\')*w: raise Fail(\'J too wide\')"',
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"]
)

# Planted B: drop b*b/4 term in R -> tests whether script has any internal check on R's algebra
test_planted(
    "Planted B: drop b*b/4 in R",
    "(-1*D(b1)/2-p1*b1+b*b/4+2*(p2*p4)+eps*(p4*p4))/F",
    "(-1*D(b1)/2-p1*b1+2*(p2*p4)+eps*(p4*p4))/F",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "21"]
)

# Planted C: drop remainder term in spread() -> tests whether script catches missing Taylor remainder
test_planted(
    "Planted C: drop Taylor remainder in spread()",
    "+b[n]*(comb(n, k)*x[n-k])",
    "",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"]
)

# Planted D: replace s.eps by s.ec in near(s.eps, ...) (evaluating only at midpoint of eps)
test_planted(
    "Planted D: use s.ec instead of s.eps in wkb()",
    "out = s.series(*near(s.eps, N), both)",
    "out = s.series(*near(s.ec, N), both)",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"]
)

# Clean up temporary planted copy? Keep it or remove? Let's remove or keep a clean final state — wait: prompt says "all code and raw output as files", keeping SQ2_part_f1_attacks.py is self-contained and recreates/removes PLANTED. Let's remove PLANTED at end so no broken script lingers.
if os.path.exists(PLANTED):
    os.remove(PLANTED)
print("\nDone F1.6 & F1.7.", flush=True)
