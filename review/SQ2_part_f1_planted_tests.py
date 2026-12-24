"""F1.6(4): Planted-mistake tests on temporary copy of certify_all_m.py (with PYTHONPATH set)."""
import os, time, subprocess

PY = "/workspace/SQ2_review/SQ2_venv/bin/python"
SCRIPT = "/workspace/SQ2_review/SQ2_part_e_input/certify_all_m.py"
WORKDIR = "/workspace/SQ2_review/SQ2_part_e_input"
PLANTED = "/workspace/SQ2_review/SQ2_part_f1_planted_tmp.py"

env = dict(os.environ)
env["PYTHONPATH"] = WORKDIR

src = open(SCRIPT).read()

def test_planted(label, old_s, new_s, args):
    assert old_s in src, f"Pattern not found: {old_s}"
    with open(PLANTED, "w") as f:
        f.write(src.replace(old_s, new_s, 1))
    t0 = time.time()
    p = subprocess.run([PY, PLANTED] + args, cwd=WORKDIR, env=env, capture_output=True, text=True, timeout=180)
    dt = time.time() - t0
    out_oneline = " | ".join(line.strip() for line in p.stdout.strip().splitlines())
    err_tail = p.stderr.strip().splitlines()[-1] if p.stderr.strip() else ""
    print(f"[{label}] ({dt:.2f}s, rc={p.returncode})", flush=True)
    if out_oneline:
        print(f"  STDOUT: {out_oneline}", flush=True)
    if err_tail:
        print(f"  STDERR: {err_tail}", flush=True)

print("=== F1.6(4): Planted-mistake tests on temporary copy of certify_all_m.py ===")
# Planted A: wrong OLD patch string -> assert _src.count(OLD) == 1 must catch it
test_planted(
    "Planted A: wrong OLD patch string",
    "OLD = \"if J.rad() > arb('0.02')*J.mid()+arb('1e-9')*w: raise Fail('J too wide')\"",
    "OLD = \"if J.rad() > arb('0.03')*J.mid()+arb('1e-9')*w: raise Fail('J too wide')\"",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"]
)

# Planted B: drop b*b/4 term in R -> check whether script has any internal check on R's algebra
test_planted(
    "Planted B: drop b*b/4 in R",
    "(-1*D(b1)/2-p1*b1+b*b/4+2*(p2*p4)+eps*(p4*p4))/F",
    "(-1*D(b1)/2-p1*b1+2*(p2*p4)+eps*(p4*p4))/F",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "21"]
)

# Planted C: drop Taylor remainder in spread() -> check whether script catches missing remainder
test_planted(
    "Planted C: drop Taylor remainder in spread()",
    "+b[n]*(comb(n, k)*x[n-k])",
    "",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"]
)

# Planted D: replace s.eps by s.ec in near(s.eps, N) (evaluating only at midpoint of eps)
test_planted(
    "Planted D: use s.ec instead of s.eps in wkb()",
    "out = s.series(*near(s.eps, N), both)",
    "out = s.series(*near(s.ec, N), both)",
    ["0.5", "1", "-0.408", "0.472", "-0.072", "20", "inf"]
)

if os.path.exists(PLANTED):
    os.remove(PLANTED)
print("Done Planted A-D.")
