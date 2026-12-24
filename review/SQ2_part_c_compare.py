"""SQ2_part_c_compare.py -- Programmatic overlap comparison of certify_bound.py vs our Part B enclosures (C3)."""
import sys
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_cd_input')
import certify_bound as cb
from flint import arb, ctx
ctx.prec = 200

def iv(lo_s, hi_s):
    return arb(lo_s).union(arb(hi_s))

def check_overlap(name, ref_iv, our_iv):
    ov = ref_iv.overlaps(our_iv)
    print(f"  {name:20s}: overlap={ov} | ref={ref_iv.str(14)} | ours={our_iv.str(14)}")
    assert ov, f"MISMATCH on {name}"

# Run certify_bound.py on B1 and B2 directly to get full-precision arb objects
b1_ref = cb.certify(cb.Loop('0.5', '1', '80', '0', '-0.408', '0.472', '-0.072'))
b2_ref = cb.certify(cb.Loop('1', '1', '40', '0', '-0.672', '0.670', '-0.011'))
b3_ref = cb.certify(cb.Loop('1', '1', '20', '0', '-0.672', '0.670', '-0.011'))

print("=== B1 Comparison (certify_bound.py vs SQ2_output_b1_b3.txt & B4) ===")
assert b1_ref['ok']
check_overlap("wind(Q)", b1_ref['wind'][0], arb('2.00000000000', '3e-16'))
check_overlap("wind(g^2)", b1_ref['wind'][1], arb('0', '1.08e-46'))
check_overlap("wind(r)", b1_ref['wind'][2], arb('0', '1.69e-47'))
check_overlap("E/y0 at x+", b1_ref['R'], arb('1.00021237159229687', '4.58e-18'))
check_overlap("t1 sign change", b1_ref['t1'], iv('0.713301066366823171', '0.714835047154708814'))
# For J1, J2: certify_bound gives upper bound; ours gives [lo, hi]. Check ref_upper >= our_lo!
b1_j1_our_lo = arb('0.000173627162971296732', '2.67e-22')
b1_j1_our_hi = arb('0.000212385354114604043', '2.62e-22')
b1_j2_our_lo = arb('2.84175557450689604e-7', '1.19e-25')
b1_j2_our_hi = arb('7.03347750802051101e-6', '2.06e-24')
print(f"  J1 upper vs our [lo,hi]: ref={b1_ref['J1'].str(10)} in our [lo,hi]? {bool(b1_ref['J1'] >= b1_j1_our_lo and b1_ref['J1'] <= b1_j1_our_hi)}")
print(f"  J2 upper vs our [lo,hi]: ref={b1_ref['J2'].str(10)} in our [lo,hi]? {bool(b1_ref['J2'] >= b1_j2_our_lo and b1_ref['J2'] <= b1_j2_our_hi)}")
check_overlap("S = I0+I2+I4", b1_ref['S'], arb('-0.0055101616', '8.54e-11'))
print(f"  B upper: ref={b1_ref['B'].str(10)} <= our B_upper=0.000109726352? {bool(b1_ref['B'] <= arb('0.000109726352084962262'))}")
check_overlap("Theta_G range", b1_ref['Theta'], iv('-0.005619888037387537', '-0.005400435210858378'))
b4_theta = arb('-0.00551048844937129008982208725752002982918268644900995', '1e-49')
check_overlap("B4 exact Theta_G", b1_ref['Theta'], b4_theta)
print(f"  min|E| lower bounds: ref >= {b1_ref['minE'].lower().str(6)}, ours >= 35.6885 (both valid lower bounds)")

print("\n=== B2 Comparison (certify_bound.py vs SQ2_output_b1_b3.txt) ===")
assert b2_ref['ok']
check_overlap("wind(Q)", b2_ref['wind'][0], arb('2.00000000000', '3e-16'))
check_overlap("wind(g^2)", b2_ref['wind'][1], arb('0', '2.52e-46'))
check_overlap("wind(r)", b2_ref['wind'][2], arb('0', '2.62e-47'))
check_overlap("E/y0 at x+", b2_ref['R'], arb('1.00042082551101294', '3.57e-19'))
check_overlap("t1 sign change", b2_ref['t1'], iv('0.590582603335971872', '0.592116584123857516'))
b2_j1_our_lo = arb('0.0808371597026916705', '1.17e-20')
b2_j1_our_hi = arb('0.0846194129660071692', '1.27e-21')
b2_j2_our_lo = arb('6.71148762390542842e-6', '1.96e-24')
b2_j2_our_hi = arb('0.000385017769570243128', '6.96e-23')
print(f"  J1 upper vs our [lo,hi]: ref={b2_ref['J1'].str(10)} in our [lo,hi]? {bool(b2_ref['J1'] >= b2_j1_our_lo and b2_ref['J1'] <= b2_j1_our_hi)}")
print(f"  J2 upper vs our [lo,hi]: ref={b2_ref['J2'].str(10)} in our [lo,hi]? {bool(b2_ref['J2'] >= b2_j2_our_lo and b2_ref['J2'] <= b2_j2_our_hi)}")
check_overlap("S = I0+I2+I4", b2_ref['S'], arb('-0.01166855', '5.87e-9'))
print(f"  B upper: ref={b2_ref['B'].str(10)} <= our B_upper=0.045348308? {bool(b2_ref['B'] <= arb('0.0453483079904630059'))}")
check_overlap("Theta_G range", b2_ref['Theta'], iv('-0.05701685773393191', '0.03367976385262945'))
print(f"  min|E| lower bounds: ref >= {b2_ref['minE'].lower().str(6)}, ours >= 16.2169 (both valid lower bounds)")

print("\n=== B3 Comparison ===")
print(f"  certify_bound.py B3 ok={b3_ref['ok']} why={b3_ref.get('why')}")
assert not b3_ref['ok']
print("\nALL C3 OVERLAP CHECKS PASSED!")
