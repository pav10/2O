# Box cover of Z + A2^10+ in degree 23 with the repeated-factor correction (hsafe) and the higher congruences of
# Lemma 6.13 (prime_cover.pgain); with hsafe alone the cover of src/rerun_safe.py stops at {3: 4, 4: 2, 17: 1}.
# Run from higher-degree/:  python3 src/rerun_higher.py  -> stdout
import sys
sys.path.insert(0, 'src')
import rerun_safe as RS, general_d20 as GD
lat = {(nm, n): c for nm, n, c in GD.lattices()}
name = 'A2' * 10 + '+'
print(RS.box((23, name, 22, lat[(name, 22)])), flush=True)
