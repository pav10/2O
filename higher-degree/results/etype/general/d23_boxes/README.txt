Box covers of Theorem 6.14 in degree 23 (src/prime_cover.py, box_cover; run as
  python3 src/prime_cover.py 23 RANK NAME '{q: collisions}' 'start_lo' 'start_hi').
A box fixes ranges for the numbers of prime ideals of the small norms; it is excluded when the upper bound with the
largest counts lies below the lower bound (Lemma 6.13) with the smallest counts; otherwise it is halved in the smallest
norm (depth first, lower half first).  A log that ends in (True, n, None) covers its whole region.  A log that was
stopped covers every box completed before the stop: because of the depth-first order, when the current box has lower
count c for the first split norm, all counts below c in that norm are done.

16A1.txt                         rank-23 lattice with roots 16A1 (k = 0), collisions {4: 120}: complete.
Z+A2^10_part_k3le7.txt           Z + A2^10+ (k = 1): stopped at 8 primes of norm 3, so all counts <= 7 are done.
Z+A2^10_k3ge8.txt                Z + A2^10+, at least 8 primes of norm 3: complete.  Together: Z + A2^10+ excluded.
Z+L22_k2eq0_k3le4.txt            Z + L22 (22A1), no prime of norm 2, at most 4 of norm 3 (stopped at 5).
Z+L22_k2eq0_k3_5to7.txt          no prime of norm 2, 5 to 7 of norm 3: complete.
Z+L22_k2eq0_k3ge8.txt            at least 8 of norm 3; stopped at 1 prime of norm 2, so done for none of norm 2.
Z+L22_k2eq1_k3le2.txt            one prime of norm 2, at most 2 of norm 3 (stopped at 3).
For Z + L22 the regions with at least one prime of norm 2 (at most 12, Lemma 6.12(2)) and at least 3 of norm 3 when
there is exactly one, are not covered: Z + L22 remains open.
