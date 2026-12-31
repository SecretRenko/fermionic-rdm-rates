"""Small finite checks of ingredients of the marginal constructions. No numerical tolerances."""
from itertools import combinations,product
from collections import Counter
from math import comb

# A 5-cycle graph with labels 00000 and 11111 detects errors for t=2.
def cycle5(a):
    return ((a<<1 | a>>4) ^ (a>>1 | a<<4)) & 31
cnt=0
for a,b in product(range(32),repeat=2):
    if 0<(a|b).bit_count()<=2:
        assert (b^cycle5(a)) not in (0,31)
        cnt+=1
assert cnt==105
print('Cycle of 5: all 105 nonidentity Pauli errors on up to two positions detected')
# Explicit 32-position example. Values of degree <=2 multilinear polynomials on F2^5.
# Nonzero minimum weight, self-duality and complement closure are verified by enumeration.
n=32
allones=(1<<n)-1
x=[sum(1<<v for v in range(n) if v>>i&1) for i in range(5)]
gen=[allones]+x+[p&q for p,q in combinations(x,2)]
assert all((p&q).bit_count()%2==0 for p,q in product(gen,repeat=2))
C=[0]
for g in gen:C += [w^g for w in C]
assert len(C)==len(set(C))==1<<(n//2)
assert min(w.bit_count() for w in C if w)==8
assert set(C)=={w^allones for w in C}
print('Length 32: self-dual binary linear code, 65536 words, min weight 8, complement closed')
print('Weight distribution',dict(sorted(Counter(w.bit_count() for w in C).items())))
# Logical measurement in all d0,t0 bases, with all positive signs in the chiral superposition.
# Fourier transform has support C-perp=C. Even weights give real phases.
assert sum((2*w.bit_count()-n)**2 for w in C)==n*len(C)
assert sum((2*w.bit_count()-n)**4 for w in C)==(3*n*n-2*n)*len(C)
print('Second and fourth central moments agree with Bin(32,1/2) in this basis')
# For a random independent sign for each complementary pair, union bound for all 6^n amplitudes.
# 2*6^n*exp(-4*n) <= 2*6^n/16^n < 1.
assert 2*6**n<16**n
print('Sign concentration union bound verified at length 32 (existence only)')
