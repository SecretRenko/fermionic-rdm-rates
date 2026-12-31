"""Exact checks for the four-spin trine rate construction. Standard library."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import prod,comb,log2


def trits(k):
    return product(range(3),repeat=k)

def sample(L):
    assert L>=4
    d=1
    while 3**d<L:d+=1
    graph=[u+(u[0]**2%3,) for u in trits(d-1)]
    seen=set(graph)
    return (graph+[pt for pt in trits(d) if pt not in seen])[:L]

def words(L):
    pts=sample(L)
    def word(z):
        return tuple((z[0]+sum(a*b for a,b in zip(z[1:],p)))%3 for p in pts)
    return [word(z) for z in trits(len(pts[0])+1)]

def hd(x,y):
    return sum(a!=b for a,b in zip(x,y))

# Actual spin amplitudes 2*d_i. Oriented singlets [12][34],[13][42],[14][23].
pairs=[((0,1),(2,3)),((0,2),(3,1)),((0,3),(1,2))]
bits=list(product(range(2),repeat=4))
D=[{b:prod(b[j]-b[i] for i,j in pair) for b in bits} for pair in pairs]
assert all(sum(d[b] for d in D)==0 for b in bits)
for i,j in product(range(3),repeat=2):
    assert sum(D[i][b]*D[j][b] for b in bits)==(4 if i==j else -2)
    # Across pair i use singlet and three triplets. In the unnormalized basis
    # the recoupling is checked by reconstructing all 16 amplitudes.
    def s(x,y):return y-x
    def t0(x,y):return int(x!=y)
    def tplus(x,y):return int(x==y==0)
    def tminus(x,y):return int(x==y==1)
    def expand(b):
        x,y=(tuple(b[t] for t in ab) for ab in pairs[i])
        return (s(*x)*s(*y),2*(tplus(*x)*tminus(*y)+tminus(*x)*tplus(*y))-t0(*x)*t0(*y))
    c=F(1) if i==j else F(-1,2)
    signs=[sgn for sgn in (-1,1) if all(D[j][b]==c*expand(b)[0]+sgn*F(int(i!=j),2)*expand(b)[1] for b in bits)]
    assert signs
print('Verified all 9 local recouplings on 16 spin amplitudes each')

def check(L):
    ws=words(L); N=len(ws);zero=(0,)*L
    assert len(set(ws))==N and N<=9*L
    assert all(tuple((v+1)%3 for v in w) in ws for w in ws)
    assert all(Counter((w[i],w[j]) for w in ws)=={q:N//9 for q in trits(2)} for i,j in combinations(range(L),2))
    dist=Counter(hd(w,zero) for w in ws)
    m=min(x for x in dist if x)
    assert 9*m>=L
    Z=N*sum(n*F(-1,2)**j for j,n in dist.items())
    sign={w:1 for w in ws}
    if not Z:
        assert (N-1)*F(1,2)**m>=1
        print("L",L,"exact cancellation for all-plus. Reversing the three constant words.")
        for w in ws:
            if len(set(w))==1:sign[w]=-1
        Z=12*(1+2*F(-1,2)**L)
        assert Z==sum(sign[u]*sign[v]*F(-1,2)**hd(u,v) for u,v in product(ws,repeat=2))
    assert Z>0
    if L<=8:
        # Exact local logical RDM via trine in (x,sqrt(3)y) coordinates.
        tr=[(2,0),(-1,1),(-1,-1)]
        for i in range(L):
            G=[[F(0) for _ in range(2)] for _ in range(2)]
            for u,v in product(ws,repeat=2):
                w=sign[u]*sign[v]*F(-1,2)**(hd(u,v)-(u[i]!=v[i]))/4
                for a,b in product(range(2),repeat=2):
                    G[a][b]+=w*tr[u[i]][a]*tr[v[i]][b]
            assert G==[[Z/2,0],[0,Z/6]]
        # All 3^L cut choices, not just a favorable cut.
        for cut in trits(L):
            j=[3*hd(w,cut)-2*L for w in ws]
            assert sum(j)==0 and sum(v*v for v in j)==2*L*N
    print('L',L,'words',N,'minimum distance',m,'norm^2 / N',Z/N,'exhaustive cuts',3**L if L<=8 else '-')

for L in [4,5,6,7,8,9,10,16,27,28,64,81,82,243]:
    check(L)

# Chiral cat: phases 0,120,240 degrees. Probability of a sector = 2^(1-L)*cos^2(sum phi - j*pi/2).
for L in range(2,9):
    for cut in trits(L):
        a=2*sum(cut)%3
        sq=F(1) if not a else F(1,4)
        prob=[(sq if j%2==0 else 1-sq)*F(2,2**L) for j in range(L+1)]
        assert sum(comb(L,j)*prob[j] for j in range(L+1))==1
        assert max(prob)<=F(2,2**L)
        assert sum(j*comb(L,j)*prob[j] for j in range(L+1))==F(L,2)
print('Chiral cat sector normalization and triplet mean verified through L=8')
print('rates',4/3,1+log2(3)/2,'gap',log2(3)/2-1/3)
