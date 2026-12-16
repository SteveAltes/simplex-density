"""Exact verifier for Density tolerance for nine-dimensional simplices.
Run python3 -IS verify.py next to both JSON files. Standard library only.
The search algorithm and all floating-point calculations are unnecessary.
"""
from itertools import product
from pathlib import Path
import json
from fractions import Fraction as F

SCALE = 10**15
LOW = 2050755164 * 1000
HIGH = 2050755165 * 1000
OTHER = 28 * 10**11
SPECIAL = (0, 1, 2, 3, 4, 0, 6, 7, 8)
U = (-864,-160,84,175,205,212,-162,80,172,205)
V = (-5,-514,-393,-240,-123,-45,511,399,255,147)

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def shape(parents):
    # Leaves have code (). A node's code is its sorted tuple of child codes.
    ch = [[] for _ in range(10)]
    for i in range(9, 0, -1):
        ch[parents[i-1]].append(tuple(sorted(ch[i])))
    return tuple(sorted(ch[0]))

def positive_definite(A):
    # Fraction-free elimination. Bareiss pivots are leading determinants.
    prev = 1
    for k in range(10):
        pivot = A[k][k]
        check(pivot > 0, 'nonpositive leading determinant')
        for i in range(k+1,10):
            for j in range(k+1,10):
                q,r = divmod(A[i][j]*pivot - A[i][k]*A[k][j], prev)
                check(r == 0, 'inexact division')
                A[i][j] = q
        prev = pivot

def directions():
    data = json.loads(Path(__file__).with_name('directions.json').read_text())
    keys = {(i,k) for i in range(2) for k in range(-4+i,5-i)}
    norms = [sum(x*x for x in u) for u in (U,V)]
    # Check even the two omitted endpoints, whose projectors are duplicates.
    for a,b in ((U,V),(V,U)):
        for k in range(-4,5):
            check(sum((4*x+k*y)**2 for x,y in zip(a,b)) >= 15*max(norms), 'net size')
    c = 285*10**10
    for side,k,w in data:
        check(type(side)==type(k)==int and (side,k) in keys, 'net index')
        keys.remove((side,k))
        check(len(w)==9 and all(type(x)==int and x>0 for x in w), 'net weight')
        a,b = (U,V) if side==0 else (V,U)
        d = [4*x+k*y for x,y in zip(a,b)]
        h = sum(x*x for x in d)
        # Multiply the rational matrix in the paper by SCALE*h.
        M = [[h*(SCALE-c*(i==j))+c*d[i]*d[j] for j in range(10)] for i in range(10)]
        for i,j in enumerate(SPECIAL,1):
            z = w[i-1]*h
            M[i][i] += 2*z
            M[i][j] -= z
            M[j][i] -= z
        positive_definite(M)
    check(not keys and 59*c>60*OTHER,'net incomplete or inadequate')
    print('16 directional matrices: 160 more positive leading determinants. Net bound PASS.')

def scalar():
    a,L = F(11,200),F(9,10)
    r = F(191,169)
    check((r+1)*a==(r-1)*L and r>F(113,100),'density ratio')
    check(100*a*a/110==F(11,4000)<F(OTHER,SCALE),'displacement')
    # Each identity has degree at most three in each indeterminate.
    # Four distinct exact evaluations in each suffice by interpolation.
    for s in range(4):
        for x in range(4):
            check((s+x)*((s+1)*x+2)**2-(s+2)**3*x*x ==
                  (x-2)**2*((s+1)**2*x+s), 'majorant')
        for z,A,C in [(a,38200,3948),(-a,33800,17148)]:
            N = z*(s+2)**3+(s+1)**2*(3*(1+a*a)-2*s*z)-4*(s+1)*(2*z-s)+4
            check(40000*(L*(s+2)**3-N)==(s-1)**2*(A*s+7637)+C*s,'cubic')
    print('Both scalar identities and exact ratio 191/169: PASS.')

def main():
    data = json.loads(Path(__file__).with_name('certificates.json').read_text())
    # Enumerate ALL parent maps with parent(i)<i. Any rooted tree can
    # be numbered this way. The recursive shape code forgets labels.
    universe = set()
    count = 0
    for p in product(*(range(i) for i in range(1,10))):
        universe.add(shape(p))
        count += 1
    check(count == 362880 and len(universe) == 719, 'coverage error')
    print('Parent maps:', count, ' Rooted tree shapes:', len(universe))
    seen = set()
    for p,w in data['certificates']:
        check(len(p)==len(w)==9, 'invalid record length')
        check(all(type(j) is int and 0<=j<i for i,j in enumerate(p,1)), 'invalid parent')
        check(all(type(a) is int and a>0 for a in w), 'invalid multiplier')
        code = shape(p)
        check(code not in seen, 'duplicate shape')
        seen.add(code)
        bound = LOW if code == shape(SPECIAL) else OTHER
        A = [[SCALE - (bound if i==j else 0) for j in range(10)] for i in range(10)]
        for i,j in enumerate(p,1):
            A[i][i] += 2*w[i-1]
            A[i][j] -= w[i-1]
            A[j][i] -= w[i-1]
        positive_definite(A)
    check(seen == universe, 'incomplete set of shapes')
    print('All 719 matrices positive definite. All 7190 leading determinants positive.')
    Y = data['example']
    check(len(Y)==10 and all(len(v)==2 and all(type(t) is int for t in v) for v in Y),
          'invalid planar witness')
    for i,j in enumerate(SPECIAL,1):
        check(sum(a*(a-b) for a,b in zip(Y[i],Y[j]))<0, 'failed edge inequality')
    N = sum(sum(column)**2 for column in zip(*Y))
    D = sum(a*a for row in Y for a in row)
    check(LOW*D < N*SCALE < HIGH*D < OTHER*D, 'invalid ratio')
    check(10*34**2*SCALE < OTHER*2034**2, 'ratio corollary error')
    print('Strict planar witness verified. Ratio numerator:',N,'denominator:',D)
    print('0.002050755164 < C_10 < 0.002050755165. Other shapes: ratio > 0.0028.')
    directions()
    print('Barycentric ratio 1034/1000 certified. PASS')
    scalar()

if __name__ == '__main__':
    main()
