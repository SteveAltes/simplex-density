"""Different tree generation and linear algebra from verify.py. No numerical tolerances."""
import json
from pathlib import Path
import networkx as nx
import sympy as S
from fractions import Fraction as F

def check(x, why):
    if not x:
        raise ValueError(why)

def signature(g,i,j=-1):
    return '('+''.join(sorted(signature(g,k,i) for k in g.neighbors(i) if k!=j))+')'

def main():
    data=json.loads(Path(__file__).with_name('certificates.json').read_text())
    free=list(nx.nonisomorphic_trees(10))
    remaining={signature(g,i) for g in free for i in g}
    print("Unrooted trees:",len(free)," Rooted trees:",len(remaining))
    check(len(free)==106 and len(remaining)==719,"universe")
    c0=F(2050755164,10**12)
    scale=10**15
    count=0
    for p,w in data['certificates']:
        g=nx.Graph(list(enumerate(p,1)))
        check(nx.is_tree(g) and set(g)==set(range(10)),"invalid tree")
        remaining.remove(signature(g,0))
        special=max(dict(g.degree).values())==2 and nx.eccentricity(g,0)==5
        count+=int(special)
        offset=c0 if special else F(28,10000)
        I=S.eye(10)
        A=scale*S.ones(10)-int(scale*offset)*I
        for j,(par,wj) in enumerate(zip(p,w),1):
            check(wj>0 and type(wj)==int,"multiplier")
            b=I[:,j]; d=b-I[:,par]
            A+=wj*(b*d.T+d*b.T)
        # All eigenvalues real. det(tI + A) > 0 for t >= 0 implies A positive definite.
        check(all(t>0 for t in (-A).charpoly().all_coeffs()),"spectral test")
    check(count==1 and not remaining,"tree mismatch")
    Y=S.Matrix(data['example'])
    G=Y*Y.T
    for child,parent in enumerate([0,1,2,3,4,0,6,7,8],1):
        check(G[child,parent]>G[child,child],"witness")
    quotient=F(int(sum(G)),int(G.trace()))
    check(c0<quotient<c0+F(1,10**12),"ratio bracket")
    print("PASS: all 719 characteristic polynomials and planar Gram witness")
    grid=json.loads(Path(__file__).with_name('directions.json').read_text())
    U=S.Matrix([-864,-160,84,175,205,212,-162,80,172,205])
    V=S.Matrix([-5,-514,-393,-240,-123,-45,511,399,255,147])
    beta=S.Rational(57,20000)
    keys={(j,k) for j in (0,1) for k in range(-4,5)}
    projectors=set()
    for j,k,w in grid:
        keys.remove((j,k))
        d=4*(U,V)[j]+k*(V,U)[j]
        P=d*d.T/d.dot(d)
        projectors.add(tuple(P))
        M=S.ones(10)-beta*(I-P)
        check(len(w)==9 and all(type(v)==int and v>0 for v in w),"direction weights")
        for i,parent in enumerate([0,1,2,3,4,0,6,7,8],1):
            col=I[:,i]
            delta=col-I[:,parent]
            M+=S.Rational(w[i-1],scale)*(col*delta.T+delta*col.T)
        check(all(t>0 for t in (-M).charpoly().all_coeffs()),"direction matrix")
    check(len(projectors)==16 and keys=={(1,-4),(1,4)},"directions")
    for X,Y in ((U,V),(V,U)):
        for k in range(-4,5):
            d=4*X+k*Y
            check(d.dot(d)>=15*max(U.dot(U),V.dot(V)),"grid norm")
            check(tuple(d*d.T/d.dot(d)) in projectors,"grid cover")
    check(beta*59/60>S.Rational(28,10000),"angle loss")
    print("PASS: 16 directional characteristic polynomials, 18 grid indices")
    s,x=S.symbols("s x")
    check(S.expand((s+x)*((s+1)*x+2)**2-(s+2)**3*x**2-
                  (x-2)**2*((s+1)**2*x+s))==0,"quadratic majorant")
    a=S.Rational(11,200)
    r=S.Rational(191,169)
    check(100*a**2/110==S.Rational(11,4000)<S.Rational(28,10000),"density margin")
    z=S.Symbol("z")
    numerator=S.expand(z*(s+2)**3+(s+1)**2*(3*(1+a*a)-2*s*z)
                       -4*(s+1)*(2*z-s)+4)
    for mean in (a,-a):
        P=S.expand((r+1)*a*(s+2)**3/(r-1)-numerator.subs(z,mean))
        A=P.coeff(s,3); B=P.coeff(s,0); C=P.subs(s,1)
        print("mean",mean,": A, B, C =",A,B,C)
        check(min(A,B,C)>0 and S.expand(P-(s-1)**2*(A*s+B)-C*s)==0,"density polynomial")
    print("PASS: majorant, both cubic signs, density ratio 191/169")

if __name__=='__main__':
    main()
