"""A rational certificate for the rank four local inequalities.

Run with Python 3.10+ and the standard library. Every interval is closed.
Subdivision starts on the whole continuous domain and covers both children.
No choice of grid spacing or floating point tolerance is involved.

See the accompanying manuscript for the proof of the exchange lemma,
the definition of the local functions and the domain of each test.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from functools import lru_cache

ZERO, ONE = Q(0), Q(1)
P, Q3, Q4 = Q(2,3), Q(3,7), Q(4,13)
B0, CL, LAMBDA = Q(11,26), Q(57,100), Q(169,9)
R = (ZERO,ONE)

def run(box, check, depth=0):
    """Return the number of accepted boxes, raising on excessive depth."""
    if check(*box):
        return 1
    if depth >= 68:
        raise ArithmeticError(check.__name__, box)
    j = max(range(len(box)), key=lambda i: box[i][1]-box[i][0])
    l,u = box[j]
    t = (l+u)/2
    return (run(box[:j]+((l,t),)+box[j+1:],check,depth+1)
            + run(box[:j]+((t,u),)+box[j+1:],check,depth+1))

@lru_cache(None)
def F(c,h):
    """Increasing in c and h separately. Both arguments are upper bounds."""
    ret = ZERO
    for m in range(1,4):
        if m <= 4*c:
            z=min(ONE,h,4*c/m-1)
            ret=max(ret,m*z*(2-z)/3)
    return 4*c*h/3+ret

@lru_cache(None)
def FY(bl,bu):
    return F(1-bl,Q(11,21)*bu)

def x2(I):
    """At least two 2-edges. Here and in x1 we only need c>=1/4."""
    lo,hi=I
    return F(hi,Q(14,9)*(1-lo)) <= Q(28,13)*lo

def x1(I):
    """One 2-edge. The largest allowed a gives the largest h and smallest b."""
    lo,hi=I
    a=Q(2,9)-Q(11,39)*lo
    h=Q(14,9)*a+Q(11,21)*(1-lo-a)
    excess=F(hi,h)-Q(14,13)*lo
    if excess<=0:
        return True
    return (Q(5,6)*a<B0*lo and
            excess<=(Q(5,7)-CL)*(1-hi-a))

def y1(I):
    lo,hi=I
    return FY(lo,hi)<=B0*(1-hi)

def ymany(I):
    lo,hi=I
    B=min(Q(21,100),B0*(1-hi))
    return FY(lo,hi)<=min(3*B,2*B+max(ZERO,3*lo-2*(1-B))/4)

# For b>=3/4, F=4(1-b)h/3 <= (44/63)(1-b) <= 2B.
# At n>=2 a type 1 Y endpoint has b<=3/4, type 2 has b>=3/4.
# Type 0 denotes n=1, so b equals the 3-edge variable y.
@lru_cache(None)
def Yitem(typ,yl,yu,bl,bu):
    if typ==0:
        return B0*(1-yu),FY(yl,yu),yu
    bl=max(bl,yl)
    if bl>bu:
        return None
    B=min(B0*(1-bl),Q(21,100))
    H=B+max(ZERO,3*yu-1+B)/4 if typ==1 else B
    return B0*(1-bu),H,bu

def basebox(ytypes):
    return (R,)+tuple(((ZERO,Q(3,4)) if j==1 else (Q(3,4),ONE))
                     for j in ytypes if j!=0)

def Ytot(ytypes,yl,yu,extras):
    boxes=iter(extras)
    B=H=W=ZERO
    for t in ytypes:
        w=Yitem(t,yl,yu,*(R if t==0 else next(boxes)))
        if w is None:
            return None
        B+=w[0]
        H+=w[1]
        W+=w[2]
    return B,H,W

def without_exchange(xtypes,ytypes):
    """Types 0,1 denote d=1 and U<0 or U>=0. Type 2 covers all d>=2.
    For one X vertex, type 4 covers d>=4."""
    price=sum(CL if t==0 else Q(5*t,7) for t in xtypes)
    def ok(Y,*extras):
        yl,yu=Y
        v=Ytot(ytypes,yl,yu,extras)
        if v is None:
            return True
        B,H,_=v
        umax=sum((ZERO,Q(5,27),Q(5,6)*(1-yl))[min(t,2)] for t in xtypes)
        return (3*yl-1+B>=umax or max((3-price)*yu,(3-price)*yl)+H<=1)
    return run(basebox(ytypes),ok)

def with_exchange(d,ytypes):
    price=CL if d==1 else Q(5*d,7)
    def ok(A,Y,*extras):
        al,au=A
        yl,yu=Y
        au=min(au,1-yl)
        yu=min(yu,1-al)
        if al>au or yl>yu:
            return True
        v=Ytot(ytypes,yl,yu,extras)
        if v is None:
            return True
        B,H,W=v
        E=Q(2,7)*(1-3*yl+Q(5,6)*au-B)
        deficit=(3-price)*yu-1+H
        if E<=0 or deficit<=0:
            return True
        if E>=P*al/d:
            return False
        D=max((1-2*a/d-Q(5,7)*(1-a))/3 for a in (al,au))
        M=min(1-P*a-Q3*(1-a+W-2*yl)-Q(2,7)*(1-2*a/d-Q(5,7)*(1-a))
              for a in (al,au))
        return deficit<=LAMBDA/2*max(ZERO,M)*max(ZERO,Q3*yl-D)
    amax=Q(2,9) if d==1 else ONE
    return run(((ZERO,amax),)+basebox(ytypes),ok)

def main():
    n=run(((Q(1,4),ONE),),x2)
    n+=run(((Q(1,4),Q(26,33)),),x1)
    n+=run(((ZERO,Q(15,67)),),y1)
    n+=run(((ZERO,Q(3,4)),),ymany)
    print("Vertex checks passed",n,flush=True)
    for j in [2,3]:
        n=sum(without_exchange(xs,ys)
              for xs in combinations_with_replacement(range(3),j)
              for ys in combinations_with_replacement(range(3),3-j))
        print("Cases with",j,"X vertices passed",n,flush=True)
    for d in [4,3,2,1]:
        n=0
        for ys in combinations_with_replacement(range(3),2):
            n+=(without_exchange((4,),ys) if d==4 else with_exchange(d,ys))
        print("One X vertex, degree class",d,"passed",n,flush=True)
    print("All rational interval checks passed.")

if __name__=="__main__":
    main()
