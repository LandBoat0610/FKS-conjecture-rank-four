"""Exact interval and quadratic checks for the two-size argument."""
from fractions import Fraction as Q

def above(a,b,c,u,v):
    """Test a x^2+b x+c >= 0 on [u,v], by the endpoints and vertex."""
    if min((a*u+b)*u+c,(a*v+b)*v+c)<0:
        return False
    return a<=0 or not (2*a*u < -b < 2*a*v) or 4*a*c>=b*b

def pair(k,l,tau,beta,limit=22):
    p,q=Q(k,k*k-k+1),Q(l,l*l-l+1)
    G=k*(p-q)/((k-1)*p)
    h=l*(p-q)/((l-1)*q)
    K=beta*l*l/(2*(l-1)*q*q)
    if not (0<G<1 and beta>0 and beta*(1+2*h)<=1 and tau>=0):
        raise ValueError("Invalid parameters")
    count=[0,0]
    def test(L,U):
        # A in [L,U]. D is the adjusted coefficient at this degree.
        rem=(D-l*beta*h*U)*(1-U)
        W=l*(1-L)-m
        if rem>=min(m*h*U*(1-beta*(1+h*U)),W):
            count[0]+=1
            return True
        T=rem/(m*h*U)
        j=T*h*L/(1-beta)
        b=min(W,(1-beta-T)/beta)
        if b<=j:
            count[0]+=1
            return True
        C=l*p*L/((l-1)*q*d)
        Z=1-q*(1-k*L/d)/G
        E=max((k-1)*p/k*(1-k*a/d-G*(1-a)) for a in (L,U))
        if not above(beta,T+beta-1,T*C,j,b):
            return False
        # Use the exchange inequality at R=P, then interpolate in R.
        if q*(1+j)/l<E or Z<p*(b+C)/h:
            return False
        if not above(beta-K*q*p/(l*h),T+beta-1+K*(q*Z/l-(q/l-E)*p/h),
                     K*(q/l-E)*Z,j,b):
            return False
        count[1]+=1
        return True

    def cover(L,U,lvl):
        if test(L,U):return
        if lvl>=limit:raise ArithmeticError((k,l,d,m,L,U))
        mid=(L+U)/2
        cover(L,mid,lvl+1)
        cover(mid,U,lvl+1)

    d=0
    while True:
        d+=1
        D=(1+tau)*G*d-tau
        if D>=l*h:break
        cap=d*(1-G)/(k-G*d) if d<k else Q(1)
        if D<l*beta*h*cap:raise ArithmeticError((k,l,d,0))
        for m in range(1,l):
            cover(Q(0),min(cap,1-Q(m,l)),0)
    return count

def cases():
    for k in range(4,51):
        yield k,k+2,Q(0),Q(1,k+2)
    for l,t,s in [(7,Q(1,4),Q(1)),(8,Q(19,50),Q(11,20)),(9,Q(3,5),Q(3,4)),(10,Q(1),Q(1))]:
        yield 4,l,t,s/l

def small_table():
    # The direct (non-exchange) criterion in the paper.
    for k,l,tau in [(3,5,0),(3,6,1),(3,7,1),(4,11,2),(4,12,2),(4,13,2)]:
        p,q=Q(k,k*k-k+1),Q(l,l*l-l+1)
        G=k*(p-q)/((k-1)*p)
        h=l*(p-q)/((l-1)*q)
        gaps=[]
        for d in range(1,k+1):
            D=(1+tau)*G*d-tau
            vals=[]
            for m in range(1,l):
                bound=h*(l-m)/(1+h)
                if d<k:
                    bound=min(bound,m*h*d*(1-G)/(k-d))
                vals.append(bound)
            gaps.append(D-max(vals))
        if min(gaps)<0: raise ArithmeticError((k,l,gaps))
        print("Direct test",k,l,"minimum margin",min(gaps))

if __name__=="__main__":
    small_table()
    total=[0,0]
    for values in cases():
        res=pair(*values)
        print("Exchange test",*values,"accepted intervals",*res,flush=True)
        total=[a+b for a,b in zip(total,res)]
    print("All pair tests passed. Basic and quadratic checks:", *total)
