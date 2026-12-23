"""Independent finite arithmetic audit for the q=16,64 excess-three Ramsey proof."""
from fractions import Fraction as F
from math import isqrt
S=10**14
def sq(x):
    a=isqrt(S*S*x)
    return F(a,S), F(a+1,S)
for q in (16,64):
    m=q-1
    N=m*q+4
    b=max(x for x in range(N+1) if (x-N*q//2)%3==0 and x*(q-2)**2<=(N-x)*(x+q-7))
    print(q,N,b)
    if q==16:
        # Enumerate (u,c) directly using original squared mixing bound.
        bound,u,c=max((4*m*min(b,u)+3*(2*(N-u)+c),u,c) for u in range(N+1) for c in range(N-u+1)
               if c*max(10*N-16*u,0)**2 <= (m+3)*(N-c)*u*(N-u))
        print('max, u, c',bound,u,c)
        C=F(bound,4*m*m)
    else:
        rho=sq(m+3)
        cap=[int(N*(12+r)/(q+r)) for r in rho]
        assert cap[0]==cap[1]
        print('H12 floor',cap[0])
        C=F(b,m)+F(3*(2*(N-b)+4*cap[0]),8*m*m)
    C+=F(5*(10*b+12*N),16*m**3)+F(35*81*N,128*m**3*(m-3))
    lower=q/sq(m-3)[1]-C/sq(m)[0]
    upper=q/sq(m-3)[0] - F((N*q//2)%3,m)/sq(m)[1]
    print('interval',float(lower),float(upper))
    assert isqrt(q)-1<lower<upper<isqrt(q)+1
    if q==16: assert F(30031,10000)<lower and upper<F(4585,1000)
    if q==64: assert F(70146,10000)<lower and upper<F(8259,1000)
