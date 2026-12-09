import mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps=25
def ded(h,k):
    h%=k; s=Fr(0)
    for r in range(1,k):
        a=Fr(r,k)-Fr(1,2); x=Fr(h*r,k); fx=x-(x.numerator//x.denominator)
        s+=a*(0 if fx==0 else fx-Fr(1,2))
    return s
def eta(t):
    q=mp.exp(2j*mp.pi*t); p=mp.mpc(1); x=mp.mpc(1)
    for i in range(1,3000):
        x*=q; p*=(1-x)
        if abs(x)<1e-30: break
    return mp.exp(2j*mp.pi*t/24)*p
def G(row,t):
    v=mp.mpc(1)
    for d,e in row: v*=eta(d*t)**e
    return v
row=((1,-1),(2,4),(3,-3),(4,1))  # w=1/2, L=12
w=Fr(1,2)
tau=mp.mpc(0.13,0.41)
for (a,b,c,d) in [(5,2,12,5),(7,4,12,7),(1,0,24,1),(11,2,60,11),(-1,0,-12,-1),(5,-2,-12,5)]:
    assert a*d-b*c==1
    if c<0: a,b,c,d=-a,-b,-c,-d
    gt=(a*tau+b)/(c*tau+d)
    ph=sum(e*(Fr((a+d)*dd,12*c)-ded(d,c//dd)) for dd,e in row)
    v=mp.exp(1j*mp.pi*mp.mpf(ph.numerator)/ph.denominator)
    fac=(mp.sqrt(-1j*(c*tau+d)))**int(2*w)
    print((a,b,c,d), mp.nstr(abs(G(row,gt)/(v*fac*G(row,tau))-1),5))
