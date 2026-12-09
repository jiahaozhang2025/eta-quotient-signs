import mpmath as mp
f = lambda y: mp.exp(y)/mp.sqrt(2*mp.pi*y)
def ell_nu(nu,x0): return (1-1/(2*mp.sqrt(x0)))**(nu-0.5)*mp.gammainc(nu+0.5,0,mp.sqrt(x0),regularized=True)
def pm(m,y): return sum(mp.factorial(m+j)/(mp.factorial(j)*mp.factorial(m-j))*(2*y)**(-j) for j in range(m+1))
for w in (-0.5,-2.5,-4.5):
    m=int(0.5-w)
    for x0 in (1,1.5,2,3,5,8,12,20):
        for x in (x0, x0*1.3, x0*3):
            I=mp.besseli(w-1,x); lo=f(x)*(ell_nu(1-w,x0)-2*mp.exp(-2*x0)*pm(m,x0))
            if lo>I: print("VIOL",w,x0,x,I,lo)
    print(w,"ok; first x0 with ell>0:", [x0 for x0 in (1,1.5,2,3,5,8,12,20) if ell_nu(1-w,x0)-2*mp.exp(-2*x0)*pm(m,x0)>0][:1])
