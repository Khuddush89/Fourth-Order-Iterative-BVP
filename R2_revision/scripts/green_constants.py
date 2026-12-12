"""Green's function constants for the BVP
   u'''' - (l1^2+l2^2) u'' + l1^2 l2^2 u = g,  u(0)=u''(0)=u'(1)=u'''(1)=0.
Reproduces the referee's numbers and all constants used in the revised paper.
High precision (mpmath, 30 digits)."""
import mpmath as mp
mp.mp.dps = 30

def Phi(y, z, s):
    if z <= s:
        return mp.sinh(y*z)*mp.cosh(y*(1-s))/(y*mp.cosh(y))
    return mp.sinh(y*s)*mp.cosh(y*(1-z))/(y*mp.cosh(y))

def G(l1, l2, z, s):
    return (Phi(l1, z, s)-Phi(l2, z, s))/(l2**2-l1**2)

def dGdz(l1, l2, z, s):
    if z <= s:
        a = mp.cosh(l1*z)*mp.cosh(l1*(1-s))/mp.cosh(l1)-mp.cosh(l2*z)*mp.cosh(l2*(1-s))/mp.cosh(l2)
    else:
        a = mp.sinh(l2*s)*mp.sinh(l2*(1-z))/mp.cosh(l2)-mp.sinh(l1*s)*mp.sinh(l1*(1-z))/mp.cosh(l1)
    return a/(l2**2-l1**2)

def W(l1, l2, z):
    f = lambda y: (1-mp.cosh(y*(1-z))/mp.cosh(y))/y**2
    return (f(l1)-f(l2))/(l2**2-l1**2)

def AG(l1, l2):
    return ((1-mp.sech(l1))/l1**2-(1-mp.sech(l2))/l2**2)/(l2**2-l1**2)

def DG(l1, l2):
    """int_0^1 G(s,s) ds in closed form: int_0^1 sinh(ys)cosh(y(1-s)) ds = (1/2)(sinh y/y ... )"""
    # sinh(ys)cosh(y(1-s)) = (sinh(y) + sinh(y(2s-1)))/2 ; integral over [0,1] = sinh(y)/2
    f = lambda y: mp.sinh(y)/2/(y*mp.cosh(y))
    return (f(l1)-f(l2))/(l2**2-l1**2)

def GammaG(l1, l2):
    return (mp.tanh(l1)/l1-mp.tanh(l2)/l2)/(l2**2-l1**2)

def LG(l1, l2):
    return (1-mp.sech(l2))/l2**2

def LGopt_grid(l1, l2, n=401):
    best = (mp.mpf(0), None)
    for i in range(n):
        z = mp.mpf(i)/(n-1)
        for j in range(n):
            s = mp.mpf(j)/(n-1)
            v = abs(dGdz(l1, l2, z, s))
            if v > best[0]:
                best = (v, (float(z), float(s)))
    return best

if __name__ == "__main__":
    l1, l2 = mp.mpf(1), mp.mpf(2)
    print("Referee check (l1,l2)=(1,2):")
    print("  int_0^1 G(s,s) ds   quad =", mp.nstr(mp.quad(lambda s: G(l1,l2,s,s),[0,1]),12),
          " closed =", mp.nstr(DG(l1,l2),12))
    print("  int_0^1 G(1,s) ds   quad =", mp.nstr(mp.quad(lambda s: G(l1,l2,1,s),[0,1]),12),
          " W(1)=A_G =", mp.nstr(AG(l1,l2),12))
    for zz in [0.25,0.5,0.75,1]:
        z = mp.mpf(zz)
        q = mp.quad(lambda s: G(l1,l2,z,s),[0,z,1])
        print("  z=%.2f  quad int G(z,s)ds=%s  W(z)=%s" % (zz, mp.nstr(q,12), mp.nstr(W(l1,l2,z),12)))
    print()
    for (a,b) in [(0.5,1),(1,2),(1,3),(2,4),(3,6)]:
        a=mp.mpf(a); b=mp.mpf(b)
        lo,(zz,ss)=LGopt_grid(a,b,201)
        print("(%s,%s): A_G=%s  intGdiag=%s  Gamma=%s  L_G=%s  L_G^opt(grid)=%s at %s  dGdz(0,1)=%s" % (
            a,b, mp.nstr(AG(a,b),10), mp.nstr(DG(a,b),10), mp.nstr(GammaG(a,b),10), mp.nstr(LG(a,b),10),
            mp.nstr(lo,10),(zz,ss), mp.nstr(dGdz(a,b,0,1),10)))
