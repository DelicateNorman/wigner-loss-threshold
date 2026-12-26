"""Local searches in flat rectangular supercells. No rigorous bounds."""
import numpy as np
from scipy.optimize import minimize
from math import pi, sqrt, exp, prod


def single(v):
    r = exp(-2*pi*v)
    return 4*pi*v*sqrt(2*v)*r**.25*prod((1-r**i)**6 for i in range(1,16))


def waves(t, v):
    m = np.arange(1, 7)
    a = 2*pi*t[...,None]*m
    amp = 2*np.exp(-pi*v*m*m/2)*(-1.)**m
    p, d = np.cos(a)*amp, -np.sin(a)*amp*2*pi*m
    return 1+p.sum(-1),p[...,::2].sum(-1),d.sum(-1),d[...,::2].sum(-1)


def factors(x,y):
    a,b,c,d = x
    e,f,g,h = y
    return a*e-2*b*f, c*e-2*d*f, a*g-2*b*h


def objective(w, v):
    z = np.r_[0.,0.,w].reshape(-1,2)
    k = len(z)
    x,y = z.T
    p,u,h = factors(waves(x[:,None]-x,v),waves(y[:,None]-y,1/v))
    np.fill_diagonal(p,1)
    np.fill_diagonal(u,0)
    np.fill_diagonal(h,0)
    prodrow = p.prod(1)
    total = prodrow.sum()
    if np.min(p)<1e-12:
        return 0.,np.zeros_like(w)
    coeff = (prodrow[:,None]+prodrow)/p
    dn = np.array([(coeff*t).sum(1) for t in (u,h)])
    t = np.arange(3*k+3)/(3*k+3)
    f,g,h = factors(waves(x[:,None,None]-t[None,:,None],v),
                    waves(y[:,None,None]-t,1/v))
    a = np.ones_like(f)
    a[1:] = np.cumprod(f[:-1],0)
    a[:-1] *= np.cumprod(f[:0:-1],0)[::-1]
    mean = (f*a).mean()
    dm = np.array([(a*t).mean((1,2)) for t in (g,h)])
    b = -single(v)/k**2/mean
    return b*total, (b*(dn-total/mean*dm)).T[1:].ravel()


if __name__ == '__main__':
    rng = np.random.default_rng(3127)
    for v in [1.,sqrt(3)]:
        for k in range(2,13):
            opt = [minimize(objective,rng.random(2*k-2),args=(v,),jac=True,method='L-BFGS-B',
                            options={'ftol':1e-14,'gtol':2e-8}) for _ in range(7)]
            best = min(opt,key=lambda a:a.fun)
            print(f'{v:.6f} {k:2d} {-best.fun:.11f} {np.linalg.norm(best.jac):.2g}',flush=True)
