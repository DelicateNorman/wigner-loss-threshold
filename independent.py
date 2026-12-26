"""Separate evaluations using theta series, negative angular sectors and quadrature."""
import numpy as np
import mpmath as mp
from figure import theta
from search import objective
from verify import benchmark, ctx

mp.mp.dps = 75
ctx.prec = 210
pi = mp.pi
tri = mp.sqrt(3)/2


def one(u,v):
    q = mp.expjpi(mp.mpc(u,v))
    return pi*v*mp.sqrt(2*v)*abs(mp.jtheta(1,0,q,1))**2


def cell(z,v,n):
    # In reduced coordinates use the complex series, including its Gaussian.
    x = np.arange(n)/n
    I = np.ones((n,n))
    val = 0.
    for i,(a,b) in enumerate(z):
        I *= theta(x-a,x[:,None]-b,v)
        val += np.prod([theta(a-c,b-d,v) for j,(c,d) in enumerate(z) if i!=j])
    return val*float(one(0,mp.mpf(v)))/(I.mean()*len(z)**2)


def volume(b,q):
    # Unnormalized input z^2-b, b real positive. x is output |alpha|^2.
    eta = (1+q)/2
    mid = (b+2*q)/(4*eta)
    scale = mp.sqrt(4*b*q+2*q*q)/(4*eta)
    def density(t):
        x = mid+t*scale
        A = b*b+2*q*q-16*eta*q*x+16*eta**2*x*x
        B = 8*b*eta*x
        angle = mp.acos(max(-1,min(1,A/B)))
        return 2*mp.exp(-2*x)*(B*mp.sin(angle)-A*angle)/pi
    return mp.quad(density,[-1,0,1])*scale/(2+b*b)


def run():
    K = one(mp.mpf('.5'),tri)
    assert abs(mp.mpf(benchmark(30).mid().str(56,radius=False))-K)<mp.mpf('1e-54')
    print("theta derivative",mp.nstr(K,45))
    rng = np.random.default_rng(417)
    for v in [1.,np.sqrt(3.)]:
        for k in [2,3,6,10]:
            z = np.vstack(([0,0],rng.random((k-1,2))))
            if k==2:
                z[1] = .5
            w = z[1:].ravel()
            a,g = objective(w,v)
            for mesh in [60,91]:
                other = cell(z,v,mesh)
                assert abs(other+a)<1e-10
            dr = rng.normal(size=w.shape)*1e-6
            delta = (objective(w+dr,v)[0]-objective(w-dr,v)[0])/2
            assert abs(delta-dr@g)<1e-12
            print("series",k,f"{v:.4f}",f"{other:.10f}")
    for b in [mp.mpf('.25'),mp.mpf('1.5'),mp.mpf('3')]:
        exact = 4*b*mp.exp(-b)/(2+b*b)
        vals = [volume(b,q)/q**2 for q in [mp.mpf('1e-3'),mp.mpf('1e-7'),mp.mpf('1e-12')]]
        assert abs(exact-vals[-1])<mp.mpf('1e-10')
        print("two zeros",b,*[mp.nstr(x,11) for x in vals+[exact]])
    for q in [mp.mpf('1e-4'),mp.mpf('1e-8')]:
        val = volume(q,q)
        assert 0 < val < 15*q**3
        print("merging zeros, volume/q^3",mp.nstr(val/q**3,10))


if __name__ == '__main__':
    run()
