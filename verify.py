"""Strict lower witness for the proposed optimal coefficient. See proof.pdf."""
import json
from math import factorial
from pathlib import Path
import sys
from flint import arb as R, acb as Z, ctx


def require(x):
    if not x:
        raise ValueError("invalid or inconclusive")


def benchmark(n):
    y = R(3).sqrt()/2
    r = (-2*R.pi()*y).exp()
    a = 4*R.pi()*y*(2*y).sqrt()
    logprod = -R.pi()*y/2
    for j in range(1, n+1):
        logprod += 6*(1-(-r)**j).log()
    err = 6*r**(n+1)/(1-r)/(1-r**(n+1))
    return a*(logprod+R(0,err.upper())).exp()


def polynomial(roots):
    p = [Z(1)]
    for a in roots:
        out = [Z(0) for _ in range(len(p)+1)]
        for j, c in enumerate(p):
            out[j] -= a*c
            out[j+1] += c
        p = out
    weight = sum(factorial(i)*abs(b)**2 for i,b in enumerate(p))
    num = R(0)
    for j,a in enumerate(roots):
        z = (-(abs(a)**2)).exp()
        for i,b in enumerate(roots):
            if i != j:
                z *= abs(a-b)**2
        num += z
    return num/weight


def values(data):
    require(type(data) is list and len(data)==3)
    bits,n,points = data
    require(type(bits) is type(n) is int and bits>=64 and n>=1)
    require(type(points) is list and len(points)>0)
    ctx.prec = bits
    roots = []
    for p in points:
        require(type(p) is list and len(p)==3 and all(type(v) is int for v in p))
        a,b,d = p
        require(d>0)
        roots.append(Z(a,b)/d)
    return polynomial(roots), benchmark(n)


def verify(data):
    score, target = values(data)
    require(score.is_finite() and target.is_finite() and score > target)
    return score, target


if __name__ == '__main__':
    require(len(sys.argv)==2)
    print("Strict counterexample",verify(json.loads(Path(sys.argv[1]).read_text())))
