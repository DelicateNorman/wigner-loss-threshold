"""Analytic fixtures and negative tests."""
from verify import R, values, verify
single = [[0,0,1]]
pair = [[-1,0,1],[1,0,1]]
for roots, theory in [
        (single, lambda:R(1)),
        (single*3, lambda:R(0)),
        (pair, lambda:8*(-R(1)).exp()/3),
        ([[1,2,2]],lambda:(-R(5)/4).exp()*4/9)]:
    result, K = values([192,24,roots])
    assert result.overlaps(theory()) and result.rad()<R("1e-50")
print("analytic scores",4)
print("triangular benchmark",K.str(45))
for bits,n,ps in [(64,1,single),(192,20,pair),(192,24,single*3),(128,6,[[1,0,2],[3,-1,2],[2,-5,3]]),
                  (20,1,single),(100,0,single),(80,10,[]),(80,10,[[1,0,0]]),
                  (80,10,[[False,1,1]]),(96,10,[[1,1]]),(96,10,[[1,2,3.5]])]:
    try:
        verify([bits,n,ps])
    except ValueError:
        continue
    raise RuntimeError("accepted an invalid witness")
print("rejections",11)
