# Scope and checks

## Status

We checked work on Wigner negativity, attenuation, integrated negativity under photon loss, the Husimi function and zeros, including the original papers in the note. We found the parity identity, a persistence theorem for pure non-Gaussian inputs and a first derivative formula for negative volume. We did not locate the optimized threshold coefficient. Related extremal problems may use different language. Novelty and the analytic arguments remain subject to review.

The optimal shape within one-zero cells also follows from the classical extremal property of the Dedekind eta function times a power of the imaginary part. Page 7 includes a short direct proof for clarity. The remaining comparison involves arbitrary zero sets. The question differs from PC-90038 on a Wigner–Husimi inequality, PC-90544 on encoded infidelity, PC-90644 on Schatten norms and issue 9359 on two photon-count outcomes. That last problem also uses periodic holomorphic fields but its cell objective involves a logarithmic mean. The present one samples the first derivative at the zeros.

## Analytic audit

- The integration measure includes the inverse of pi. Including the transmitted-area factor converts twice the mean parity to a prefactor of 1+q. An incident single photon checks both factors.
- Dropping the quadratic term in the parity series gives only a one-sided estimate. The lower bound keeps it on disjoint disks with a local derivative bound. The small derivative region in the upper bound uses an area formula and counts inverse images. A pointwise Taylor expansion alone would leave the uniformity in the state unproved.
- For high multiplicity a derivative at the zero vanishes. The estimate is uniform under splittings and collisions. Disk overlap across square boundaries is handled by assigning positive points once for the upper bound and using isolation for the lower bound.
- Periodic solutions have infinite norm. Dilation gives normalized approximants after division by the norm. The reverse construction periodizes a finite polynomial. The numerator only needs lower semicontinuity in this direction.
- The uniform remainder does not impose a uniform energy bound or a zero separation condition. No uniqueness is claimed outside the one-zero shape comparison.

## Independent numerical routes

The Jacobi series derivative at the origin and the interval product agree beyond 50 decimal places. Eight periodic inputs are compared by Fourier truncation and by a direct complex theta series with two grid sizes each. A directional finite difference checks the gradient. The optimizer treats very close pairs as failed trials and supplies no bounds.

For the unnormalized polynomial z squared minus b with positive real b, the input occupies only levels zero and two. Attenuate its density matrix by binomial thinning, retaining the off-diagonal element with multiplier eta. In polar output coordinates with x equal to squared radius, the Wigner density is 2 exp(-2x) times (A-B cos(2 angle))/(2+b squared), where A and B are given in independent.py. Angular integration over the negative sectors gives the one-dimensional integral there. The three fixed b checks reproduce the predicted coefficients. Setting b=q lets the zeros merge and tests a smaller cubic signal. These quadratures are numerical diagnostics.

The one-sided verifier is exercised with four analytic scores and eleven nonwinning or malformed inputs. No valid counterexample is known to us. Searches and checks do not prove the proposed equality.
