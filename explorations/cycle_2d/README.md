# 2D ferrofluid free surface: self-consistent cycle (field -> shape -> M -> field)

Dimensionless: l_c = sqrt(sigma/rho g) = 1, pressure sqrt(rho g sigma) = 1, mu0 = 1.
Deep linear fluid (chi) under vacuum, periodic in x, height function z = h(x).

- ferro2d.py        core: periodic Nystrom BEM (spectral, singularity-subtracted) + Newton shape solve + cycle
- exp_rate.py       (Fig1) contraction factor vs (M/Mc)^2, critical slowing, tangential-field lambda<-1
- newton_branch.py  amplitude-parametrised Newton continuation in Fix(Z2) + Jacobian eigenvalues (even/odd sectors)
                    usage: python3 newton_branch.py <chi> <N> <Amax>
- refine384.py / check_res2.py   resolution checks of branch stability
- hyst.py           Picard-only hysteresis ramp (python3 hyst.py 6 384)
- tricrit.py        Landau coefficient c(chi):  M/Mc - 1 = c A^2,  c = 5/32 - Lambda^2/2
- nonuni*.py        non-uniform field H_z = H0 + A e^{-kz} cos kx (period 6 lambda_c), Aitken acceleration
- plots.py          figures from the *.json results
Notes: the Nyquist mode must be projected out (invisible to spectral curvature, not to BEM -> spurious lambda>>1).
Steep spikes need ~>64 points per l_c*2pi per unit slope; under-resolution shows up as spurious lambda>1.
