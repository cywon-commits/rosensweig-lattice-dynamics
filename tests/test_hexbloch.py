"""Bloch linearization around the nonlinear hexagon (rosensweig_ld.hexbloch)."""
import numpy as np

from rosensweig_ld.hexcell import HexCell
from rosensweig_ld.hexbloch import BlochProblem, full_cell, omega2

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])


def _state(chi=0.5, N=12, Nz=12, amp=0.22):
    red = HexCell(chi, N=N, Nz=Nz, A=A0, ops='D6')
    b1, b2 = red.Bv[:, 0], red.Bv[:, 1]
    h, _, ok = red.anderson(amp*red.star([b1, b2, b1 + b2]), tol=1e-11)
    assert ok
    cf = full_cell(chi, N, Nz, A0)
    return cf, h[red.orb]


def test_flat_surface_is_diagonal():
    """Flat surface: K_q = L(|G+q|) = k^2 + 1 - M^2 mu k/(1+mu), G_q = |G+q| on plane waves."""
    cf, hf = _state()
    bp = BlochProblem(cf, 0*hf)
    q = np.array([0.13, 0.07])
    K, G = bp.hessian(q), bp.dtn(q)
    mu, M = cf.mu, cf.chi*cf.Hc
    for n1, n2 in ((0, 0), (1, 0), (1, 1)):
        Gv = n1*cf.Bv[:, 0] + n2*cf.Bv[:, 1]
        k = np.linalg.norm(Gv + q)
        u = np.exp(1j*cf.xy @ Gv)
        assert np.abs(K @ u - (k**2 + 1 - M**2*mu*k/(1 + mu))*u).max() < 1e-8
        assert np.abs(G @ u - k*u).max() < 1e-8


def test_gamma_hessian_matches_finite_differences_and_goldstone():
    """q = 0: K v equals the finite-difference derivative of the residual; translations are zero modes."""
    cf, hf = _state()
    bp = BlochProblem(cf, hf)
    K = bp.hessian([0.0, 0.0])
    rng = np.random.default_rng(1)
    N = cf.N
    v = rng.standard_normal((N, N))
    k2 = np.add.outer(np.fft.fftfreq(N)**2, np.fft.fftfreq(N)**2)*N**2
    v = np.real(np.fft.ifft2(np.fft.fft2(v)*np.exp(-0.3*k2))).ravel(); v -= v.mean()
    R = lambda h: cf.curvature(h) + h - cf.pressure(h)
    e = 1e-5
    fd = (R(hf + e*v) - R(hf - e*v))/(2*e)
    assert np.abs(K @ v - fd).max() < 1e-5*np.abs(fd).max()
    gx = cf.H['x'] @ hf
    assert np.abs(K @ gx).max() < 5e-3*np.abs(gx).max()
    w2, _ = omega2(K, bp.dtn([0.0, 0.0]))
    assert np.sort(np.abs(w2))[1] < 1e-4          # two acoustic zero modes (first optical ~0.05)


def test_symmetry_sectors_reproduce_full_spectrum():
    """Sector reduction (subgroup characters, Bloch phases on the BZ edge) gives the full-grid spectrum."""
    from rosensweig_ld.hexbloch import spectrum, full_operators
    cf, hf = _state(N=10, Nz=8)
    bp = BlochProblem(cf, hf)
    b1, b2 = cf.Bv[:, 0], cf.Bv[:, 1]
    for q in (np.zeros(2), b1/2, (2*b1 + b2)/3, 0.5*b1 + 0.3*(2*b1 + b2)/3 - 0.3*b1/2):   # Gamma, M, K, M-K edge
        full = np.sort(omega2(bp.hessian(q), bp.dtn(q))[0])[:8]
        assert np.abs(spectrum(bp, q, 8)[0] - full).max() < 1e-10
        Kf, Gf = full_operators(bp, q)
        assert np.abs(Kf - bp.hessian(q)).max() < 1e-10*np.abs(Kf).max()


def test_goldstone_correction_zero_modes():
    """The acoustic-sum-rule correction makes the translation pair exactly zero at Gamma and keeps the optical levels."""
    from rosensweig_ld.hexbloch import GoldstoneCorrection, spectrum, spectrum_corrected
    cf, hf = _state(N=10, Nz=8)
    bp = BlochProblem(cf, hf)
    gc = GoldstoneCorrection(bp, 'defl')
    raw = spectrum(bp, np.zeros(2), 6)[0]
    cor = spectrum_corrected(bp, np.zeros(2), gc, 6)
    assert np.abs(cor[:2]).max() < 1e-10
    assert np.abs(cor[2:5] - raw[2:5]).max() < 1e-8
