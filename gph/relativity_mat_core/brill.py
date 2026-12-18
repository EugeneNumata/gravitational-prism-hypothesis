"""Time-symmetric Brill data, Eqs. (3)-(5) of arXiv:2305.17171, lengths in sigma."""
import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import spsolve
from scipy.integrate import simpson


def derivative(n, radial):
    # Dimensionless second derivative on a half-axis, with even inner ghosts.
    # The exterior ghost uses the monopole Robin condition, added separately.
    drift = .5/np.arange(1, n+1) if radial else np.zeros(n)
    lower = 1-drift
    upper = np.r_[1., 1+drift[:-1]]
    lower[-1] = 2
    diag = np.full(n+1, -2.)
    diag[0] = -4 if radial else -2
    upper[0] = -diag[0]
    return diags([lower, diag, upper], [-1, 0, 1])


def initial_slice(amplitude, extent, resolution):
    """Solve for u=psi-1, then evaluate ADM mass and central vacuum Kretschmann."""
    n = extent*resolution
    step = 1./resolution
    axis = np.linspace(0., extent, n+1)
    rho, z = np.meshgrid(axis, axis, indexing='ij')
    radius2 = rho*rho+z*z
    potential = amplitude*np.exp(-radius2)*(2-12*rho**2+4*rho**2*radius2)/8
    laplace = (kron(derivative(n, True), eye(n+1)) +
               kron(eye(n+1), derivative(n, False)))/step**2
    robin = np.zeros_like(rho)
    robin[-1, :] -= (1+.5/n)*2*extent/(step*radius2[-1, :])
    robin[:, -1] -= 2*extent/(step*radius2[:, -1])
    operator = (laplace + diags((potential+robin).ravel())).tocsc()
    u = spsolve(operator, -potential.ravel()).reshape(rho.shape)
    psi = 1+u
    if not np.all(np.isfinite(psi)) or psi.min() <= 0:
        raise ValueError("Non-positive conformal factor")
    residual = operator @ u.ravel() + potential.ravel()
    mass = 2*simpson(simpson(rho*potential*psi, x=axis), x=axis)
    # K_ij=0, hence magnetic Weyl vanishes and electric Weyl equals 3-Ricci.
    # At the regular center E_xx=E_yy=-E_zz/2 in an orthonormal frame.
    center = psi[0, 0]
    zz = 2*(u[0, 1]-u[0, 0])/step**2
    ezz = (-1.5*amplitude-2*zz/center)/center**4
    return dict(A=amplitude, outer_sigma=extent, points_per_sigma=resolution,
                psi_origin=center, ADM_GM_over_c2_sigma=mass,
                central_Kretschmann_sigma4=12*ezz**2,
                max_discrete_residual_sigma2=np.max(abs(residual)))
