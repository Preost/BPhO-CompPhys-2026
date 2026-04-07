# Kelvin wake computation Upgraded with Numba + Gauss–Legendre integration
# Credit for original formulation: Christian Hill (scipython.com)

import numpy as np
import matplotlib.pyplot as plt
from numba import njit, prange


# Grid resolution (increase for higher quality images)
nx, ny = 1200, 1200
xgrid = np.linspace(0, 100 , nx)
ygrid = np.linspace(-50 , 50, ny)

# Output array
z = np.empty((ny, nx))

# Precompute Gauss–Legendre nodes & weights
nquad = 1000  # quadrature points (increase for accuracy)
nodes, weights = np.polynomial.legendre.leggauss(nquad)
# Map from [-1,1] to [-π/2, π/2], avoiding exact endpoints
eps = 1e-6
thetas = 0.5 * (nodes * (np.pi - 2*eps))   # scaled
thetas += -0.5 * (np.pi - 2*eps)           # shifted
wts = 0.5 * (np.pi - 2*eps) * weights      # scaled weights

# Core integrand
@njit(fastmath=True)
def integrand(theta, rho, phi):
    return np.cos(rho * np.cos(theta - phi) / (np.cos(theta) ** 2))

# Integration over theta
@njit(fastmath=True)
def integrate_point(rho, phi, thetas, wts):
    total = 0.0
    for k in range(thetas.shape[0]):
        total += wts[k] * integrand(thetas[k], rho, phi)
    return total

# Main computation loop (parallelized)
@njit(parallel=True, fastmath=True)
def compute_field(xgrid, ygrid, thetas, wts, z):
    for j in prange(xgrid.shape[0]):
        x = xgrid[j] 
        for i in range(ygrid.shape[0]):
            y = ygrid[i] 
            rho = np.hypot(x, y)
            phi = np.arctan2(y, x)
            z[i, j] = integrate_point(rho, phi, thetas, wts)

# Run the compute
compute_field(xgrid, ygrid, thetas, wts, z)

# Plot and save results
plt.figure(figsize=(19.2, 10.8), dpi=300)
plt.imshow(z, extent=[xgrid.min(), xgrid.max(), ygrid.min(), ygrid.max()], cmap="viridis", origin="lower", interpolation="spline36")
plt.title("Kelvin Wake Model (using numpy and numba)")
plt.savefig("kelvin-wake--1.png", dpi=300, bbox_inches="tight", pad_inches=1)
plt.clf()
plt.close('all')
