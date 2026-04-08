# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import matplotlib.pyplot as plt
from dataclasses import dataclass
import math
import numpy as np
import cmath
import scipy.special as spec

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
mu = me #approx

Z = 1
A = 1
r = 0
n = 3
l = 2
a0 = e0 * h ** 2 / (math.pi * me * e ** 2)
a = me * a0 / (mu * Z)

fig, ax = plt.subplots()
size =  1200
xgrid = np.linspace(-10e-10, 10e-10, size)
ygrid = np.linspace(-10e-10, 10e-10, size)
space = np.empty((size, size))

def Zeta(x, l, n):
    total = 0
    for k in range(0, n-l):
        term = (math.factorial(l+n) * (-1*x)**k)/(math.factorial(2*l + 1 +k) * math.factorial(n-l-1-k) * math.factorial(k))
        total += term
    return total

def R(x, n, l, z):
    root = (math.factorial(n-l-1)/(2 * n * math.factorial(n+l)))**0.5
    term = root * (2/(a*n))**1.5 * x**l * cmath.exp(-0.5*x) * z
    return term

def Y(theta, phi, l, m):
    # P = spec.assoc_legendre_p(l, m, math.cos(theta))
    
    # P = np.polynomial.legendre.legval2d(l, math.cos(theta)) #TODO:legroots? Scipy
    # val = np.polynomial.legendre.legval(math.cos(theta), P)
    # roots = np.polynomial.legendre.legroots(P)
    # thingy = (-1)**m * ((2*l + 1)*math.factorial(l-m) / ((4*math.pi)*math.factorial(l+m)))**.5 * P[0] * np.exp(1j*m*phi)
    thingy = spec.sph_harm_y(l, m, theta, phi)
    # print(thingy)
    return thingy

def Omega(theta,phi,l,m):
    if m < 0:
        return Y(theta,phi,l,-1*m) - Y(theta,phi,l,m)
    elif m == 0:
        return Y(theta,phi,l,0)
    elif m > 0:
        return Y(theta,phi,l,-1*m) + Y(theta,phi,l,m)

def psi(r,theta,phi,n,l,m):
    x = (2*r)/(a*n)
    z = Zeta(x, l, n)
    return R(r,n,l,z) * Omega(theta,phi,l,m)

def compute():
    for i in range(xgrid.shape[0]):
        x = xgrid[i]
        for j in range(ygrid.shape[0]):
            y = ygrid[j]
            phi = abs(np.arctan2(y,x))
            r = (x**2 + y**2)**0.5
            m=0
            theta = 0 #np.pi/6
            # wf = psi(r, theta, phi, n, l, m)
            # print(wf)
            wf = psi(r, theta, phi, n, l, m)
            # print(i, j, abs(wf)**2)
            # space[i,j] = (abs(psi(r, theta, phi, n, l, m)))**2
            space[i, j] = abs(wf)**2

compute()
''' #1D radial graph - consider re-adding in later
prob = []
rad = []
while r < 4e-10:
    x = (2*r)/(a*n)
    z = Zeta(x, l, n)
    p = R(x, n, l, z)
    rad.append(r * 1e10) # Fixing units to be in angstroms and per-angstroms
    prob.append(p**2 * 1e-30)
    r+=0.01e-10
ax.plot(rad, prob)
ax.set_xlim([0,4])
ax.set_ylim(bottom=0)
ax.set_xlabel('Radius / Å')
ax.set_ylabel('Probability Density / Å⁻¹')
ax.set_title(f'Hydrogenic Atom: Z={Z}, A={A}, n={n}, ℓ={l}')
plt.show()
'''

plt.imshow(space,extent=[xgrid.min(), xgrid.max(), ygrid.min(), ygrid.max()],cmap='viridis')
plt.show()
# plt.imshow(z, extent=[xgrid.min(), xgrid.max(), ygrid.min(), ygrid.max()], cmap="viridis", origin="lower", interpolation="spline36")
