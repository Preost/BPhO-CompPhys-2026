# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import math
import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
mu = me # Approximation TODO add formula

atomic_Z = 1
n = 4
l = 2
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

r_vals = np.linspace(0, 10, 1000)

def calculate1D(r, theta, phi, n, l, m):
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(math.factorial(n-l-1)/(2*n*math.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    omega = sspec.sph_harm_y(l, m, theta, phi)
    psi = R * omega
    return np.abs(psi)**2

# TODO fix scaling (could be to do with "A" and "mu")
prob_density = calculate1D(r_vals*1e-10, 0, np.pi/2, n, l, m)
plt.plot(r_vals, prob_density)
plt.title(f"Hydrogenic orbitals \n (n,l,m) = ({n},{l},{m}) Z = {atomic_Z}")
plt.xlabel("x / Å")
plt.ylabel("Probability Density")
plt.show()
