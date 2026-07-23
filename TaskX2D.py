# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
import matplotlib.tri as tri

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*np.pi)
me = 9.11e-31
A = 1 #Hydrogen mass number (protium)
M = A * 1.66054e-27 #M = Au
mu = (me*M)/(me+M)

atomic_Z = 1
n = 3
l = 2
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

size = 20
pixelwidth = 500
space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth) #TODO add option of xy, xz, yz planes
y_coords = np.linspace(-size, size, pixelwidth)
X, Y = np.meshgrid(x_coords, y_coords)

def calculate(x, y, n, l, m):
    r = np.sqrt(x**2 + y**2)
    # theta = np.arccos(z/r) # Elev
    phi = np.arctan2(y,x) # Azi
    theta = np.pi/2 # Elev
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(sspec.factorial(n-l-1)/(2*n*sspec.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    if m < 0: omega = sspec.sph_harm_y(l, -1*m, theta, phi) - sspec.sph_harm_y(l, m, theta, phi) 
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m < 0: omega = sspec.sph_harm_y(l, m, theta, phi) + sspec.sph_harm_y(l, -1*m, theta, phi) 
    psi = R * omega
    return np.abs(psi)**2

space = calculate(X*1e-10, Y*1e-10, n, l, m)
space /= np.max(space)

im = plt.imshow(space, cmap='inferno', extent=[-size,size,-size,size,-size,size])
plt.colorbar(im, fraction=0.046, pad=0.025)
plt.title(f"Hydrogenic orbitals \n (n,l,m) = ({n},{l},{m}) Z = {atomic_Z}")
plt.xlabel("x / Å")
plt.ylabel("y / Å")
plt.show()

