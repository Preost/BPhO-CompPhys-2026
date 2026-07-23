# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import math
import numpy as np
import scipy.special as sspec
import matplotlib.pyplot as plt

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
A = 1 #Hydrogen mass number (protium)
M = A * 1.66054e-27 #M = Au
mu = (me*M)/(me+M)

atomic_Z = 1
n = 4
l = 3
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)
orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

size = 20e-10
pixelwidth = 64 #64
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)

# X, Y, Z = np.meshgrid(np.arange(-20,20,0.04), np.arange(-20,20,0.04), np.arange(-20,20, 0.4))
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)

def calculate(x, y, z, n, l, m):
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = np.arccos(z/r)
    phi = np.arctan2(y,x)
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(math.factorial(n-l-1)/(2*n*math.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    if m < 0: omega = sspec.sph_harm_y(l, -1*m, theta, phi) - sspec.sph_harm_y(l, m, theta, phi) 
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m < 0: omega = sspec.sph_harm_y(l, m, theta, phi) + sspec.sph_harm_y(l, -1*m, theta, phi) 
    psi = R * omega
    return np.abs(psi)**2

values = calculate(X, Y, Z, n, l, m)
values /= np.max(values)
valbool = np.greater(values, 0.15)
filtered = np.where(valbool, values, np.nan)

def colourise(val):
    cmap = plt.get_cmap('inferno')
    rgba = cmap(val)
    rgba[..., 3] = val
    return rgba

valcol = colourise(filtered)

fig = plt.figure(layout="constrained")
ax = fig.add_subplot(projection = '3d')
ax.voxels(valbool, facecolors = valcol)
ax.set_aspect('equal')
ax.set_xlabel('x / Å')
ax.set_ylabel('y / Å')
ax.set_zlabel('z/  Å')
# TODO fix axes scaling to be angstroms not voxels
# ax.set_xticks([0, pixelwidth/4, pixelwidth/2, 3*pixelwidth/2, pixelwidth])
# ax.set_yticks([0, pixelwidth/4, pixelwidth/2, 3*pixelwidth/2, pixelwidth])
# ax.set_zticks([0, pixelwidth/4, pixelwidth/2, 3*pixelwidth/2, pixelwidth])
# ax.set_xticklabels([-1*size*1e10, -0.5*size*1e10, 0, 0.5*size*1e10, size*1e10], color="1")

plt.title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}')
plt.show()

"""
# ax.set(xlim=(X.min(),X.max()), ylim=(Y.min(),Y.max()),zlim=(Z.min(), Z.max()))
# fig.colorbar(C, ax=ax, fraction=0.02, pad=0.1, label='Name [units]')

im = plt.imshow(space, cmap='inferno', extent=[-size,size,-size,size,-size,size])
plt.colorbar(im, fraction=0.046, pad=0.025)
plt.title(f"Hydrogenic orbitals \n (n,l,m) = ({n},{l},{m}) Z = {atomic_Z}")
plt.xlabel("x / Å")
plt.ylabel("y / Å")
plt.show()
"""
