# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import math
import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
import matplotlib.tri as tri
e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
mu = me # Approximation

atomic_Z = 1
n = 4
l = 2
m = 1
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

size = 20
<<<<<<< HEAD
pixelwidth = 100
=======
pixelwidth = 50
>>>>>>> refs/remotes/origin/main
space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)

# X, Y, Z = np.meshgrid(np.arange(-20,20,0.04), np.arange(-20,20,0.04), np.arange(-20,20, 0.4))
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)

def calculate(x, y, z, n, l, m):
    r = np.sqrt(x**2 + y**2)
    theta = np.arctan2(y,x) + np.pi/2
    phi = np.arccos(r,z)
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

space = calculate(X*1e-10, Y*1e-10, Z*1e-10, n, l, m)
<<<<<<< HEAD
space /= np.max(space)
print(space)

# ax.set(xlim=(X.min(),X.max()), ylim=(Y.min(),Y.max()),zlim=(Z.min(), Z.max()))
# fig.colorbar(C, ax=ax, fraction=0.02, pad=0.1, label='Name [units]')

im = plt.imshow(space, cmap='inferno', extent=[-size,size,-size,size,-size,size])
=======
# space /= np.max(space)
# print(space)

# im = plt.imshow(space, cmap='inferno', extent=[-size,size,-size,size,-size,size])
>>>>>>> refs/remotes/origin/main
plt.colorbar(im, fraction=0.046, pad=0.025)
plt.title(f"Hydrogenic orbitals \n (n,l,m) = ({n},{l},{m}) Z = {atomic_Z}")
plt.xlabel("x / Å")
plt.ylabel("y / Å")
plt.zlabel("y / Å")
plt.show()
<<<<<<< HEAD

# TODO: make sure 1D still works
""" 1D radial graph (nb function calls no longer same so may not work) 
for i in range(xgrid.shape[0]):
    x = xgrid[i]
    for j in range(ygrid.shape[0]):
        y = ygrid[j]
        phi = math.pi/2
        theta = np.arctan(y/x)
        r = (x**2 + y**2)**0.5
        s_x = (2*r)/(a*n)
        wavef = calculate(s_x, r, theta, phi, n, l, m)

        space[i,j] = 
        """
=======
>>>>>>> refs/remotes/origin/main
