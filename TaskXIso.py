import math
import numpy as np
import scipy.special as sspec
import matplotlib.pyplot as plt

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
mu = me # Approximation

atomic_Z = 1
n = 5
l = 4
m = -4
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

size = 20e-10
pixelwidth = 64 #64
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)

X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)

def calculate(x, y, z, n, l, m):
    r = np.sqrt(x**2 + y**2 + z**2)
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

values = calculate(X, Y, Z, n, l, m)
values /= np.max(values)

vhigh = np.ma.masked_outside(values, 0.75, 1)
print(vhigh)
vmed = np.ma.masked_inside(values, 0.45, 0.5)
vlow = np.ma.masked_inside(values, 0.15, 0.2)

fig = plt.figure(layout="constrained")
ax = fig.add_subplot(projection = '3d')
# x,y,z = vhigh
ax.plot_trisurf(vhigh[0],vhigh[1],vhigh[2])

# ax.plot_surface(vhigh[0], vhigh[1], vhigh[2], cmap = 'viridis')
# ax.plot_surface(vmed[0])
# ax.plot_surface(vlow)

plt.show()
