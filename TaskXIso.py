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
pixelwidth = 10 #64
# print(type(pixelwidth))
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)

# print(x_coords)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)
Xc, Yc = np.meshgrid(x_coords, y_coords)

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

valbool = np.greater(values, 0.15)
# print(valbool)
filtered = np.where(valbool, values, np.nan)
filteredX = np.where(valbool, Xc, np.nan)[...,0]
print(filteredX)#
filteredY = np.where(valbool, Yc, np.nan)
filteredY = filteredY[...,0]
filteredX = filteredX[...,0] #TODO returns all NaNs??- fix this 
print(filteredY)
# filteredZ = np.where(valbool, Z, np.nan)
# print(np.ndim(filteredX))
# print(np.shape(filteredX))
# print(np.ndim(filteredZ())
def colourise(val):
    cmap = plt.get_cmap('inferno')
    rgba = cmap(val)
    rgba[..., 3] = val
    return rgba

valcol = colourise(filtered)

fig = plt.figure(layout="constrained")
ax = fig.add_subplot(projection = '3d')

zslice = -size
# print(np.ndim(np.full((len(filteredX),len(filteredY)), zslice)))
while zslice < size:
    zs = np.full_like(Xc, zslice)
    # print(zs)
    # print("zslice:", type(zslice), np.shape(zslice))
    # print("X:", filteredX.shape)
    # print("Y:", filteredY.shape)
    # print("Z:", zs.shape)
    # print(np.shape(Xc))
    # print(np.shape(zs))
    ax.plot_surface(filteredX, filteredY, zs)#np.full_like(filteredX, zslice), cmap = 'viridis')
    zslice += size/10

plt.show()
