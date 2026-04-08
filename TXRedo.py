import math
import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
 #TODO: check scaling for s-orbitals (circular ring ones e.g. 2,0,0 3,0,0 4,0,0)
Z=1
n=4
L=2
M=0
a=5.29e-11

def Y(deg, order, theta, phi):
    harm = sspec.sph_harm_y(deg, order, theta, phi)
    return harm
def calculate(x,y, n=3, L=2, M=0):
    r = ((x**2)+(y**2))**0.5
    theta = np.arctan(y/x)
    phi = math.pi/2
    s_x = (2*r)/(a*n)
    #Zeta
    zeta_total = 0
    for k in range(0, n-L):
        term = (math.factorial(L+n)*(-1*s_x)**k)/(math.factorial(2*L+1+k)*math.factorial(n-L-1-k)*math.factorial(k))
        zeta_total += term
    #Radial
    R = zeta_total * s_x**L * np.exp(-0.5*s_x) * (2/(a*n))**1.5
    R = R * (math.factorial(n-L-1)/(2*n*math.factorial(n+L)))**0.5
    #Omega + Y
    if M <0:
        omega = Y(L,-M,abs(theta), phi) - Y(L, M, abs(theta), phi)
    elif M ==0:
        omega = Y(L, 0, abs(theta), phi)
    else:
        omega = Y(L, M, abs(theta), phi) + Y(L, -M, abs(theta), phi)
    psi = omega * R
    return abs(psi)**2
x_coords = np.linspace(-10e-10, 10e-10, 1200)
y_coords = np.linspace(-10e-10, 10e-10, 1200)
space = np.empty((1200,1200))
for i in range(0, len(x_coords)):
    x = x_coords[i]
    for j in range(0, len(x_coords)):
        y = y_coords[j]
        space[i,j] = calculate(x,y, n, L, M)
space /= np.amax(space)
plt.imshow(space,extent=[x_coords.min(), x_coords.max(), y_coords.min(), y_coords.max()],cmap='terrain')
plt.show()
"""
for i in range(xgrid.shape[0]):
    x = xgrid[i]
    for j in range(ygrid.shape[0]):
        y = ygrid[j]
        phi = math.pi/2
        theta = np.arctan(y/x)
        r = (x**2 + y**2)**0.5
        s_x = (2*r)/(a*n)
        wavef = calculate(s_x, r, theta, phi, n, L, M)

        space[i,j] = 
        """
