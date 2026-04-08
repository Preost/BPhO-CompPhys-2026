import math
import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31

Z=1
n=3
L=2
M=0
a=5.29e-11

fig, ax = plt.subplots()
size =  1200
xgrid = np.linspace(-10e-10, 10e-10, size)
ygrid = np.linspace(-10e-10, 10e-10, size)
space = np.empty((size, size))

def Y(deg, order, theta, phi):
    harm = sspec.sph_harm_y(deg, order, theta, phi)

def calculate(s_x, r, theta, phi, n, L, M):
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
        omega = Y(L,-M,abs(theta), phi

for i in range(xgrid.shape[0]):
    x = xgrid[i]
    for j in range(ygrid.shape[0]):
        y = ygrid[j]
        phi = math.pi/2
        theta = np.arctan(y/x)
        r = (x**2 + y**2)**0.5
        s_x = (2*r)/(a*n)
        calculate(s_x, r, theta, phi, n, L, M)
