# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
import sys
from matplotlib.widgets import Slider

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*np.pi)
me = 9.11e-31
A = 1 #Hydrogen mass number (protium)
M = A * 1.66054e-27 #M = Au
mu = (me*M)/(me+M)
atomic_Z = 1
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

if len(sys.argv) < 4:
    n, l, m = 3, 2, 1
    print(f"Values for n, l, or m missing in system arguments - running instead with script values ({n}, {l}, {m}). Try calling as 'py Task1.py n l m'.")
else:
    n = int(sys.argv[1])
    l = int(sys.argv[2])
    m = int(sys.argv[3])

r_max = int(sys.argv[4]) if len(sys.argv) > 4 else 10

fig = plt.figure(figsize = [8,5],num='Task 10.1 — Hydrogenic Orbitals (1D)')
ax = fig.add_axes([0.35,0.1,0.6,0.75])
thax = fig.add_axes([0.1,0.1,0.1,0.75])
thax.add_artist(thax.yaxis)
thax.set_yticks([0, np.pi/2, np.pi], labels = ['0', 'π/2', 'π'])
thax.tick_params(labelsize=8, right=False, left=False, labelright=True, labelleft=False, direction='in')
thax.tick_params(axis='y', pad=-10)
phax = fig.add_axes([0,0.1,0.1,0.75])
phax.add_artist(phax.yaxis)
phax.set_yticks([0, np.pi, 2*np.pi], labels = ['0', 'π', '2π'])
phax.tick_params(labelsize=8, right=False, left=False, labelright=True, labelleft=False, direction='in')
phax.tick_params(axis='y', pad=-10)

def calculate1D(r, theta, phi, n, l, m):
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(sspec.factorial(n-l-1)/(2*n*sspec.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    if m < 0: omega = sspec.sph_harm_y(l, -1*m, theta, phi) - sspec.sph_harm_y(l, m, theta, phi) 
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m > 0: omega = sspec.sph_harm_y(l, m, theta, phi) + sspec.sph_harm_y(l, -1*m, theta, phi) 
    psi = R * omega
    # return np.abs(psi)**2
    ax.plot(r,np.abs(psi)**2)

def plot1D(r_max, n, l, m):
    init_theta = np.pi/2
    init_phi = np.pi
    r_vals = np.linspace(0, r_max*1e-10, 1000)

    calculate1D(r_vals, init_theta, init_phi, n, l, m)

    def update(val):
        ax.clear()
        # print(theta_slider.val,phi_slider.val)
        calculate1D(r_vals, theta_slider.val, phi_slider.val, n, l, m)
        #NOTE added the following two lines in- not sure if it looks better or worse
        ax.set_xlabel("r / m")
        ax.set_ylabel("Probability Density")
        fig.canvas.draw_idle()

    thax.set_title("θ (Elev)", color="0", pad=10)
    theta_slider = Slider( 
        label="",
        ax=thax,
        valmin=0,
        valmax=np.pi,
        valinit=init_theta,
        orientation = 'vertical',
        initcolor='white')
    # TODO add axis marks and ticks
    theta_slider.on_changed(update)

    phax.set_title("φ (Azi)", color="0", pad=10)
    phi_slider = Slider(
        label="",
        ax=phax,
        valmin=0,
        valmax=2*np.pi,
        valinit=init_phi,
        orientation = 'vertical',
        initcolor='white')
    phi_slider.on_changed(update)

    fig.suptitle(f"Hydrogenic orbitals \n (n,l,m) = ({n},{l},{m}) Z = {atomic_Z}")
    ax.set_xlabel("r / m")
    ax.set_ylabel("Probability Density")
    plt.show()

if n > 0 and l >= 0 and l < n and np.abs(m) <= l:
    plot1D(r_max, n, l, m)
else: print(f"Invalid values for n, l, m ({n}, {l}, {m}) encountered. Please ensure\n 1. n > 0 \n 2. 0 <= l < n \n 3. -l <= m <= l")
