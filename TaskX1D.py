# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import math
import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
from matplotlib.widgets import Slider

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
mu = me # Approximation TODO add formula

atomic_Z = 1
n = 3
l = 0
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

init_theta = np.pi/2
init_phi = np.pi/2
r_vals = np.linspace(0, 10e-10, 1000)

fig,ax = plt.subplots(1,3,layout="constrained")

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
    # return np.abs(psi)**2
    ax[2].plot(r,np.abs(psi)**2)

# calculate1D(r_vals, init_theta, init_phi, n, l, m)
# def plot_results(r, theta, phi, n, l, m):
#     prob_density = calculate1D(r, theta, phi, n, l, m)
#     ax[2].plot(r, prob_density)


def update(val):
    ax[2].clear() #FIXME not updating correctly
    print(theta_slider.val,phi_slider.val)
    calculate1D(r_vals, theta_slider.val, phi_slider.val, n, l, m)
    # ax[2].plot([0, 0], [1e-10, 1e28], linewidth=1.5)
    fig.canvas.draw_idle()

ax[0].set_title("Theta", color="0", pad=10)
theta_slider = Slider(
    label="",
    ax=ax[0],
    valmin=0,
    valmax=2*np.pi,
    valinit=init_theta,
    orientation = 'vertical',
    track_color='white',
    initcolor='white')
# TODO add axis marks and ticks
theta_slider.on_changed(update)

ax[1].set_title("Phi", color="0", pad=10)
phi_slider = Slider(
    label="",
    ax=ax[1],
    valmin=0,
    valmax=2*np.pi,
    valinit=init_phi,
    orientation = 'vertical',
    track_color='white',
    initcolor='white')
phi_slider.on_changed(update)

# TODO fix scaling (could be to do with "A" and "mu")
fig.suptitle(f"Hydrogenic orbitals \n (n,l,m) = ({n},{l},{m}) Z = {atomic_Z}")
ax[2].set_xlabel("x / Å")
ax[2].set_ylabel("Probability Density")
plt.show()
