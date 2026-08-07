#TASK #7. Particle-in-a-box solution to the Schrödinger Equation.
'''Plot energy vs quantum number, and probability density, abs(phi)^2  vs displacement, x in the box.'''
# EXTENSION: Write up the model, and show that a particle in the box obeys the Uncertainty Principle 
# i.e. ΔxΔp >= 0.5h(bar), where Δp is the momentum uncertainty

import matplotlib.pyplot as plt
import numpy as np 
from constants import a0, c, e, me, h_

a0 *= 1e10 #angstroms
h_eV = h_/e #in eV rather than J
alpha = 0.007297352564311 #Fine-structure constant
#TODO a0 gives correct value for prob density plot but not for energy plot (a is used for that- where did we get that?)?
#NOTE French uses h_ in Js in his code
# a0m = h_/(m*c*alpha)
fig, ax = plt.subplots(1,2,figsize=(10,5), num="Task 7 — Particle-in-a-box Solution to the Schrödinger Equation")
fig.suptitle(f'Particle in a Box \n m={me}kg a₀={np.round(a0,4)}Å') 

quantum_n = np.array([1, 2, 3])
En_data = ((h_**2) * (np.pi)**2 * (quantum_n**2))/(2*me*((1e-10*a0)**2)) / e
ax[0].scatter(quantum_n, En_data, marker = 'x')

n_range = np.linspace(0,np.max(quantum_n),200)
En = ((h_**2) * (np.pi)**2 * (n_range**2))/(2*me*((1e-10*a0)**2)) / e
ax[0].plot(n_range, En, ls = '-.')

ax[0].set_xticks([0, *quantum_n])
ax[0].set_xlabel('Quantum Number')
ax[0].set_ylabel('Energy / eV')
ax[0].set_xlim(left= 0)
ax[0].set_ylim(bottom = 0)
ax[0].grid()

# Probability Density ----------------------------

# a2 = 0.533
# n2 = 1
t=1 #NOTE what does this even change?

for n in quantum_n: #TODO check this stuff
    # efactor = (-1j * En_data[n-1] * t)/h_eV # NOTE feels weird ot be calling En_data when we're using a different value for a
    efactor = (-1j * (h_eV**2 * np.pi**2 * n**2)/(2*me*(a0**2))* t)/h_eV # NOTE right now I'm confused - I recalculated with the new a2 and it didn't change the graph one bit
    x = np.linspace(0,a0,200)
    prob = np.abs((2/a0)**0.5 * np.exp(efactor) *  np.sin((n*np.pi*x)/a0))**2
    ax[1].plot(x, prob, label=f'n={n}')    

ax[1].legend(loc="center right")
ax[1].grid()
ax[1].set_xlim([0,a0])
ax[1].set_ylim(bottom = 0)
ax[1].set_xlabel('x / Å')
ax[1].set_ylabel('Probability Density / Å⁻¹')

plt.show()
