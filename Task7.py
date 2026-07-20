#TASK #7. Particle-in-a-box solution to the Schrödinger Equation.
'''Plot energy vs quantum number, and probability density, abs(phi)^2  vs displacement, x in the box.'''
# EXTENSION: Write up the model, and show that a particle in the box obeys the Uncertainty Principle 
# i.e. ΔxΔp >= 0.5h(bar), where Δp is the momentum uncertainty

import matplotlib.pyplot as plt
import math
import numpy as np 

h_bar = 6.582119569e-16 # in eV Hz-1
m = 9.1094e-31
h_bar_J = 1.054571817e-34 # in Js-1
alpha = 0.007297352564311 #Fine-structure constant
c = 299792468
a0 = 1e10 * h_bar_J/(m*c*alpha)
e = 1.60217663e-19
#NOTE a0 gives correct value for prob density plot but not for energy plot (a is used for that- where did we get that?)?
#NOTE French uses hbar in Js in his code
# a0m = h_bar_J/(m*c*alpha)
fig, ax = plt.subplots(1,2,figsize=(10,5), num="Task 7 — Particle-in-a-box Solution to the Schrödinger Equation")

quantum_n = [1, 2, 3]
En_data = []
for n in quantum_n:
    En = ((h_bar_J**2) * (np.pi)**2 * (n**2))/(2*m*((1e-10*a0)**2))
    En_data.append(En/e)
ax[0].scatter(quantum_n, En_data, marker = 'x')
p = np.polyfit(quantum_n + [0], En_data + [0], deg=3)

i_data = []
i_fit_data = []
i=0
while i<3.1:
    i_data.append(i)
    point = 0
    for term in range(0, 3):
        point += p[term]*i**(3-term)
    point += p[3]
    i_fit_data.append(point)
    i+=0.1
ax[0].plot(i_data, i_fit_data, ls = '--')

ax[0].set_xticks([0,1,2,3])
ax[0].set_xlabel('Quantum Number')
ax[0].set_ylabel('Energy / eV')
ax[0].set_xlim(left= 0)
ax[0].set_ylim(bottom = 0)
ax[0].grid()

a2 = 0.533
n2 = 1
t=1

for n in quantum_n:
    x_data = []
    p_data = []
    x=0
    while x<a0:
        x_data.append(x)
        # efactor = (-1j * En_data[n-1] * t)/h_bar # NOTE feels weird ot be calling En_data when we're using a different value for a
        efactor = (-1j * (h_bar**2 * np.pi**2 * n**2)/(2*m*(a0**2))* t)/h_bar # NOTE right now I'm confused - I recalculated with the new a2 and it didn't change the graph one bit
        p = (2/a0)**0.5 * np.exp(efactor) *  np.sin((n*np.pi*x)/a0)
        p_data.append((abs(p))**2)
        x+=0.001
    ax[1].plot(x_data, p_data, label=f'n={n}')    

ax[1].legend()
ax[1].grid()
ax[1].set_xlim(left = 0)
ax[1].set_ylim(bottom = 0)
ax[1].set_xlabel('x / Å')
ax[1].set_ylabel('Probability Density / Å⁻¹')

fig.suptitle(f'Particle in a Box \n m={m}kg a₀={np.round(a0,4)}Å') 
plt.show()
