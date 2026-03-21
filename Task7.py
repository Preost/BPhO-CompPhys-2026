#TASK #7. Particle-in-a-box solution to the Schrödinger Equation.
'''Plot energy vs quantum number, and probability density, abs(phi)^2  vs displacement, x in the box.'''
# EXTENSION: Write up the model, and show that a particle in the box obeys the Uncertainty Principle 
# i.e. ΔxΔp >= 0.5h(bar), where Δp is the momentum uncertainty

import matplotlib.pyplot as plt
import math
import numpy as np 
import matplotlib.ticker as tck

h_bar = 6.582119569e-16 # in eV Hz-1
m = 9.1094e-31
a=0.1316204 #reverse engineered from ppt but seems very large?

fig = plt.figure(figsize=(10,5))
energy = fig.add_subplot(121)

quantum_n = [1, 2, 3, 4]
En_data = []

for n in quantum_n:
    En = ((h_bar**2) * (math.pi)**2 * (n**2))/(2*m*(a**2))
    En_data.append(En)
energy.scatter(quantum_n, En_data, marker = 'x')
p = np.polyfit(quantum_n, En_data, deg=3)
i_data = []
i_fit_data = []
i=0
while i<4.1:
    i_data.append(i)
    point = 0
    for term in range(0, 3):
        point += p[term]*i**(3-term)
    point += p[3]
    i_fit_data.append(point)
    i+=0.1

energy.plot(i_data, i_fit_data, ls = '--')
energy.xaxis.set_major_locator(tck.MultipleLocator())
energy.set_xlabel('Quantum Number')
energy.set_ylabel('Energy (eV)')
energy.set_title(f'Particle in a Box Energy \n m={m}kg a={a}Å') #assuming unit for a is angstroms? (R- makes sense until shown otherwise)
energy.set_xlim(left= 0)
energy.set_ylim(bottom = 0)
energy.grid()

prob = fig.add_subplot(122)

a2 = 0.533
n2 = 1
t=1

for n in [1, 2, 3]:
    x=0
    x_data = []
    p_data = []
    while x<a2:
        x_data.append(x)
        # efactor = (-1j * En_data[n-1] * t)/h_bar # feels weird ot be calling En_data when we're using a different value for a
        efactor = (-1j * ((h_bar**2) * (math.pi)**2 * (n**2))/(2*m*(a2**2))* t)/h_bar # right now I'm confused - I recalculated with the new a2 and it didn't change the graph one bit
        p = (2/a2)**0.5 * np.exp(efactor) *  np.sin((n*np.pi*x)/a2)
        p_data.append((abs(p))**2)
        x+=0.001
    prob.plot(x_data, p_data, label=f'n={n}')    

prob.legend()
prob.grid()
prob.set_xlim(left = 0)
prob.set_ylim(bottom = 0)

plt.show()
