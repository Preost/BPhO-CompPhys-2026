#TASK #7. Particle-in-a-box solution to the Schrödinger Equation.
'''Plot energy vs quantum number, and probability density, abs(phi)^2  vs displacement, x in the box.'''
# EXTENSION: Write up the model, and show that a particle in the box obeys the Uncertainty Principle 
# i.e. ΔxΔp >= 0.5h(bar), where Δp is the momentum uncertainty


import matplotlib.pyplot as plt
import math
import numpy as np 
import matplotlib.ticker as tck

h_bar = 6.582119569e-16
m = 9.1904e-31
a=0.1316204 #reverse engineered from ppt but seems very large?
quantum_n = [0, 1, 2, 3, 4]
En_data = []
fig, ax = plt.subplots()
for n in quantum_n:
    En = ((h_bar**2) * (math.pi)**2 * (n**2))/(2*m*(a**2))
    En_data.append(En)
ax.scatter(quantum_n, En_data, marker = 'x')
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
ax.plot(i_data, i_fit_data, ls = '--')
ax.grid()
ax.xaxis.set_major_locator(tck.MultipleLocator())
ax.set_xlabel('Quantum Number')
ax.set_ylabel('Energy (eV)')
ax.set_title(f'Particle in a Box Energy \n m={m}kg a={a}m') #what units for a? assuming m

plt.show()
