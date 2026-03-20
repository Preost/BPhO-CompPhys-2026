#TASK #7. Particle-in-a-box solution to the Schrödinger Equation.
'''Plot energy vs quantum number, and probability density, abs(phi)^2  vs displacement, x in the box.'''
# EXTENSION: Write up the model, and show that a particle in the box obeys the Uncertainty Principle 
# i.e. ΔxΔp >= 0.5h(bar), where Δp is the momentum uncertainty


import matplotlib.pyplot as plt
import math
import numpy as np

h_bar = 6.582119569e-16
m = 9.1904e-31
a = 1 #?
quantum_n = [0, 1, 2, 3, 4]
En_data = []
fig, ax = plt.subplots()
for n in quantum_n:
    En = ((h_bar**2) * (math.pi)**2 * (n**2))/(2*m*(a**2))
    En_data.append(En)
ax.plot(quantum_n, En_data)
fit_line = np.polyfit(quantum_n, En_data, deg=3)
i_data = []
i_fit_data = []
i=0
#This doesn't work but I know how to fix it
while i<5:
    i_data.append(i)
    i_fit = 0
    for p in range(0, len(fit_line)):
        i_fit += (i**p)*fit_line[p]
    i_fit_data.append(i_fit)
    i+=0.1
ax.plot(i_data, i_fit_data)

print(fit_line)
plt.show()
