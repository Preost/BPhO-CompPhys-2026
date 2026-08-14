# Commonly used constants and other eclectica used across our tasks.
# All placed here for consistency

import numpy as np
from matplotlib.pyplot import cm

A = 1                       #Hydrogen mass number (protium)
u = 1.66054e-27
M = A * u
R = 8.314
alpha = 0.007297352564311   #Fine-structure constant
atomic_Z = 1
c = 2.99792458e8            #Speed of Light
e = 1.602176620898e-19      #Elementary Charge
e0 = 8.85418782e-12         #Permittivity of Free Space
h = 6.62607015e-34          #Planck Constant
h_ = h/(2*np.pi)               #Reduced Planck Constant (Js-1)
kB = 1.380649e-23           #Boltzmann's
me = 9.1093837e-31          #Electron mass
mu = (me*M)/(me+M)          #
mu = me                     # Approximation
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)


orbitals = {0 : 'S', 
            1 : 'P', 
            2 : 'D', 
            3 : 'F', 
            4 : 'G', 
            5 : 'H', 
            6 : 'I', 
            7 : 'J', 
            8 : 'K', 
            9 : 'L', 
           10 : "M",
           11 : "N",
           12 : "O",
           13 : "Q",
           14 : "R",
           15 : "T",
           16 : "U",
           17 : "V",
           18 : "W",
           19 : "X",
           20 : "Y",
           21 : "Z"}

spectrum = cm.turbo(np.linspace(1, 0, 100))[None] 
# slightly hacky spectrum instead of using png.
# NOTE: needs the None to add a dimension to the array
