# TASK #9. Compton scattering.
'''Plot the following against photon scattering angle theta:
    fractional wavelength shift delta-lambda/lambda, 
    electron recoil speed v 
    electron recoil angle phi'''

h = 6.63e-34
e = 1.60e-19
me = 9.11e-31
c = 299792458

import numpy as np
import matplotlib.pyplot as plt

# ACTUAL FORMULAE  https://en.wikipedia.org/wiki/Compton_scattering
# TODO: extension - implement binding energy for hydrogen as tax on electron
''' 
GRAPH 1: delta-lambda/lambda = l2 - l1 = h(1-cos(theta))/(me*c)
GRAPH 2: me*ve = h(1/l1 - 1/l2) = h/l*(1 - 1/(1+dl/l))
GRAPH 3: cot(phi) = (1 + (h)/(me*c*l))tan(theta/2)
'''
fig,ax = plt.subplots(layout="constrained")


