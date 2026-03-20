#TASK #6. Electron diffraction. 
'''Create a computer model of the ‘electron wave’ rings on a phosphor screen
with accelerating voltage V as a variable. (1kV to 5kV).
Assume atomic spacings are layer spacings of graphite e.g. 0.123nm or 0.213nm.
Check your model by generating a 1/root(V) vs sin(phi/2) straight line graph,
where ring radius is x=rsin(2phi) and spherical glass diffraction tube radius is r = 65mm.'''

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

r=65e-3
d = 0.123e-9
V = 1000 # TODO: range this to 5000 with slider
h = 6.63e-34
e = 1.60e-19
me = 9.11e-31

fig, ax = plt.subplots()
# sin(phi/2) = nh/(2d √(2meV) < 1

l = h*(2*me*e*V)**-.5
for n in range(1,7):# TODO: set a proper case here
    phi = 2*np.arcsin(n*l/(2*d)) 
    x = r*np.sin(2*phi)
    print(phi,x)
    ax.add_artist(patches.Circle((0,0),x,fill=False))

ax.set_aspect(1)
ax.set_xlim(-0.2,0.2)
ax.set_ylim(-0.2,0.2)
plt.show()
