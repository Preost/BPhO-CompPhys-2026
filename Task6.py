#TASK #6. Electron diffraction. 
'''Create a computer model of the ‘electron wave’ rings on a phosphor screen
with accelerating voltage V as a variable. (1kV to 5kV).
Assume atomic spacings are layer spacings of graphite e.g. 0.123nm or 0.213nm.
Check your model by generating a 1/root(V) vs sin(phi/2) straight line graph,
where ring radius is x=rsin(2phi) and spherical glass diffraction tube radius is r = 65mm.'''

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.widgets import Slider

r=65e-3
ds = [0.123e-9, 0.213e-9]
init_V = 3000 # TODO: range this 1000 to 5000 with slider
h = 6.63e-34
e = 1.60e-19
me = 9.11e-31


# plt.style.use("dark_background")
fig = plt.figure(layout='constrained')
ax = fig.subplots(subplot_kw={'projection': 'polar'})
#fig, ax = plt.subplots(subplot_kw={'projection': 'polar'}, layout='constrained')
# sin(phi/2) = nh/(2d √(2meV) < 1
def rings(V):
    l = h*(2*me*e*V)**-.5
    for n in range(1,10): #set a proper case here
        for d in ds:
            if n*l/(2*d) < 1:
                phi = 2*np.arcsin(n*l/(2*d)) 
                x = r*np.sin(2*phi)
                if x > 0:
                    # print(phi,x)
                    ax.plot(np.arange(0,2*np.pi,0.01),[1000*x for i in range(629)],color="#20EE29")
rings(init_V)
def update(val):
    ax.clear()
    ax.set_rticks([80])  # Fewer radial ticks
    ax.set_xticks([])
# ax.set_yticks([])
    ax.grid(True,color="red")
    rings(val)
    fig.canvas.draw_idle()

ax2 = fig.add_axes([0.1, 0.25, 0.0225, 0.63])
freq_slider = Slider(         # TODO: implement slider!
     label='Accelerating Voltage /V',
     ax=ax2,
     valmin=1000,
     valmax=5000,
     valinit=init_V,
     orientation = 'vertical')
freq_slider.on_changed(update)

ax.set_rticks([80])  # Fewer radial ticks
ax.set_xticks([])
# ax.set_yticks([])
ax.grid(True,color="red")
plt.show()
