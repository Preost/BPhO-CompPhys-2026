#TASK #6. Electron diffraction. 
'''Create a computer model of the ‘electron wave’ rings on a phosphor screen
with accelerating voltage V as a variable. (1kV to 5kV).
Assume atomic spacings are layer spacings of graphite e.g. 0.123nm or 0.213nm.
Check your model by generating a 1/root(V) vs sin(phi/2) straight line graph,
where ring radius is x=rsin(2phi) and spherical glass diffraction tube radius is r = 65mm.'''

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.colors as mcolors
from matplotlib.widgets import Slider

r=65e-3
ds = [0.123e-9, 0.213e-9]
init_V = 3000
h = 6.63e-34
e = 1.60e-19
me = 9.11e-31


fig = plt.figure(layout='constrained')
ax = fig.subplots(subplot_kw={'projection': 'polar'})

#fig, ax = plt.subplots(subplot_kw={'projection': 'polar'}, layout='constrained')
# sin(phi/2) = nh/(2d √(2meV) < 1
def rings(V):
    l = h*(2*me*e*V)**-.5
    for n in range(1,10): #set a proper case here
        for i,d in enumerate(ds):
            if n*l/(2*d) < 1:
                phi = 2*np.arcsin(n*l/(2*d)) 
                x = r*np.sin(2*phi)
                if x > 0:
                    theta = np.linspace(0, 2*np.pi, 600)
                    # I_n = 1 / (n**1.2)
                    I_n = 1 / (1 + 0.5*(n-1))
                    structure_factor = [1.0, 0.6][i]  # placeholder relative brightness of spacings - idk if we can find actual numbers for this but it'll do for now
                    I = (0.2 + 0.8*I_n)*structure_factor
                    I = 0.2 + 0.8*I_n   # keeps everything visible
                    ax.plot(theta, [1000*x]*len(theta), color=(0.4*I, 1.0*I, 0.3*I, 0.8))  # softer alpha contrast linewidth=2

rings(init_V)

def update(val):
    ax.clear()
    ax.set_facecolor("black")
    ax.set_xticks([])
    ax.set_rticks([20, 40, 60])
    ax.set_yticklabels(["20", "40", "60"], color="1")
    ax.set_rlabel_position(0)
    ax.grid(False)
    rings(val)
    ax.plot([0, 0], [0, 65], color="white", linewidth=1.5)
    fig.canvas.draw_idle()

ax2 = fig.add_axes([0.1, 0.25, 0.0225, 0.63])
ax2.set_title("Acc PD /V", color="0", pad=10)
freq_slider = Slider(
    label="",
    ax=ax2,
    valmin=1000,
    valmax=5000,
    valinit=init_V,
    orientation = 'vertical')

freq_slider.ax.set_yticks([1000, 5000])
freq_slider.ax.set_yticklabels(["1000", "5000"], color="0")
freq_slider.on_changed(update)

ax.set_facecolor("black")
ax.set_xticks([])
ax.set_rticks([20, 40, 60])
ax.set_rlabel_position(0)
ax.set_yticklabels(["20", "40", "60"], color="white",rotation=90)
ax.grid(False)
ax.plot([0, 0], [0, 65], color="white", linewidth=1.5)
plt.show()
