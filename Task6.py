#TASK #6. Electron diffraction. 
'''Create a computer model of the ‘electron wave’ rings on a phosphor screen
with accelerating voltage V as a variable. (1kV to 5kV).
Assume atomic spacings are layer spacings of graphite e.g. 0.123nm or 0.213nm.
Check your model by generating a 1/root(V) vs sin(phi/2) straight line graph,
where ring radius is x=rsin(2phi) and spherical glass diffraction tube radius is r = 65mm.'''

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import warnings
warnings.filterwarnings("ignore", category=UserWarning)

ds = [0.123e-9, 0.213e-9]
e = 1.60217663e-19
h = 6.62607015e-34
init_V = 3000
me = 9.1093837e-31
r=65e-3

# fig,ax = plt.subplots(subplot_kw={"projection": "polar"}, figsize=(12,6), layout="constrained")
fig = plt.figure(num="Task 6 — Electron Diffraction", figsize=(12,6), layout="constrained")
fig.suptitle("Electron Diffraction Model")
ax = fig.add_axes([0.1, 0.1, 0.6, 0.75], projection='polar')
# print(ax)
# fig2, axG = plt.subplots(layout="constrained")

# axG.plot(Phis, Vs)
# axG.set_xlabel('sin(phi/2)')
# axG.set_ylabel('1/root(V)')

def rings(V):
    l = h*(2*me*e*V)**-.5
    for n in range(1,10): #set a proper case here
        for i,d in enumerate(ds):
            if n*l/(2*d) < 1: # sin(phi/2) = nh/(2d √(2meV) < 1
                phi = 2*np.arcsin(n*l/(2*d)) 
                x = r*np.sin(2*phi)
                if x > 0:
                    theta = np.linspace(0, 2*np.pi, 600)
                    # I_n = 1 / (n**1.2)
                    I_n = 1 / (1 + 0.5*(n-1))
                    # structure_factor = [1.0, 0.6][i]  # placeholder relative brightness of spacings - idk if we can find actual numbers for this but it'll do for now
                    # I = (0.2 + 0.8*I_n)*structure_factor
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
    ax3.clear()
    l = h*(2*me*e*val)**-.5
    n=1
    val_phi_d1 = 2*np.arcsin(n*l/(2*ds[0]))#d1 = 0.123e-9
    val_phi_d2 = 2*np.arcsin(n*l/(2*ds[1]))
    ax3.plot(Pd1, Vs, color='black', label=f'{np.round(ds[0]*1e9, 3)}', zorder=0)
    ax3.plot(Pd2, Vs, color='grey', label=f'{np.round(ds[1]*1e9, 3)}', zorder=0)
    leg = ax3.legend(fancybox= True, title="Diffraction Size (nm)")
    ax3.scatter([np.sin(val_phi_d1/2), np.sin(val_phi_d2/2)],[1/(val**0.5),1/(val**0.5)], color="green", zorder=1)
    ax3.set_xlabel('sin(φ/2)')
    ax3.set_ylabel('1/√V')
    fig.canvas.draw_idle()

ax2 = fig.add_axes([0.1, 0.1, 0.0225, 0.75])
ax2.set_title("Acc PD /V", color="0", pad=10)
freq_slider = Slider(
    label="",
    ax=ax2,
    valmin=1000,
    valmax=5000,
    valinit=init_V,
    orientation = 'vertical',
    track_color='black',
    initcolor='white')

freq_slider.ax.set_yticks([1000, 5000])
freq_slider.ax.set_yticklabels(["1000", "5000"], color="0")
freq_slider.poly.set_color((0.3, 0.73, 0.22, 0.8))
freq_slider.on_changed(update)

ax3 = fig.add_axes([0.7, 0.1, 0.25, 0.75])

Vs = []
Pd1= []
Pd2= []

for V in range(1000, 5000, 100):
    Vs.append(1/(V**0.5)) 
    l = h*(2*me*e*V)**-.5
    # if n*l/(2*d) < 1: #KEEPING n =1 # sin(phi/2) = nh/(2d √(2meV) < 1
    n=1
    phi = 2*np.arcsin(n*l/(2*ds[0]))
    Pd1.append(np.sin(phi/2))
    phi = 2*np.arcsin(n*l/(2*ds[1]))
    Pd2.append(np.sin(phi/2))
l = h*(2*me*e*init_V)**-.5
# if n*l/(2*d) < 1: #KEEPING n =1 # sin(phi/2) = nh/(2d √(2meV) < 1
n=1
init_phi_1 = 2*np.arcsin(n*l/(2*ds[0]))
init_phi_2 = 2*np.arcsin(n*l/(2*ds[1]))
ax3.plot(Pd1, Vs, color='black', label=f'{np.round(ds[0]*1e9, 3)}', zorder=0)
ax3.plot(Pd2, Vs, color='grey', label=f'{np.round(ds[1]*1e9, 3)}', zorder=0)
leg = ax3.legend(fancybox= True, title="Diffraction Size (nm)")
ax3.scatter([np.sin(init_phi_1/2), np.sin(init_phi_2/2)],[1/(init_V**0.5),1/(init_V**0.5)], color='green', zorder=1)
ax3.set_xlabel('sin(φ/2)')
ax3.set_ylabel('1/√V')

ax.set_facecolor("black")
ax.set_xticks([])
ax.set_rticks([20, 40, 60])
ax.set_rlabel_position(0)
ax.set_yticklabels(["20", "40", "60"], color="white",rotation=90)
ax.grid(False)
ax.plot([0, 0], [0, 65], color="white", linewidth=1.5)
plt.show()
