# TASK #8. Quantum cryptography.
'''Create a visual calculator of the classical and quantum mismatch
probabilities for the detection of polarized entangled photons.'''

import random
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Slider

init_theta = np.pi/6
init_phi = -1*np.pi/6
separation = 20 

fig,ax = plt.subplots(nrows = 1, ncols = 4, figsize=(12,6)) #,layout="constrained") #, figsize = [10,10])

# ax[0] is slider
# ax[1] is slider
# ax[2] is 3d visualisation
# ax[3] is table

ax[0].set_axis_off()
ax[1].set_axis_off()
ax[2].set_axis_off()
ax[3].set_axis_off()

fig.delaxes(ax[2])
ax[2] = fig.add_subplot(projection='3d') #FIXME: 3d projection overlaps with phi slider
# ax[2].set_proj_type("ortho")
ax[2].set_ylim([-10,10])
ax[2].set_zlim([-10,10])
ax[2].set_axis_off()
ax[2].set_box_aspect([1,1,1])

def wave(angle, depth): #TODO anim photons
    x = []
    ye,ze = [],[]
    ym,zm = [],[]
    wavs = 12
    res = 20
    for i in range(0,wavs*res + 1):
        x.append(i*depth/(wavs*res))
        ye.append(np.sin(angle)*np.sin(i*2*np.pi/res))
        ze.append(np.cos(angle)*np.sin(i*2*np.pi/res))
        ym.append(np.cos(angle)*np.sin(i*2*np.pi/res + np.pi/4))
        zm.append(-1*np.sin(angle)*np.sin(i*2*np.pi/res + np.pi/4))
    ax[2].plot(x, ye, ze)
    ax[2].plot(x, ym, zm)

def setarrows(angle, depth, colour):
    x = []
    y1, z1 = [],[]
    y2, z2 = [],[]
    for i in range(0, 10):
        x.append(depth)
        y1.append(i*np.sin(angle))
        z1.append(i*np.cos(angle))
        y2.append(i*np.cos(angle))
        z2.append(i*np.sin(-1*angle))
    ax[2].plot(x, y1, z1, color = colour)
    ax[2].plot(x, y2, z2, color = colour)

def inittable(theta, phi):
    c_mismatch = 1-(np.cos(theta)*np.cos(phi))**2 - (np.sin(theta)*np.sin(phi))**2
    q_mismatch = np.sin(phi-theta)**2
    info = []
    info.append(["Theta / rads",np.round(theta,3)])
    info.append(["Phi / rads",np.round(phi,3)])
    info.append(["C MM Prob", np.round(c_mismatch,3)])
    info.append(["QM MM Prob", np.round(q_mismatch,3)])
    ax[3].axis("off") #TODO Nicer names for mismatch probs
    table = ax[3].table(cellText = info, colLabels = ["Variable","Value"], loc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(10)

def update(val):
    ax[2].clear()
    ax[3].clear()
    setarrows(theta_slider.val, 0, 'blue')
    setarrows(phi_slider.val, separation, 'red')
    wave(theta_slider.val, separation)
    inittable(theta_slider.val,phi_slider.val)
    ax[2].set_ylim([-10,10])
    ax[2].set_zlim([-10,10])
    ax[2].set_axis_off()
    ax[2].set_box_aspect([1,1,1])
    fig.canvas.draw_idle()

ax[0].set_title("Theta", color="0", pad=10)
theta_slider = Slider(
    label="",
    ax=ax[0],
    valmin=-np.pi,
    valmax=np.pi,
    valinit=init_theta,
    orientation = 'vertical',
    initcolor='white')
theta_slider.on_changed(update)

ax[1].set_title("Phi", color="0", pad=10)
phi_slider = Slider(
    label="",
    ax=ax[1],
    valmin=-np.pi,
    valmax=np.pi,
    valinit=init_phi,
    orientation = 'vertical',
    initcolor='white')
phi_slider.on_changed(update)

setarrows(init_theta, 0, 'blue')
setarrows(init_phi, separation, 'red')
wave(init_theta, separation)
inittable(init_theta,init_phi)

fig.suptitle("Comparing QM and Classical mismatch Probabilities for Photons \n Emitted at Theta and received at Phi")
plt.tight_layout()
plt.show()
