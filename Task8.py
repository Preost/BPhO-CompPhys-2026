# TASK #8. Quantum cryptography.
'''Create a visual calculator of the classical and quantum mismatch
probabilities for the detection of polarized entangled photons.'''
# EXTENSION: animate photons or build into something a bit more thoroughly

import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import numpy as np

init_theta = np.pi/6
init_phi = -1*np.pi/6
separation = 20 

fig,ax = plt.subplots(1, 2, figsize=(12,6),layout="constrained", num='Task 8 — Visualising Quantum Mismatches')
fig.suptitle("Comparing QM and Classical Mismatch Probabilities for Photons")

ax[0].set_axis_off()
ax[0] = fig.add_subplot(1,2,1,projection='3d')
ax[0].set_proj_type("ortho")
ax[0].set_ylim([-10,10])
ax[0].set_zlim([-10,10])
ax[0].set_axis_off()
ax[0].set_box_aspect([1,1,1])

def wave(angle, depth):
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
    ax[0].plot(x, ye, ze)
    ax[0].plot(x, ym, zm)

def setarrows(angle, depth, colour):
    x = []
    y1, z1 = [],[]
    y2, z2 = [],[]
    for i in [0,10]:
        x.append(depth)
        y1.append(i*np.sin(angle))
        z1.append(i*np.cos(angle))
        y2.append(i*np.cos(angle))
        z2.append(i*np.sin(-1*angle))
    ax[0].plot(x, y1, z1, color = colour)
    ax[0].plot(x, y2, z2, color = colour)

def probs(theta, phi):
    relangle = abs(phi - theta) %  np.pi
    relangle = abs(min(relangle, np.pi - relangle))
    # c_mismatch = 1-(np.cos(theta)*np.cos(phi))**2 - (np.sin(theta)*np.sin(phi))**2 #NOTE this is for incoherent waves, not polarised.
    c_mismatch = 2/np.pi * relangle
    q_mismatch = np.sin(relangle)**2
    return c_mismatch, q_mismatch

# Interactivity and Sliders ----------------------

def update(val):
    ax[0].clear()
    ax[1].clear()
    setarrows(theta_slider.val, 0, 'blue')
    setarrows(phi_slider.val, separation, 'red')
    wave(theta_slider.val, separation)
    mms = probs(theta_slider.val,phi_slider.val)
    barchart = ax[1].bar(['Classical','Quantum'], mms)
    ax[1].set_ylim(0,1)
    ax[1].bar_label(barchart, np.round(mms,3), label_type='center')
    ax[1].set_title(f'Mismatch Probabilities for θ={np.round(theta_slider.val,3)}, φ={np.round(phi_slider.val,3)}')
    ax[0].set_ylim([-10,10])
    ax[0].set_zlim([-10,10])
    ax[0].set_axis_off()
    ax[0].set_box_aspect([1,1,1])
    fig.canvas.draw_idle()

ax_theta = fig.add_axes([0.02, 0.15, 0.02, 0.70])
ax_theta.add_artist(ax_theta.yaxis)
ax_theta.set_yticks([-np.pi, 0, np.pi], labels = ['-π', '0', 'π'])
ax_theta.tick_params(labelsize=8, labelcolor='blue', right=False, left=False, labelright=True, labelleft=False, direction='in')
ax_theta.tick_params(axis='y', pad=-2)
theta_slider = Slider(
    label="θ",
    ax=ax_theta,
    valmin=-np.pi,
    valmax=np.pi,
    valinit=init_theta,
    orientation = 'vertical',
    initcolor='white')
theta_slider.on_changed(update)

ax_phi = fig.add_axes([0.06, 0.15, 0.02, 0.70])
ax_phi.add_artist(ax_phi.yaxis)
ax_phi.set_yticks([-np.pi, 0, np.pi], labels = ['-π', '0', 'π'])
ax_phi.tick_params(labelsize=8, labelcolor='red', right=False, left=False, labelright=True, labelleft=False, direction='in')
ax_phi.tick_params(axis='y', pad=-2)
phi_slider = Slider(
    label="φ",
ax=ax_phi,
    valmin=-np.pi,
    valmax=np.pi,
    valinit=init_phi,
    orientation = 'vertical',
    initcolor='white')

for text in ax_theta.texts:
    text.set_color('blue')
for text in ax_phi.texts:
    text.set_color('red')
phi_slider.on_changed(update)

setarrows(init_theta, 0, 'blue')
setarrows(init_phi, separation, 'red')
wave(init_theta, separation)
mms = probs(init_theta,init_phi)
barchart = ax[1].bar(['Classical','Quantum'], mms)

ax[1].set_ylim(0,1)
ax[1].bar_label(barchart, np.round(mms,3), label_type='center')
ax[1].set_title(f'Mismatch Probabilities for θ={np.round(theta_slider.val,3)}, φ={np.round(phi_slider.val,3)}')

plt.show()
