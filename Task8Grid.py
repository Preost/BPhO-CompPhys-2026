
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import numpy as np
import random
from matplotlib.gridspec import GridSpec

init_theta = np.pi/6
init_phi = -1*np.pi/6
separation = 20 

# fig,ax = plt.subplots(nrows = 1, ncols = 2, figsize=(12,6),layout="constrained") #, figsize = [10,10])
# fig,ax = plt.subplot_mosaic([['']])
fig = plt.figure(figsize=(12,6)) #layout constrained?
gs = GridSpec(2,4, figure = fig, width_ratios=[0.5,0.5,3,3])
"""
ax[0].set_axis_off()
ax[1].set_axis_off()

fig.delaxes(ax[0])
ax[0] = fig.add_subplot(1,2,1,projection='3d')
# ax[0].set_proj_type("ortho")
ax[0].set_ylim([-10,10])
ax[0].set_zlim([-10,10])
ax[0].set_axis_off()
ax[0].set_box_aspect([1,1,1])
"""
ax0 = fig.add_subplot(gs[:,0])#theta slider
ax0.set_axis_off()
ax1 = fig.add_subplot(gs[:,1])#phi slider
ax1.set_axis_off()
ax2 = fig.add_subplot(gs[:,2], projection = '3d')#3D
ax2.set_axis_off()
ax2.set_proj_type("ortho")
ax2.set_ylim([-10,10])
ax2.set_zlim([-10,10])
ax2.set_box_aspect([1,1,1])
ax3 = fig.add_subplot(gs[0,3])#table
ax4 = fig.add_subplot(gs[1,3])#barchart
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
    ax2.plot(x, ye, ze)
    ax2.plot(x, ym, zm)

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
    ax2.plot(x, y1, z1, color = colour)
    ax2.plot(x, y2, z2, color = colour)

def inittable(theta, phi): # TODO make table a bit prettier
    c_mismatch = 1-(np.cos(theta)*np.cos(phi))**2 - (np.sin(theta)*np.sin(phi))**2
    q_mismatch = np.sin(phi-theta)**2
    info = []
    info.append(["Theta / rads",np.round(theta,3)])
    info.append(["Phi / rads",np.round(phi,3)])
    info.append(["C Mismatch Probability", np.round(c_mismatch,3)])
    info.append(["QM Mismatch Probability", np.round(q_mismatch,3)])
    ax3.set_axis_off()
    table = ax3.table(cellText = info, colLabels = ["Variable","Value"], loc="center")
    return [c_mismatch, q_mismatch]

def update(val):
    ax2.clear()
    ax3.clear()
    ax4.clear()
    setarrows(theta_slider.val, 0, 'blue')
    setarrows(phi_slider.val, separation, 'red')
    wave(theta_slider.val, separation)
    mms = inittable(theta_slider.val,phi_slider.val)
    barchart = ax4.bar(['Classical','Quantum'], [mms[0], mms[1]])
    ax4.set_ylim(0,1)
    ax4.bar_label(barchart, [np.round(mms[0],3), np.round(mms[1],3)], label_type='center')
    ax4.set_title(f'Mismatch Probabilities for θ={np.round(theta_slider.val,3)}, φ={np.round(phi_slider.val,3)}')
    ax2.set_ylim([-10,10])
    ax2.set_zlim([-10,10])
    ax2.set_axis_off()
    ax2.set_box_aspect([1,1,1])
    fig.canvas.draw_idle()

# ax_theta = fig.add_axes([0.02, 0.15, 0.02, 0.70])
theta_slider = Slider(
    label="θ",
    ax=ax0,
    valmin=-np.pi,
    valmax=np.pi,
    valinit=init_theta,
    orientation = 'vertical',
    initcolor='white')
theta_slider.on_changed(update)

# ax_phi = fig.add_axes([0.06, 0.15, 0.02, 0.70])
# phi_label = plt.text(s = 'phi', color='red')
phi_slider = Slider(
    label= "φ",
    ax=ax1,
    valmin=-np.pi,
    valmax=np.pi,
    valinit=init_phi,
    orientation = 'vertical',
    initcolor='white')
for text in ax0.texts:
    text.set_color('blue')
for text in ax1.texts:
    text.set_color('red')
phi_slider.on_changed(update)
init_c =1-(np.cos(init_theta)*np.cos(init_phi))**2 - (np.sin(init_theta)*np.sin(init_phi))**2
init_qm = np.sin(init_phi-init_theta)**2
barchart = ax4.bar(['Classical','Quantum'], [init_c, init_qm])
ax4.set_ylim(0,1)
ax4.bar_label(barchart, [np.round(init_c,3), np.round(init_qm,3)], label_type='center')
ax4.set_title(f'Mismatch Probabilities for θ={np.round(init_theta,3)}, φ={np.round(init_phi,3)}')
setarrows(init_theta, 0, 'blue')
setarrows(init_phi, separation, 'red')
wave(init_theta, separation)
inittable(init_theta,init_phi)

fig.suptitle("Comparing QM and Classical mismatch Probabilities for Photons")
plt.show()
