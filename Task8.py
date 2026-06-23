# TASK #8. Quantum cryptography.
'''Create a visual calculator of the classical and quantum mismatch
probabilities for the detection of polarized entangled photons.'''

import math 
import random
import matplotlib.pyplot as plt
import numpy as np
#import pyvista as pv 

theta = np.pi/6
phi = -1*np.pi/6
separation = 20 

# def launch(theta, phi):
#     c_mismatch = 1-(np.cos(theta)*np.cos(phi))**2 - (np.sin(theta)*np.sin(phi))**2
#     q_mismatch = np.sin(phi-theta)**2
#     result = random.choices(['match', 'mismatch'], weights=[1-q_mismatch, q_mismatch])[0]
#     return result

fig,ax = plt.subplots(nrows = 1, ncols = 4, figsize=(12,6)) #,layout="constrained") #, figsize = [10,10])
# ax[0] is slider
# ax[1] is slider
ax[2].set_axis_off()
ax[2] = fig.add_subplot(projection='3d')
ax[2].set_proj_type("ortho")
ax[2].set_ylim([-10,10])
ax[2].set_zlim([-10,10])
# ax.view_init(elev = 30, azim = 45, roll = 0)
ax[2].grid(False)
ax[2].axis("off")
ax[2].set_box_aspect([1,1,1])
# ax[3] is table
# print(ax[3])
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
    ax[2].plot(x, ye, ze) #, ls = "dashed")
    ax[2].plot(x, ym, zm) #, ls = "dashed")

def setarrows(angle, depth, col):
    x = []
    y1, z1 = [],[]
    y2, z2 = [],[]
    for i in range(0, 10):
        x.append(depth)
        y1.append(i*np.sin(angle))
        z1.append(i*np.cos(angle))
        y2.append(i*np.cos(angle))
        z2.append(i*np.sin(-1*angle))
    ax[2].plot(x, y1, z1, color = col)
    ax[2].plot(x, y2, z2, color = col)

def inittable(theta, phi):
    c_mismatch = 1-(np.cos(theta)*np.cos(phi))**2 - (np.sin(theta)*np.sin(phi))**2
    q_mismatch = np.sin(phi-theta)**2
    info = []
    info.append(["Theta / rads",np.round(theta,3)])
    info.append(["Phi / rads",np.round(phi,3)])
    info.append(["C MM Prob", np.round(c_mismatch,3)])
    info.append(["QM MM Prob", np.round(q_mismatch,3)])
    ax[3].axis("off") #TODO Nice names for mismatch probs
    table = ax[3].table(cellText = info, colLabels = ["Variable","Value"], loc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(10)

setarrows(theta, 0, 'blue')
setarrows(phi, separation, 'red')

wave(theta, separation)
inittable(theta,phi)

ax[0].set_axis_off()
ax[1].set_axis_off()
ax[3].set_axis_off()

plt.show()
