# TASK #8. Quantum cryptography.
'''Create a visual calculator of the classical and quantum mismatch
probabilities for the detection of polarized entangled photons.'''

import math 
import random
import matplotlib.pyplot as plt
import matplotlib.animation as anim
import numpy as np
#import pyvista as pv 

theta = 0
phi = np.pi/4
separation = 20

# def launch(theta, phi):
#     c_mismatch = 1-(np.cos(theta)*np.cos(phi))**2 - (np.sin(theta)*np.sin(phi))**2
#     q_mismatch = np.sin(phi-theta)**2
#     result = random.choices(['match', 'mismatch'], weights=[1-q_mismatch, q_mismatch])[0]
#     return result

fig = plt.figure(layout="constrained") #, figsize = [10,10])
ax = fig.add_subplot(projection='3d')
ax.set_box_aspect([1,1,1])
# ax.set_xlabel('x')
# ax.set_ylabel('y')
# ax.set_zlabel('z')

"""
x1 = [0, 0, 0, 0]
y1 = [0, 1, 2, 3]
z1 = [0, 0, 0, 0]

x2 = [0, 0, 0, 0]
y2 = [0, 0, 0, 0]
z2 = [0, 1, 2, 3]
ax.plot(x1, y1, z1, color = 'blue')
ax.plot(x2, y2, z2, color = 'blue')
"""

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
    ax.plot(x, ye, ze) #, ls = "dashed")
    ax.plot(x, ym, zm) #, ls = "dashed")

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
    ax.plot(x, y1, z1, color = col)
    ax.plot(x, y2, z2, color = col)

setarrows(theta, 0, 'blue')
setarrows(phi, separation, 'red')

wave(theta, separation)

# ax.plot([0,10],[0,0],[0,0])

ax.set_proj_type("ortho")
ax.set_ylim([-10,10])
ax.set_zlim([-10,10])
# ax.view_init(elev = 30, azim = 45, roll = 0)
ax.grid(False)
ax.set_axis_off()
# def func()
plt.show()
