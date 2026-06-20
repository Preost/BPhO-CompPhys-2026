# TASK #8. Quantum cryptography.
'''Create a visual calculator of the classical and quantum mismatch
probabilities for the detection of polarized entangled photons.'''

import math 
import random
import matplotlib.pyplot as plt
import matplotlib.animation as anim
import numpy as np
#import pyvista as pv 

theta = -math.pi/6
phi = math.pi/6


def launch(theta, phi):
    c_mismatch = 1-(math.cos(theta)*math.cos(phi))**2 - (math.sin(theta)*math.sin(phi))**2
    q_mismatch = math.sin(phi-theta)**2
    result = random.choices(['match', 'mismatch'], weights=[1-q_mismatch, q_mismatch])[0]
    return result
"""
match = 0
mismatch  = 0
for x in range(0,10):
    result = launch(theta, phi)
    if result == 'match':
        match +=1
    else:
        mismatch +=1
"""
fig = plt.figure(layout="constrained") #, figsize = [10,10])
ax = fig.add_subplot(projection='3d')
ax.set_xlabel('x')
ax.set_ylabel('y')
ax.set_zlabel('z')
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
def line():
    x =[]
    y= []
    z= []
    for i in range(0,11):
        x.append(i)
        y.append(0)
        z.append(0)
    ax.plot(x, y, z, ls = "dashed")
def setarrows(angle, depth, colour):
    x1 = []
    y1 = []
    z1 = []
    x2 = []
    y2 = []
    z2 = []
    for i in range(0, 10):
        x1.append(depth)
        y1.append(i*math.cos(angle))
        z1.append(i*math.sin(angle))
        x2.append(depth)
        y2.append(-1*i*math.cos(math.pi/2 - angle))
        z2.append(i*math.sin(math.pi/2 - angle))
    line1 = ax.plot(x1, y1, z1, color = colour)
    #line1.ax.annotate((x1[-1], y1[-1], z1[-1]),arrowprops=dict(arrowstyle="->", color=color))
    ax.plot(x2, y2, z2, color = colour)
setarrows(math.pi/6, 0, 'blue')
setarrows(math.pi/-6, 10, 'red')
line()
# ax.plot([0,10],[0,0],[0,0])

ax.set_proj_type("ortho")
# ax.set_ylim([-10,10])
# ax.set_zlim([-10,10])
ax.view_init(elev = 30, azim = 45, roll = 0)
ax.grid(False)
ax.set_axis_off()
def func()
plt.show()
