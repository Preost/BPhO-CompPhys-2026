# Random Walk
'''Create a model of a random walk of N stepsof size s. 
Each step is in a random direction, with angle theta from the 
horizontal chosen from a uniform distribution between 0 and 2pi radians.'''
# Bonus: 3d? Done

import random
import math
import matplotlib.pyplot as plt

fig = plt.figure()
def walks(num, N, s, dim = 2):
    if dim == 3:
        ax = fig.add_subplot(projection = '3d')
    else:
        ax = fig.add_subplot()
    ax.set_title(label = f'{num} Random Walks ({N} steps of length {s} in {dim}d)')
    for n in range(num):
        random_walk(N,s, dim, ax)

def random_walk(N, s, dim, axes):
    history_x = [0]
    history_y = [0]
    history_z = [0]
    if dim == 3:
        for i in range(0,N):
            theta = random.uniform(0, 6.283185307179586) # 2pi
            phi = random.uniform(0, 6.283185307179586)
            step_x = s * math.cos(theta) * math.sin(phi)
            step_y = s * math.sin(theta) * math.cos(phi)
            step_z = s * math.cos(phi)
            history_x.append(step_x + history_x[-1])
            history_y.append(step_y + history_y[-1]) 
            history_z.append(step_z + history_z[-1])
    else:
        for i in range(0,N):
            theta = random.uniform(0, 6.283185307179586)
            step_x = s * math.cos(theta)
            step_y = s * math.sin(theta)
            history_x.append(step_x + history_x[-1])
            history_y.append(step_y + history_y[-1]) 
    if dim == 3:
        axes.plot(history_x, history_y, history_z)   
        axes.plot(history_x[-1], history_y[-1], history_z[-1], 'kx')
        axes.plot(0, 0, 0, 'k.')
    else:
        axes.plot(history_x, history_y)  
        axes.plot(history_x[-1], history_y[-1], 'kx')
        axes.plot(0, 0, 'k.')

walks(10, 10000, 1, 3)

plt.grid()
plt.show() 
