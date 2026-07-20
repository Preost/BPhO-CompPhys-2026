# Random Walk
'''Create a model of a random walk of N stepsof size s. 
Each step is in a random direction, with angle theta from the 
horizontal chosen from a uniform distribution between 0 and 2pi radians.'''
# Bonus: 3d? Done

import sys
import random
import numpy as np
import matplotlib.pyplot as plt

dimensions_2_or_3 = int(sys.argv[1])
number_of_walks = int(sys.argv[2])
Number_of_steps = int(sys.argv[3])
step_length = int(sys.argv[4])

fig = plt.figure(num='Task 1 — Random Walk in 2D or 3D')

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
            theta = random.uniform(0, 2*np.pi)
            phi = random.uniform(0, 2*np.pi)
            step_x = s * np.cos(theta) * np.sin(phi)
            step_y = s * np.sin(theta) * np.cos(phi)
            step_z = s * np.cos(phi)
            history_x.append(step_x + history_x[-1])
            history_y.append(step_y + history_y[-1]) 
            history_z.append(step_z + history_z[-1])
        axes.plot(history_x, history_y, history_z)   
        axes.plot(history_x[-1], history_y[-1], history_z[-1], 'kx')
        axes.plot(0, 0, 0, 'k.')

    else:
        for i in range(0,N):
            theta = random.uniform(0, 2*np.pi)
            step_x = s * np.cos(theta)
            step_y = s * np.sin(theta)
            history_x.append(step_x + history_x[-1])
            history_y.append(step_y + history_y[-1]) 
        axes.plot(history_x, history_y)  
        axes.plot(history_x[-1], history_y[-1], 'kx')
        axes.plot(0, 0, 'k.')

walks(number_of_walks, Number_of_steps, step_length, dimensions_2_or_3)

plt.grid()
plt.show() 
