# Random Walk
'''Create a model of a random walk of N stepsof size s. 
Each step is in a random direction, with angle theta from the 
horizontal chosen from a uniform distribution between 0 and 2pi radians.'''

import sys
import random
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider

# Input Argument Handling ------------------------

# NOTE if arguments are given (e.g python Task1.py 3 5 10000) then they will override the default values given here
dim = int(sys.argv[1]) if len(sys.argv) > 1 else 3    # dimensions (2 or 3)
walkers = int(sys.argv[2]) if len(sys.argv) > 2 else 10   # number of walks
steps = int(sys.argv[3]) if len(sys.argv) > 3 else 1000 # Number of steps
length = 1 #can change this to random values

if len(sys.argv) < 4:
    print(f"Less than 3 arguments found - using defaults ({walkers} walkers taking {steps} steps of length {length} in {dim}d). Try 'py Task1.py 3 1 100' for example to change this from within the terminal.")
fig = plt.figure(num='Task 1 — Random Walk in 2D or 3D')
fig.suptitle(f'Random Walks: {walkers} Walkers taking {steps} steps in {dim}D space')
if dim == 3:
    ax = fig.add_subplot(projection = '3d')
elif dim == 2:
        ax = fig.add_subplot()

# Walking ----------------------------------------

def walks():
    history = np.empty((walkers,steps+1,dim))
    for w in range(walkers):
        history[w][0] = [0 for d in range(dim)]
        for n in range(1,steps+1):
            next_step = np.random.rand(dim) * 2 - np.ones(dim)
            next_step /= np.sqrt(np.dot(next_step,next_step))
            next_step *= length
            history[w][n] = history[w][n-1] + next_step
    return history

history = walks()

def plot_walks():
    if dim == 3:
        for w in range(walkers):
            ax.plot(history[w,:,0],history[w,:,1],history[w,:,2])
            ax.plot(history[w,-1,0],history[w,-1,1],history[w,-1,2], "kx")
            ax.plot(0, 0, 0, 'k.')
    elif dim == 2:
        for w in range(walkers):
            ax.plot(history[w,:,0],history[w,:,1])
            ax.plot(history[w,-1,0],history[w,-1,1],"kx")
            ax.plot(0, 0, 'k.')
    plt.grid()
    plt.show() 

# Back-Walking -----------------------------------
def update(val):#reverse walker
    ax.clear()
    if dim == 3:
        for w in range(walkers):
            ax.plot(history[w,0:val+1,0],history[w,0:val+1,1],history[w,0:val+1,2])
            ax.plot(history[w,val,0],history[w,val,1],history[w,val,2], "kx")
            ax.plot(0, 0, 0, 'k.')
    elif dim == 2:
        for w in range(walkers):
            ax.plot(history[w,:val+1,0],history[w,:val+1,1])
            ax.plot(history[w,val,0],history[w,val,1],"kx")
            ax.plot(0, 0, 'k.')
    fig.canvas.draw_idle()

slider_ax = fig.add_axes([0.2, 0.05, 0.6, 0.02])
step_slider = Slider(
    label="Step No.",
    ax=slider_ax,
    valmin=0,
    valmax=steps,
    valinit=steps,
    valstep = 1,
    orientation = 'horizontal',
    initcolor='white')
step_slider.on_changed(update)

plot_walks()
