import random
import math
import matplotlib.pyplot as plt

fig = plt.figure()
def walks(number, N, s, dimension = 2):#Can't think of a useful variable name for the number of walks
    if dimension == 3:
        ax = fig.add_subplot(projection = '3d')
    else:
        ax = fig.add_subplot()
    ax.set_title(label = f'{number} Random Walks N={N} s={s} {dimension}d')
    for n in range(number):
        random_walk(N,s, dimension, ax)

def random_walk(N, s, dimension, axes):
    history_x = [0]
    history_y = [0]
    history_z = [0]
    for i in range(0,N):
        if dimension == 3:
            theta = random.uniform(0,2)
            phi = random.uniform(0,2)
            step_x = s * math.cos(theta*math.pi) * math.sin(phi*math.pi)
            step_y = s * math.sin(theta*math.pi) * math.cos(phi*math.pi)
            step_z = s * math.cos(phi*math.pi)
            history_x.append(step_x + history_x[-1])
            history_y.append(step_y + history_y[-1]) 
            history_z.append(step_z + history_z[-1])
        else:
            theta = random.uniform(0, 2)
            step_x = s * math.cos(theta*math.pi)
            step_y = s * math.sin(theta*math.pi)
            history_x.append(step_x + history_x[-1])
            history_y.append(step_y + history_y[-1]) 
    if dimension ==3:
        axes.plot(history_x, history_y, history_z)   
        axes.plot(history_x[-1], history_y[-1], history_z[-1], 'kX')
    else:
        axes.plot(history_x, history_y)  
        axes.plot(history_x[-1], history_y[-1], 'kX')
    return(history_x, history_y)

walks(5, 500, 1, 3)
"""
a_x, a_y = random_walk(500, 1)
b_x, b_y = random_walk(500, 1)
c_x, c_y = random_walk(500, 1)
d_x, d_y = random_walk(500, 1)

plt.plot(a_x, a_y,'b')
plt.plot(b_x, b_y,'g')
plt.plot(c_x, c_y,'r')
plt.plot(d_x, d_y,'c')

# putting x's on the endpoints (helps when displaying many paths)
plt.plot(a_x[-1], a_y[-1],'kX')
plt.plot(b_x[-1], b_y[-1],'kX')
plt.plot(c_x[-1], c_y[-1],'kX')
plt.plot(d_x[-1], d_y[-1],'kX')
"""
plt.grid()
plt.show()