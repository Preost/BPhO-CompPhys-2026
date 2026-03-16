import random
import math
import matplotlib.pyplot as plt

def random_walk(N, s):
    history_x = [0]
    history_y = [0]
    for i in range(0,N):
        theta = random.uniform(0, 2)
        step_x = s * math.cos(theta*math.pi)
        step_y = s * math.sin(theta*math.pi)
        history_x.append(step_x + history_x[-1])
        history_y.append(step_y + history_y[-1]) 
    plt.plot(history_x, history_y)   
    plt.plot(history_x[-1], history_y[-1],'kX')
    #return(history_x, history_y)

def walks(number, N, s): #Can't think of a useful variable name for the number of walks
    for x in range(0,number):
        random_walk(N,s)
walks(10, 500, 1)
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