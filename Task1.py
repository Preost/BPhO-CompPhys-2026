import random
import math
import matplotlib.pyplot as plt
import numpy as np

def random_walk(N, s):
    history_x = [0]
    history_y = [0]
    for i in range(0,N):
        theta = random.uniform(0, 2)
        #print(f'direction: {theta}pi')
        step_x = s * math.cos(theta*math.pi)
        step_y = s * math.sin(theta*math.pi)
        #print(step_x, step_y)
        history_x.append(step_x + history_x[-1])
        history_y.append(step_y + history_y[-1])    
    return(history_x, history_y)

a_x, a_y = random_walk(500, 1)
'''b_x, b_y = random_walk(500, 1)
c_x, c_y = random_walk(500, 1)
d_x, d_y = random_walk(500, 1)'''

plt.plot(a_x, a_y,'b')
'''plt.plot(b_x, b_y,'g')
plt.plot(c_x, c_y,'r')
plt.plot(d_x, d_y,'c')'''

plt.plot(a_x[-1], a_y[-1],'kX')
'''plt.plot(b_x[-1], b_y[-1],'kX')
plt.plot(c_x[-1], c_y[-1],'kX')
plt.plot(d_x[-1], d_y[-1],'kX')'''

plt.grid()
plt.show()