import random
import math
import matplotlib.pyplot as plt
def random_walk(N, s):
    history_x = [0]
    history_y = [0]
    n_steps = 0
    while n_steps < N:
        theta = random.uniform(0, 2)
        #print(f'direction: {theta}pi')
        step_x = s * math.cos(theta*math.pi)
        step_y = s * math.sin(theta*math.pi)
        #print(step_x, step_y)
        history_x.append(step_x + history_x[-1])
        history_y.append(step_y + history_y[-1])
        n_steps +=1
    print(history_x, history_y)
random_walk(5, 1)