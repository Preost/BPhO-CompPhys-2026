import numpy as np
import pyvista as pv
import math
import scipy as sp
#HA at (0, 0, -0.7)
#HB at (0, 0,  0.7)
s_1 = [[2.22766, 0.154329],
       [0.405771, 0.535328],
       [0.109818, 0.444635]]
s_1_alt = [[3.425251, 0.154329],
           [0.623914, 0.535328],
           [0.168855, 0.444635]]
def calc_coords(x, y, z, l, m, n, coeff_set):
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**3/4 #* ((8*v[0])**(l+m+n)*math.factorial(l)*math.factorial(m)*math.factorial(n)/(math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*l)))**0.5
        g_v_r = N* (x**l)*(y**m)*(z**n) * np.exp(-1* v[0] * (x**2+y**2+z**2))
        G_sum += (v[1]*g_v_r)
    return G_sum

little_size = 2
big_size = 5
little_pix = 100
big_pix = int(np.round(little_pix * (big_size/little_size),0))
# print(big_pix)
diff = int((big_pix - little_pix)/2)
x_coords = np.linspace(-little_size, little_size, little_pix)
y_coords = np.linspace(-little_size, little_size, little_pix)
z_coords = np.linspace(-little_size, little_size, little_pix)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)
# B_1s = (X, Y, Z, 
def paddy(orbital, r, azi, elev):
    disp = np.array([r*np.cos(azi)*np.sin(elev),r*np.sin(azi)*np.sin(elev),r*np.cos(elev)])
    disp_pix = [int(np.round(i * little_pix / little_size,0)) for i in disp]
    return np.pad(orbital, (
        (diff + disp_pix[0],diff - disp_pix[0]),
        (diff + disp_pix[1],diff - disp_pix[1]),
        (diff + disp_pix[2],diff - disp_pix[2])))

l = 0
m =0
n=0
C = [[0.5489, -1.2115], [0.5489, 1.2115]]
GA = paddy(calc_coords(X, Y, Z, l, m, n, s_1_alt), 0.7, 0, np.pi/2)
GB = paddy(calc_coords(X, Y, Z, l, m, n, s_1_alt), 0.7, np.pi, np.pi/2)
basis = [GA, GB]   # each is a 3D numpy array
n = len(basis)
S = np.zeros((n, n))

