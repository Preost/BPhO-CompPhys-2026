import numpy as np
S = np.array([[1.000, 0.6593], [0.6593, 1.000]])
S_eigenvals, U = np.linalg.eig(S)
print(np.linalg.eig(S))
e_mat = np.diag(S_eigenvals)
print(e_mat)
print(U)
X = np.matmul(
T = np.array([[0.7600, 0.2365], [0.2365, 0.7600]]) #Kinetic
V1 = np.array([[-1.2266, -0.5974], [-0.5974, -0.6538]]) #Nuc. Attr.
V2 = np.array([[-0.6538, -0.5974], [-0.5874, -1.2266]]) #Nuc. Attr.

H_core = np.add(T, np.add(V1, V2))
P = np.array([[0.6027, 0.6027], [0.6027, 0.6027]])
G = np.array([[0.7549, 0.3645], [0.3645, 0.7549]]) #Two-electron
X = np.array([[-1.2115, 0.5489], [1.2115, 0.5489]]) #Unitary Transformation
F = np.add(H_core, G)
F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
# print(np.linalg.eig(F_prime))



