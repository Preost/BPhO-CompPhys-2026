import numpy as np
H_core = np.array([[-1.1204, -0.9584], [-0.9584, -1.1204]]) #Core Hamiltonian
G = np.array([[0.7549, 0.3645], [0.3645, 0.7549]]) #Two-electron
X = np.array([[-1.2115, 0.5489], [1.2115, 0.5489]]) #Unitary Transformation
F = np.array([[-0.3655, -0.5939], [-0.5939, -0.3655]]) #Fock
F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
# print(np.linalg.eig(F_prime))



