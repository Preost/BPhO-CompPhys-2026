import numpy as np

def overlap(list_of_arrays):
    num = len(list_of_arrays)
    for i in list_of_arrays:
        # i /= np.sum(i**2) 

        print(i,np.sum(i),np.sum(np.abs(i)**2))
    overlap_array = np.empty((num,num))
    for i in range(num):
        for j in range(num):
            overlap_array[i][j] = np.dot(list_of_arrays[i].flatten(),list_of_arrays[j].flatten())
            # overlap_array[i][j] = np.sum(list_of_arrays[i].flatten()*list_of_arrays[j].flatten())
    return overlap_array

a = np.array([[1.,3.], [1.,2.]])
b = np.array([[5.,3.], [2.,4.]])
c = np.array([[3.,2.], [5.,4.]])
# print(overlap([a,b,c]))

def overlap_matrix(arrays, dV=1.0, normalise=True):
    arrays = [np.asarray(a, dtype=float) for a in arrays]
    vecs = [a.ravel().copy() for a in arrays]
    if normalise:
        for i, v in enumerate(vecs):
            norm = np.sqrt(np.dot(v, v) * dV)
            vecs[i] = v / norm
    n = len(vecs)
    S = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            overlap = np.dot(vecs[i], vecs[j]) * dV
            S[i, j] = overlap
            S[j, i] = overlap
    return S

print(overlap_matrix([a,b,c]))
