# a, b
# normalise
# a /= np.linalg.det(a)
# b /= np.linalg.det(b)
# matrix = [[1, np.linalg.det(a*b)], #n.b can literally halve the computation by storing it
#           [np.linalg.det(a*b), 1]]
#
import numpy as np

def overlap(list_of_arrays):
    num = len(list_of_arrays)
    overlap_array = np.empty((num,num))
    for i in list_of_arrays:
        i /= np.sum(i)
    for i in range(num):
        for j in range(num):
            overlap_array[i][j] = np.linalg.det(np.prod(list_of_arrays[i] , np.linalg.inv(list_of_arrays[j])))
    return overlap_array

a = np.array([[1.,3.], [1.,2.]])
b = np.array([[5.,3.], [2.,4.]])
# c = np.array([[4.,2.], [8.,3.]])
# print(np.matmul(a,b))
# print(a*b)
# print(b*a)
print(overlap([a,b]))
# print(np.linalg.det(a))
# print(np.linalg.det(b))
