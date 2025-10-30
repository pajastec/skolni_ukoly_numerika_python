import numpy as np

np.set_printoptions(precision=5, suppress=True)


C = np.matrix([
    [8, 2, 1, 5],
    [2, 3, 4, 1],
    [1, 4, 8, 2],
    [5, 1, 2, 5],
])

d = np.matrix([
    [-11],
    [6],
    [-3.5],
    [6.5],
])

A = np.matrix([
    [-1, 1, 2, -2],
    [0, 1, 2, -1],
])
b = np.matrix([
    [-5],
    [0],
])




def schur_method(A,b,C,d):
    m,n = A.shape
    # L=np.linalg.cholesky(C)
    # I_chol=np.eye(n)
    # L_chol_inv=np.linalg.solve(L,I_chol)
    # C_chol_inv = L_chol_inv.T @ L_chol_inv
    
    C_inv=np.linalg.solve(C,np.eye(n))
    #print(C_inv)
    lambda1 = np.linalg.lstsq(A@C_inv@A.T,A@C_inv@d-b, rcond = None)[0]
    
    #lambda1=np.linalg.solve(A@C_inv@A.T,A@C_inv@d-b)
    print("lambda1 schur: \n",lambda1)
    
    x=np.linalg.solve(C,d-A.T@lambda1)
    print("x schur: \n",x)
    return x, lambda1


schur_method(A,b,C,d)