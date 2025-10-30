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

#L=np.linalg.cholesky(A@A.T)


def zero_space_method_quadratic(A,b,C,d):
    m,n = A.shape # m=2, n=4 ,m<n a matice má plnou řádkovou hodnost, takže má bázi nulového prostoru.
    
    #qr rozklad
    Q,R=np.linalg.qr(A.T, mode='complete') #transponuju kvůli pythonu
    
    
    #Q1 = Q[0:n, 0:m]
    Q2 = Q[0:n, m:]
    
    Z=Q2  #zero space
    
    # print("Q\n",Q)
    # print("")
    # print("Q1\n",Q1)
    # print("")
    # print("Z=Q2\n",Q2)
    # print("")
    # print("A.Z=0: \n",A @ Z) #ano rovná se to nule
    # print("")
    
    #AA=A@A.T
    
    xa = np.linalg.solve(A@A.T, b)
    # print("xa: \n",xa)
    # print("")
    
    
    #ZCZ=Z.T@C@Z
    #Zd_CAxa=Z.T@(d-C@A.T@xA)
    xz=np.linalg.solve(Z.T@C@Z, Z.T@(d-C@A.T@xa))
    # print("xz: \n",xa)
    # print("")
    
    #Ad_CAxa_CZxz=A@(d-C@A.T@xa-C@Z@xz)
    lambda1 = np.linalg.solve(A@A.T,A@(d-C@A.T@xa-C@Z@xz))
    
    print("lambda1 nul: \n",lambda1)
    print("")
    x=A.T@xa+Z@xz
    print("x nul: \n",x)
    print("")
    return x, lambda1

zero_space_method_quadratic(A,b,C,d)
