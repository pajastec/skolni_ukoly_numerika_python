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






def gradient_projection_method_quadratic(A,b,C,d):
    m,n = A.shape # m=2, n=4 , matice a namá plnou hodnost takže bázi nulového prostoru.

    x_vlnka = np.linalg.lstsq(A,b, rcond = None)[0]

    AA_inv=np.linalg.solve(A @ A.T,np.eye(len(A @ A.T)))

    P=A.T@AA_inv@A

    P=np.round(P,15)

    I=np.eye(n)  
    
    I_P=I-P  
    
    C_carka=I_P@C@I_P  
    
    d_vlnka = d - C @ x_vlnka  
    
    d_carka=I_P@d_vlnka  
    
    y = np.linalg.lstsq(C_carka,d_carka, rcond =None)[0]

    x=x_vlnka + I_P@y
    print("p grad method: \n",x)
    
    lambda1=AA_inv@A@(d-C@x)
    print("lambda1 grad: \n",lambda1)
    return x, lambda1


gradient_projection_method_quadratic(A,b,C,d)










































