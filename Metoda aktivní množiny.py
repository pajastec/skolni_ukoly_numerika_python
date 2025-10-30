import numpy as np
import matplotlib.pyplot as plt
#np.set_printoptions(precision=5, suppress=True)


def draw_plot(x="",nadpis=""):
    
    # Definování funkce f
    def f(x1, x2):
        return (x1 + 1)**2 + (x2 - 2)**2
    
    # Vytvoření mřížky pro vrstevnice
    x1 = np.linspace(-6, 2, 400)
    x2 = np.linspace(-3, 3, 400)

    X1, X2 = np.meshgrid(x1, x2)
    Z = f(X1, X2)
    
    # Podmínky
    condition1 = lambda x1, x2: 3*x1 + 2*x2 - 3 <= 0
    condition2 = lambda x1, x2: -x1 + 4*x2 - 9 <= 0
    condition3 = lambda x1, x2: -x1 - x2 - 4 <= 0
    condition4 = lambda x1, x2: x1<= 0
    condition5 = lambda x1, x2: -x2<= 0
    # Vytvoření masky pro omezení
    mask = np.full_like(Z, False)
    for i in range(X1.shape[0]):
        for j in range(X1.shape[1]):
            if condition1(X1[i, j], X2[i, j]) and condition2(X1[i, j], X2[i, j])and condition3(X1[i, j], X2[i, j]) and condition4(X1[i, j], X2[i, j]) and condition5(X1[i, j], X2[i, j]):
                mask[i, j] = True
    
    # Vykreslení grafu
    plt.figure(figsize=(8, 8))
    plt.contourf(X1, X2, Z, levels=50, alpha=0.6)
    plt.contour(X1, X2, Z, colors='black', levels=50)
    plt.imshow(mask, extent=(x1.min(), x1.max(), x2.min(), x2.max()), origin='lower', 
               alpha=0.3, cmap='gray')
    
    if not (isinstance(x, str) and x == ""):
        plt.scatter(float(x[0]),float(x[1]), color='red', marker='o') 
    
    plt.title(f'Cyklus {nadpis}')
    plt.xlabel('x1')
    plt.ylabel('x2')
    plt.colorbar(label='Hodnota f(x1, x2)')
    plt.grid(True)
    plt.show()


draw_plot(x="",nadpis="")











def gradient_projection_method_quadratic(A,b,C,d):
    m,n = A.shape 

    x_vlnka = np.linalg.lstsq(A,b, rcond = None)[0]

    AA_inv=np.linalg.solve(A @ A.T,np.eye(len(A @ A.T)))

    P=A.T@AA_inv@A

    P=np.round(P,15) #protože je tam numerická chyba a pak mi to hledá partikulární řešení když nemá

    I=np.eye(n)  
    
    I_P=I-P  
    
    C_carka=I_P@C@I_P  
    
    d_vlnka = d - C @ x_vlnka  
    
    d_carka=I_P@d_vlnka  
    
    y = np.linalg.lstsq(C_carka,d_carka, rcond =None)[0]

    x=x_vlnka + I_P@y
    print("p grad method: \n",x)
    
    lambda1=AA_inv@A@(d-C@x)
    #print("lambda1 grad: \n",lambda1)
    return x, lambda1




x0 = np.matrix([
      [0],
      [0]
  ])

C = np.matrix([
    [2, 0],
    [0, 2],
])

d = np.matrix([
    [-2],
    [4],

])

A = np.matrix([
    [3, 2],
    [-1, 4],
    [-1, -1],
    [1, 0],
    [0, -1],
])
b = np.matrix([
    [3],
    [9],
    [4],
    [0],
    [0],
])


##úkol 8.3 ze strany 101
# C = np.matrix([
#     [2, 0],
#     [0, 2],
# ])

# d = np.matrix([
#     [4],
#     [4],

# ])

# A = np.matrix([
#     [2, 1],
#     [1, -1],
#     [-1, -1],
#     [-2, 1],

# ])
# b = np.matrix([
#     [2],
#     [1],
#     [1],
#     [2],
# ])

# x0 = np.matrix([
#       [-1],
#       [0]
#   ])




#w0=[3,4]
w0=""

tol=1e-6
itmax=100



def active_set_method(x0,A,b,C,d,w0="",tol=1e-6,itmax=10):
    print("#############################")
    print(f""""Inicializace
x0- počáteční bod
{x0}
          
A
{A}

b
{b}

C
{C}

d
{d}

""")


    x=x0
    w_all=[i for i in range(A.shape[0])]
    
    if w0=="":  #buď zadám jako vstu inicializační pracovní množinu nebo mi to tady spočítá samo
        w=[]
        for i in range(A.shape[0]): 
                if (abs(float(A[i] @ x - b[i])) <= tol):
                    w.append(i)
    else: w=w0
    
    print("w0 aktivní: \n",w)
    
    
    g=C@x-d
    
    
    for k in range(itmax):
        print("#############################")
        print(f"CYKLUS {k}")
        draw_plot(x, k) 
        print("")
        
        print("w aktivni: \n",w)

        w_neaktivni = [i for i in w_all if i not in w]
        
        print("w neaktivni: \n",w_neaktivni)
        
        print("")
        Ak=A[w]
        print(f"pro aktivní podmínky {w} je A{k}: \n{Ak}")
                
        print("")
        
        bk = np.zeros((Ak.shape[0],1))
        #schur_method(A,b,C,d)
        
        
        p=gradient_projection_method_quadratic(Ak,bk,C,-g)[0]
        
        print(f"p{k}: \n{p}")
        print("")
    
    
        if (abs(p) <= tol).all():
            print(f"došlo k situaci že p{k}=0")
            print("")
            lambdas = np.linalg.lstsq(Ak.T, -C @ x + d,rcond=None)[0]    
            print(f"lambdy{k}",lambdas) 
            
            if (lambdas>= -tol).all():
                lambdas = [0 for _ in lambdas]
                print(f"lambdy jsou kladné, takže výsledné x{k}: \n",x) #TADYYYYY JE ŘEŠENÍÍÍÍ
                #return x
                break
            else: 
                l=np.argmin(lambdas)
                print(f"odstraňuji podmínku l={l} z w={w}")
                w.pop(l) 
                print(f"odstranil jsem podmínku l={l} z w a nové w={w}")
        else:
            print(f"došlo k situaci že p{k} se nerovná 0")
            alpha_striska=[]
            for i in w_neaktivni:
                if A[i] @ p > 0:
                    alpha_striska.append((float(b[i])-A[i] @ x)/(A[i] @ p))

                    
            print("")
            if len(alpha_striska) > 0:
                alpha_striskaMIN=float(min(alpha_striska))
            else: alpha_striskaMIN = 1.0

            print("porovnávám alpha_striska: \n",alpha_striskaMIN, "nebo 1")
            alpha = float(min([alpha_striskaMIN,1]))
            print("alpha: \n",alpha)
            print("")
            
            x = x + alpha * p
            
            print(f"x{k}: \n",x)
            print("")
            g = C @ x - d
            
            #aktivizace podmínky
            if alpha < 1:
                for i in w_neaktivni:
                    if A[i] @ p > 0:
                        if np.abs(float((A[i]@x - b[i]))) < tol:
                            r=i
                            w.append(r)
                            print(f"přidávám podmínku r: {r} do w takže w={w}")
            w = sorted(set(w))

    
    



active_set_method(x0,A,b,C,d,w0,tol,itmax)

    
    
    
    
    
    
    


