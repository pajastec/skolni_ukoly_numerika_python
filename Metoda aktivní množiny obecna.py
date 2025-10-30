import numpy as np
import matplotlib.pyplot as plt
#np.set_printoptions(precision=5, suppress=True)
import plotly.graph_objects as go
from plotly.offline import plot

def draw_plot(x="",nadpis=""):
    
    # Definování funkce f
    def f(x1, x2):
        return x1**2*x2**2-x1**3+x1*x2+np.sin(x1)-np.cos(x2)-3*x2**3
    
    # Vytvoření mřížky pro vrstevnice
    x1 = np.linspace(-1, 6, 400)
    x2 = np.linspace(-1, 12, 400)

    X1, X2 = np.meshgrid(x1, x2)
    Z = f(X1, X2)
    
    # Podmínky
    condition1 = lambda x1, x2: 11*x1 + 1*x2 - 55 <= 0
    condition2 = lambda x1, x2: -x1 + 4*x2 - 39 <= 0
    condition3 = lambda x1, x2: -x1<= 0
    condition4 = lambda x1, x2: -x2<= 0
    # Vytvoření masky pro omezení
    mask = np.full_like(Z, False)
    for i in range(X1.shape[0]):
        for j in range(X1.shape[1]):
            if condition1(X1[i, j], X2[i, j]) and condition2(X1[i, j], X2[i, j])and condition3(X1[i, j], X2[i, j]) and condition4(X1[i, j], X2[i, j]):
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



def golden(f, a, b, tol=1e-15, itmax=100):
    z = (np.sqrt(5) + 1) / 2
    a1=a
    b1=b
    l1=b1-a1
    c1 = a1 + (1 / z**2) * l1
    d1 = b1 - (1 / z**2) * l1
    evaluace=1
    n = 1
    while (n < itmax) and ((b1 - a1) > tol):
        if f(c1) < f(d1):
            a1=a1
            b1 = d1
            l1=b1-a1
            d1 = c1
            c1 = a1 + (1 / z**2) * l1
            n += 1
            evaluace+=2
        else:
            a1 = c1
            b1 = b1
            l1=b1-a1
            c1 = d1
            d1 = b1 - (1 / z**2) * l1
            n += 1
            evaluace+=2         

    
    xmin = (a1 + b1) / 2
    fmin = f(xmin)
    return [xmin, fmin, n,evaluace]






def f(x):
    x1,x2=x
    return x1**2*x2**2-x1**3+x1*x2+np.sin(x1)-np.cos(x2)-3*x2**3

def g(x):
    x1, x2 = x
    df_dx1 = 2*x1*(x2**2) - 3*x1**2 + x2 +np.cos(x1)
    df_dx2 = 2*x2*(x1**2) - 9*x2**2 + x1 +np.sin(x2)
    return np.array([df_dx1, df_dx2])




# Definice funkce pro výpočet Hessiánovy matice
def h(x):
    x1, x2 = x
    # Druhé derivace
    d2f_dx1_dx1 = 2 * x2**2 - 6 * x1 - np.sin(x1)
    d2f_dx1_dx2 = 4 * x1 * x2 + 1
    d2f_dx2_dx1 = 4 * x1 * x2 - 1
    d2f_dx2_dx2 = 2 * x1**2 - 18 * x2 + np.cos(x2)

    # Sestavení Hessiánovy matice
    hessian = np.array([[d2f_dx1_dx1, d2f_dx1_dx2],
                               [d2f_dx2_dx1, d2f_dx2_dx2]])

    return hessian





x0 = np.array([
      [0],
      [1]
  ])


# x0 = np.array([
#       [0],
#       [0]
#   ])

# x0 = np.array([
#       [5],
#       [0]
#   ])

# x0 = np.array([
#       [4],
#       [2]
#   ])
# x0 = np.array([
#       [3],
#       [4]
#   ])



# x0 = np.array([
#       [1],
#       [0]
#   ])

# x0 = np.array([
#       [3],
#       [0]
#   ])



A = np.matrix([
    [11, 1],
    [-1, 4],
    [-1, 0],
    [0, -1],
])

b = np.matrix([
    [55],
    [39],
    [0],
    [0],
])






#w0=[2]
w0=""

tol=1e-3
itmax=10









def active_set_method_obec(x0,A,b,w0="",tol=1e-6,itmax=10):
    print("#############################")
    print(f""""Inicializace
x0- počáteční bod
{x0}
          
A
{A}

b
{b}
""")
    m,n = A.shape # m=2, n=4 ,m<n a matice má plnou řádkovou hodnost, takže má bázi nulového prostoru.
    x_vec=[]
    x=x0
    draw_plot(x)
    w_all=[i for i in range(A.shape[0])]

    if w0=="":  #buď zadám jako vstu inicializační pracovní množinu nebo mi to tady spočítá samo
        w=[]
        for i in range(A.shape[0]): 
                if (abs(float(A[i] @ x - b[i])) <= tol):
                    w.append(i)
    else: w=w0
    
    print("w0 aktivní: \n",w)
    print("")
    
    
    for k in range(itmax):
        print("#############################")
        print(f"CYKLUS {k}")
        #Ak=A[w]
        x_vec.append(x)
        #print("w aktivni: \n",w)
    
        w_neaktivni = [i for i in w_all if i not in w]
        
        #print("w neaktivni: \n",w_neaktivni)
    
        if len(w)==0: #w je prázdné takže není Zk
    
            print("w",w)
            print("")
            if np.linalg.norm(g(x))<tol:
                print("hotové x je stac bod",x)
                return x,x_vec  
            else: p=-g(x)  
        else: #w není prázdné
    
            print("w",w)
            print("")
            Ak=A[w]
    
            mk,nk = Ak.shape # m=2, n=4 ,m<n a matice má plnou řádkovou hodnost, takže má bázi nulového prostoru.
            #qr rozklad
            Q,R=np.linalg.qr(Ak.T, mode='complete') #transponuju kvůli pythonu
            #Q1 = Q[0:n, 0:m]
            Q2 = Q[:, mk:]
            Zk=Q2
            
            print("Zk",Zk)
            print("")
            
            if Zk.shape[1]==0:
               #print(" jsem tadyyyy3")
               Zk_g=np.zeros((g(x).shape[0],1))
            else: 
                Zk_g=Zk.T @ g(x)
    
                
    
            if np.linalg.norm(Zk_g)<tol:
                #Ak_inv=np.linalg.solve(Ak,np.eye(Ak.shape[0]))
                Ak_inv=np.linalg.pinv(Ak.T)
                #print("Ak_inv",Ak_inv)
                
                lambdas=-1*Ak_inv @g(x)
                
                print("lamb",lambdas)
                print("")
                print(w)
                if (lambdas>= -tol).all():
                    print("lambdy jsou kladné, takže výsledné x: \n",x) #TADYYYYY JE ŘEŠENÍÍÍÍ
                    return x,x_vec
                else: 
                    l=np.argmin(lambdas)
                    print(f"odstraňuji podmínku l={l} z w={w}")
                    w.pop(l) 
                    print(f"w aktivni={w}")
                    print("")
                    Ak=A[w]
                    mk,nk = Ak.shape # m=2, n=4 ,m<n a matice má plnou řádkovou hodnost, takže má bázi nulového prostoru.
                    #qr rozklad
                    Q,R=np.linalg.qr(Ak.T, mode='complete') #transponuju kvůli pythonu
                    #Q1 = Q[0:n, 0:m]
                    Q2 = Q[0:nk, mk:]
                    Zk=Q2   
                    
                    #print(f"odstranil jsem podmínku l={l} z w a nové w={w}")
            p = -Zk @ Zk.T @ g(x) 
        

        alphai=[]
    
        for i in w_neaktivni:
            if float(A[i] @ p) > -tol:
                alphai.append((float(b[i])-A[i] @ x)/float(A[i] @ p))
    
                
        if len(alphai) > 0:
            alphaMAX=float(np.min(alphai))
        else: alphaMAX = 1.0
        
        def funkcenamin(alpha):
            return f(x + alpha*p)
        
        print("alphaMAX:", alphaMAX)
        
        alpha = golden(funkcenamin, 0, alphaMAX, tol**2, 100)[0]
        
        print("pomocí metody zlatého řezu jsem našel alpha:", alpha)
        print("")
        
        r=[]
        if abs(alpha-alphaMAX)<tol:
            for i in w_all:
                if abs(float(A[i]@(x+alpha*p)-b[i]))<=tol:
                    r.append(i)
                    #print("r ",i)
                    
    
    
    
        if abs(alpha-alphaMAX)<tol:
    
            w.extend(r)
        w = sorted(set(w))
        print("w aktivni novy: \n",w)
        
        w_neaktivni = [i for i in w_all if i not in w]
        
        print("w neaktivni novy: \n",w_neaktivni)
        print("")
        x = x + alpha*p
        x=np.round(x,5)
        print("x: \n",x)
        print("")
        draw_plot(x, k) 


x,x_vec=active_set_method_obec(x0,A,b,w0,tol,itmax)




#plotly graf
def f(x1, x2):
    if  11*x1 + 1*x2 - 55 <= 0 and -x1 + 4*x2 - 39 <= 0 and -x1<= 0 and -x2<= 0:
        return x1**2*x2**2-x1**3+x1*x2+np.sin(x1)-np.cos(x2)-3*x2**3
    else: return np.nan

def f2(x1, x2):
        return x1**2*x2**2-x1**3+x1*x2+np.sin(x1)-np.cos(x2)-3*x2**3


# Rozsah os x a y

x1_vals = np.linspace(-1, 6, 400)
x2_vals = np.linspace(-1, 12, 400)
x1_mesh, x2_mesh = np.meshgrid(x1_vals, x2_vals)

# Vytvoření 3D mřížky hodnot funkce
z_mesh = np.vectorize(f)(x1_mesh, x2_mesh)

z2_mesh = np.vectorize(f2)(x1_mesh, x2_mesh)
# Vytvoření 3D grafu
fig = go.Figure(data=[go.Surface(x=x1_mesh, y=x2_mesh, z=z_mesh)])

x_point = x #red

# x_point2 = [(10/3)**(1/2),-2/3] #blue
# x_point3 = [0,0] #green
# x_point4 = [0,-2/3] #black
# x_point5 = [0,10] #pink
# x_point6 = [3.84,2.6] #purple

# Přidání bodového grafu
fig.update_layout(scene=dict(xaxis_title='x1', yaxis_title='x2', zaxis_title='f(x1,x2)'),
                  title='úloha 5', width=700, height=600)  
j=0
for x_point in x_vec[0:-1]: 
    fig.add_trace(go.Scatter3d(x=[float(x_point[0])], y=[float(x_point[1])], z=[f2(float(x_point[0]), float(x_point[1]))], mode='markers', marker=dict(size=7, color='red'), name=f'Bod{j}'))
    j+=1
# fig.add_trace(go.Scatter3d(x=[x_point2[0]], y=[x_point2[1]], z=[f(x_point2[0], x_point2[1])], mode='markers', marker=dict(size=5, color='blue'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point3[0]], y=[x_point3[1]], z=[f(x_point3[0], x_point3[1])], mode='markers', marker=dict(size=5, color='green'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point4[0]], y=[x_point4[1]], z=[f(x_point4[0], x_point4[1])], mode='markers', marker=dict(size=5, color='black'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point5[0]], y=[x_point5[1]], z=[f(x_point5[0], x_point5[1])], mode='markers', marker=dict(size=5, color='pink'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point6[0]], y=[x_point6[1]], z=[f(x_point6[0], x_point6[1])], mode='markers', marker=dict(size=5, color='purple'), name='Bod'))
fig.add_trace(go.Scatter3d(x=[float(x_point[0])], y=[float(x_point[1])], z=[f2(float(x_point[0]), float(x_point[1]))], mode='markers', marker=dict(size=12, color='green'), name=f'Bod{j}'))



# Zobrazení grafu
plot(fig, auto_open=True)





































