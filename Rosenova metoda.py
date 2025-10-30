import numpy as np
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from plotly.offline import plot
#np.set_printoptions(precision=5, suppress=True)


def draw_plot(x="",nadpis=""):
    
    # Definování funkce f
    def f(x1, x2):
        return (x1 - 1)**2 + 2*(x2 - 2)**3-4
    
    # Vytvoření mřížky pro vrstevnice
    x1 = np.linspace(-0.5,1.5, 400)
    x2 = np.linspace(-0.5, 2.5, 400)

    X1, X2 = np.meshgrid(x1, x2)
    Z = f(X1, X2)
    
    # Podmínky
    condition1 = lambda x1, x2: x1 + 2*x2 - 5 <= 0
    condition2 = lambda x1, x2: 4*x1 + 3*x2 - 6 <= 0
    condition3 = lambda x1, x2: 6*x1 + x2 - 7 <= 0
    condition4 = lambda x1, x2: -x1 <= 0
    condition5 = lambda x1, x2: -x2 <= 0
    # Vytvoření masky pro omezení
    mask = np.full_like(Z, False)
    for i in range(X1.shape[0]):
        for j in range(X1.shape[1]):
            if condition1(X1[i, j], X2[i, j]) and condition2(X1[i, j], X2[i, j])and condition3(X1[i, j], X2[i, j]) and condition4(X1[i, j], X2[i, j]) and condition5(X1[i, j], X2[i, j]):
                mask[i, j] = True
    
    # Vykreslení grafu
    plt.figure(figsize=(10, 10))
    plt.contourf(X1, X2, Z, levels=50, alpha=0.6)
    plt.contour(X1, X2, Z, colors='black', levels=50)
    plt.imshow(mask, extent=(x1.min(), x1.max(), x2.min(), x2.max()), origin='lower', 
               alpha=0.3, cmap='gray')
    
    if not (isinstance(x, str) and x == ""):
        plt.scatter(float(x[0]),float(x[1]), color='red', marker='o',s=100) 
    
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
    return (x[0] - 1)**2 + 2*(x[1] - 2)**3-4
#bez omezeni

def g(x):
    return np.array([2*(x[0] - 1) , 6*(x[1] - 2)**2]) 



x0 = np.array([
    [0],
    [2]
])

# x0 = np.array([
#     [0.3],
#     [1]
# ])

# x0 = np.array([
#     [0],
#     [0]
# ])

A = np.array([
    [1, 2],
    [4, 3],
    [6, 1],
    [-1, 0],
    [0, -1],
])

b = np.array([
    [5],
    [6],
    [7],
    [0],
    [0],
])

w0=""

tol=1e-6
itmax=100



#začátek rosenovy
def rosen_mehod(x0,f,g,A,b,w0,tol=1e-6,itmax=100):
    print("#############################")
    print(f""""Inicializace
x0- počáteční bod
{x0}
          
A
{A}

b
{b}
""")
    m,n=A.shape
    x_vec=[]
    x_vec.append(x0)
    x=x0
    w_all=[i for i in range(A.shape[0])]
    
    if w0=="":  #buď zadám jako vstu inicializační pracovní množinu nebo mi to tady spočítá samo
        w=[]
        for i in range(A.shape[0]): 
                if (abs(float(A[i] @ x - b[i])) <= tol):
                    w.append(i)
    else: w=w0
    
    print("w0 aktivní: \n",w)
    
    Ak=A[w].T
    

    
    krok="KROK1"
    
    for k in range(itmax):
        print("#############################")
        print(f"CYKLUS {k}")
        draw_plot(x,nadpis=k)
        
        
        if krok=="KROK1":
            w=[]
            for i in range(A.shape[0]): 
                if (abs(float(A[i] @ x - b[i])) <= tol):
                    w.append(i)
                    
            print("w aktivni: \n",w)
            w_neaktivni = [i for i in w_all if i not in w]
            Ak=A[w]
            print("")
            print("Ak",Ak)
            print("")
    
    
    
        AA_inv=np.linalg.solve(Ak @ Ak.T,np.eye((Ak @ Ak.T).shape[0]))
        P=np.eye((Ak.T@AA_inv@Ak).shape[0])-Ak.T@AA_inv@Ak
        P=np.round(P,15)
        print("P",P)
        print("")
        print("g",g(x))
        
        print("")
        
        p=-P.dot(g(x))
        
        print("p",p)
        
    
        if (abs(p)<=tol).all():  #KROK 4
            print("došlo k situaci že p=0")
            print("")
            u=-AA_inv.T @ Ak @ g(x)
            if (u>=-tol).all():
                print("u jsou kladné, takže výsledné x: \n",x) 
                draw_plot(x,nadpis=f"konec {k}")
                return x,x_vec
                break
            else:
                l = np.argmin(u)
                print("j",l)
                print(f"odstraňuji podmínku l={l} z w={w}")
                w.pop(l) 
                print(f"odstranil jsem podmínku l={l} z w a nové w={w}")
                Ak=A[w]
    
                    #print(f"odstraňuji podmínku l={l} z w={w}")
                    #w.pop(j_min) 
                krok="KROK2"
    
        else: 
            #KROK 3
            print("došlo k situaci že p se nerovná 0")
            print("")
            alphai=[]
            for i in w_neaktivni:
                if A[i] @ p > -tol:
                    alphai.append((float(b[i])-A[i] @ x)/(A[i] @ p))
                    
            if len(alphai) > 0:
                alphaMAX=float(np.min(alphai))
            else: alphaMAX = 1.0
    
    
            def funkcenamin(alpha):
                return f(x + alpha*p)
            
            print("alphaMAX:", alphaMAX)
            
            alpha=golden(funkcenamin, 0, alphaMAX, tol, 100)[0]
            
            print("pomocí metody zlatého řezu jsem našel alpha:", alpha)
            x = x + alpha*p
            x=np.round(x,5)
            print("x: \n",x)
            x_vec.append(x)
            krok="KROK1"
            
            print("x3",x)
            #k+=1    


x,x_vec=rosen_mehod(x0,f,g,A,b,w0,tol=1e-6,itmax=100)


#plotly graf

def f(x1, x2):
    if  x1 + 2*x2 - 5 <= 0 and 4*x1 + 3*x2 - 6 <= 0 and 6*x1 + x2 - 7 <= 0 and -x1 <= 0 and -x2 <= 0:
        return (x1 - 1)**2 + 2*(x2 - 2)**3-4
    else: return np.nan

def f2(x1, x2):
        return (x1 - 1)**2 + 2*(x2 - 2)**3-4


# Rozsah os x a y
x1_vals = np.linspace(-10, 10, 1000)
x2_vals = np.linspace(-10, 10, 1000)
x1_mesh, x2_mesh = np.meshgrid(x1_vals, x2_vals)

# Vytvoření 3D mřížky hodnot funkce
z_mesh = np.vectorize(f)(x1_mesh, x2_mesh)

z_mesh2 = np.vectorize(f2)(x1_mesh, x2_mesh)
# Vytvoření 3D grafu
fig = go.Figure(data=[go.Surface(x=x1_mesh, y=x2_mesh, z=z_mesh)])

x_point1 = x #red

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
fig.add_trace(go.Scatter3d(x=[float(x_point1[0])], y=[float(x_point1[1])], z=[f2(float(x_point1[0]), float(x_point1[1]))], mode='markers', marker=dict(size=10, color='green'), name=f'Bod{j}'))



# Zobrazení grafu
plot(fig, auto_open=True)


























