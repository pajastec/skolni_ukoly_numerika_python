import numpy as np
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from plotly.offline import plot
#from scipy.optimize import minimize
import scipy.optimize

import warnings

# Ignorování specifického typu varování
warnings.filterwarnings('ignore', category=RuntimeWarning)

def draw_plot(x="",nadpis="",mi=1):
    
    #x0=np.array([-3*np.sqrt(2)/8 , -3*np.sqrt(2)/8])    
    #x0=np.array([0.1446544 , 0.09547434])  
    #mi=1
    
    #x=x0
    #mi=mi/(2**nadpis)
    # Definování funkce f
    def f(x1, x2):
        return x1**2 + 5*x2**2 + 3*x1

    
    def g1(x1,x2):
        return -x1**2 - x2**2 + 1 #>=0
    
    def g2(x1,x2):
        return -np.exp(x1 + x2) + 1/2 #>=é
    
    def B(x1,x2):
        return -np.log(g1(x1,x2))-np.log(g2(x1,x2))
        
    def fi(x1,x2):
        return f(x1,x2)+mi*B(x1,x2)
    
    def g_fi(x):
        x1,x2=x
        return np.array([2*x1+3-mi*(1/g1(x1,x2) * (-2*x1) - 1/g2(x1,x2) * -np.exp(x1 + x2)),10*x2-mi*(1/g1(x1,x2) * (-2*x2) - 1/g2(x1,x2) * -np.exp(x1 + x2))])
    

    # Vytvoření mřížky pro vrstevnice
    x1 = np.linspace(-1, 0.3, 400)
    x2 = np.linspace(-1, 0.3, 400)

    X1, X2 = np.meshgrid(x1, x2)
    Z = fi(X1, X2)
    
    # Podmínky
    condition1 = lambda x1, x2: -x1**2 - x2**2 + 1 >= 0
    condition2 = lambda x1, x2: -np.exp(x1 + x2) + 1/2 >=0

    # Vytvoření masky pro omezení
    mask = np.full_like(Z, False)
    for i in range(X1.shape[0]):
        for j in range(X1.shape[1]):
            if condition1(X1[i, j], X2[i, j]) and condition2(X1[i, j], X2[i, j]):
                mask[i, j] = True
    
    # Vykreslení grafu
    plt.figure(figsize=(8, 8))

    plt.contourf(X1, X2, Z, levels=50, alpha=0.6)
    plt.contour(X1, X2, Z, colors='black', levels=50)
    plt.imshow(mask, extent=(x1.min(), x1.max(), x2.min(), x2.max()), origin='lower', 
               alpha=0.5, cmap='gray')
    
    if not (isinstance(x, str) and x == ""):
        plt.scatter(float(x[0]),float(x[1]), color='red', marker='o') 
    
    plt.title(f'Cyklus {nadpis}')
    plt.xlabel('x1')
    plt.ylabel('x2')
    plt.colorbar(label='Hodnota f(x1, x2)')
    plt.grid(True)
    plt.show()


#draw_plot(x="",nadpis="")


def golden(f, a, b, tol, itmax):
    z = (np.sqrt(5) + 1) / 2
    a1=a
    b1=b
    l1=b1-a1
    c1 = a1 + (1 / z**2) * l1
    d1 = b1 - (1 / z**2) * l1
    evaluace=0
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
    #fmin = f(xmin)
    return xmin



def gradient_descent_golden(f,g, x0,tol, maxit):
    #f_vectorized = np.vectorize(lambda x, y: f(np.array([x, y])))
    g_x = g_fi(x0)

    #g_x0 = g_x.copy()
    pk=-g_x.copy()
    #print("pk",pk)
    evaluace_grad=1
    
    total_iter = 0
    x=[]
    
    x.append(np.array(x0))

    desc_iter = 0
    evaluace_gold=0
    evaluace_total=0
    while (desc_iter < maxit) and (np.linalg.norm(g_x) > tol):
        # x_vals = np.linspace(0.5, 3, 50)
        # y_vals = np.linspace(0, 2, 50)
        # X_val, Y_val = np.meshgrid(x_vals, y_vals)
        # Z_val = f_vectorized(X_val, Y_val)
        # plt.contour(X_val, Y_val, Z_val, levels=100)
        # plt.scatter( x[-1][0], x[-1][1])
        # plt.title('Contour plot of the function')
        # plt.show()

        alpha = golden(lambda alpha: f(x[-1] + alpha * pk), -10, 10, tol, itmax=maxit)

        x.append(x[-1] - alpha * g_x)
        g_x = g_fi(x[-1])
        evaluace_grad+=1
        
        pk=-g_x.copy()
        
        desc_iter += 1
        if desc_iter == maxit:
            print('Dosažen maximální počet iterací')
        elif np.linalg.norm(g_x) <= tol:
            print('Dosažení tolerance')
    return x[-1]


# def f(x):
#     x1,x2=x
#     if  -x1**2 - x2**2 + 1 >= 0 and -np.exp(x1 + x2) + 1/2 >=0: #<---h
#         return x1**2 + 5*x2**2 + 3*x1
#     else: return np.nan
   

tol=1e-10
def mujlog(x):
    if x>0: return np.log(x) 
    else: return -1*np.inf

def podil(x):
    if np.abs(x)>tol: return 1/x 
    else: return 1*np.inf
    
def f(x):
    x1,x2=x
    return x1**2 + 5*x2**2 + 3*x1

def g1(x1,x2):
    return -x1**2 - x2**2 + 1 #>=0

def g2(x1,x2):
    return -np.exp(x1 + x2) + 1/2 #>=é
    


def B(x):
    x1,x2=x
    return -mujlog(g1(x1,x2))-mujlog(g2(x1,x2))
    
def fi(x):
    return f(x)+mi*B(x)

def g_fi(x):
    x1,x2=x
    return np.array([2*x1+3-mi*(podil(g1(x1,x2)) * (-2*x1) - podil(g2(x1,x2)) * -np.exp(x1 + x2)),10*x2-mi*(podil(g1(x1,x2)) * (-2*x2) - podil(g2(x1,x2)) * -np.exp(x1 + x2))])





itmax=20

#epsilon=1e-4
epsilon=1e-1

x0=np.array([-3*np.sqrt(2)/8 , -3*np.sqrt(2)/8])    

mi=1

#def barierova_log_penalizace(fi,g_fi,x0,epsilon,tol, itmax,mi):    

x=x0
x_vec=[]
x_vec.append(x0)
for k in range(itmax):
    print("#############################")
    print(f"CYKLUS {k}")
    
    
    draw_plot(x, k,mi) 
    
    #x=gradient_descent_golden(fi,f,g_fi,g1,g2,x,epsilon, 10)
    #res = scipy.optimize.minimize(lambda x: fi(x), x, method='BFGS', jac=lambda x: g_fi(x))
    #x=gradient_descent_golden(fi,f,g_fi,g1,g2,x,epsilon, 10)
    x_min = scipy.optimize.minimize(lambda x: fi(x), x,method="CG",tol=epsilon).x

    print("x",x,"epsilon",epsilon,"grad norm",np.linalg.norm(g_fi(x)))


    if np.linalg.norm(x-x_min)<tol:
        print(f"řešení je {x}")
        break
    else:
        x=x_min
        draw_plot(x, k,mi) 
        x_vec.append(x)
        if np.linalg.norm(g_fi(x))<=epsilon:
            print(f"došli jsme k optimálnímu řešení {x}")
            draw_plot(x, k,mi) 
            break
            #return x,x_vec
        else:
            epsilon=epsilon/10
            mi=mi/10




#x,x_vec = barierova_log_penalizace(fi,g_fi,x0,epsilon,tol, itmax,mi)

x=np.round(x,2)
x_vec[-1]=x

def f_graph(x1,x2):
    if  -x1**2 - x2**2 + 1 >= 0 and -np.exp(x1 + x2) + 1/2 >=0: #<---h
        return x1**2 + 5*x2**2 + 3*x1
    else: return np.nan

def f2(x1,x2):
    return x1**2 + 5*x2**2 + 3*x1
# Rozsah os x a y

x1_vals = np.linspace(-1.5, 0.3, 400)
x2_vals = np.linspace(-1.5, 0.3, 400)
x1_mesh, x2_mesh = np.meshgrid(x1_vals, x2_vals)

# Vytvoření 3D mřížky hodnot funkce
z_mesh = np.vectorize(f_graph)(x1_mesh, x2_mesh)

z2_mesh = np.vectorize(f2)(x1_mesh, x2_mesh)
# Vytvoření 3D grafu
fig = go.Figure(data=[go.Surface(x=x1_mesh, y=x2_mesh, z=z_mesh)])


#x_point = x #red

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
fig.add_trace(go.Scatter3d(x=[float(x[0])], y=[float(x[1])], z=[f2(float(x[0]), float(x[1]))], mode='markers', marker=dict(size=12, color='green'), name=f'Bod{j}'))



# Zobrazení grafu
plot(fig, auto_open=True)










