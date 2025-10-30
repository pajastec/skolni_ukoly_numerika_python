import numpy as np
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from plotly.offline import plot


def draw_plot(x="", k="",ro=0):
    # def f(x1, x2):
    #     return x1**4 + x1**2 + x2**2
    #ro0=0
    #ro=ro0
    # if not (isinstance(k, str) and k == ""):
    #     if ro>10**15:
    #         ro_graph=3**k
    #     else: ro_graph=ro   
        
    # else: ro_graph=ro

    if not (isinstance(k, str) and k == ""):
        ro_graph=3**k
    else: ro_graph=ro
    
    def f(x1,x2):
        return x1 + x2
     
        
    
    def h(x1,x2):
        return x1**2 + x2**2 - 2

    
    def La(x1,x2):
        return f(x1,x2)+ mi*h(x1,x2) + 1/2 * ro * np.linalg.norm(h(x1,x2))**2


    
    # Vytvoření mřížky pro vrstevnice
    x1 = np.linspace(-4, 4, 400)
    x2 = np.linspace(-4, 4, 400)
    X1, X2 = np.meshgrid(x1, x2)
    Z = La(X1, X2)



    # Vykreslení grafu
    plt.figure(figsize=(8, 8))
    plt.contour(X1, X2, Z, colors='black', levels=50)
    plt.contourf(X1, X2, Z, levels=50, alpha=0.7)
    
    # Přidání přímky odpovídající podmínce
    # Vykreslení kružnice odpovídající podmínce h(x) = 0
    theta = np.linspace(0, 2*np.pi, 100)
    x1_circle = np.sqrt(2) * np.cos(theta)
    x2_circle = np.sqrt(2) * np.sin(theta)
    plt.plot(x1_circle, x2_circle, color='red', label='x1^2 + x2^2 - 2 = 0')




    if not (isinstance(x, str) and x == ""):
        plt.scatter(float(x[0]), float(x[1]), color='blue', marker='o',s=100) 

    plt.title(f'Cyklus {k}')
    plt.xlabel('x1')
    plt.ylabel('x2')
    plt.colorbar(label='Hodnota f(x1, x2)')
    #plt.legend()
    plt.grid(True)
    plt.show()


#draw_plot(x="",k="")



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
    g_x = g_La(x0)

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
        g_x = g_La(x[-1])
        evaluace_grad+=1
        
        pk=-g_x.copy()
        
        desc_iter += 1
        if desc_iter == maxit:
            print('Dosažen maximální počet iterací')
        elif np.linalg.norm(g_x) <= tol:
            print('Dosažení tolerance')
    return x[-1]

#params,mse,total_iter,desc_iter,evaluace_grad,evaluace_gold,evaluace_total=gradient_descent_golden(f,g, params_0,1e-8, 100)
#print("jednotlivé iterace:",params)











###ctverka
def f(x):
    x1,x2=x
    return x1 + x2
 
    

def h(x):
    x1,x2=x
    return x1**2 + x2**2 - 2



###jednicka
# def f(x):
#     x1,x2=x
#     return x1**4 + x1**2 + x2**2
 
    

# def h(x):
#     x1,x2=x
#     return x1**2 + 3*x2 - 5


tol=1e-3
itmax=1000

epsilon=1e-3
ro0=10


xx0=-1
x0=np.array([xx0 , np.sqrt(2 - xx0**2)])

ro=ro0

mi=1
def La(x):
    return f(x)+ mi*h(x) + 1/2 * ro * np.linalg.norm(h(x))**2



def grad_f(x):
    x1, x2 = x
    return np.array([1, 1])

def grad_h(x):
    x1, x2 = x
    return np.array([2*x1, 2*x2])

def g_La(x):
    return grad_f(x) + mi * grad_h(x) + ro * h(x) * grad_h(x)



def lagrange_metoda(f,h,La,g_La,x0,ro0,epsilon,tol, itmax):    
    ro=ro0
    k=0
    x=x0
    mi=1
    draw_plot(x, k,ro)
    x_vec=[]
    x_vec.append(x)
    for k in range(itmax):
        print("#############################")
        print(f"CYKLUS {k}")
        
        draw_plot(x, k,ro) 
        x=gradient_descent_golden(La,g_La, x,epsilon, 1000)
        x_vec.append(x)
        print("x",x,"epsilon",epsilon,"grad norm",np.linalg.norm(g_La(x)))
        if np.linalg.norm(g_La(x))<=epsilon:
            print(f"došli jsme k optimálnímu řešení {x}")
            draw_plot(x, k,ro) 
            return x,x_vec
        else:
            
            
            try:
                mi=mi + ro*h(x)
            except  ValueError:
                mi=np.inf
                
            try:
                ro=ro**2 
                print("ro",ro)
            except  ValueError:
                ro=np.inf
                print("ro",ro)

            draw_plot(x, k,ro) 
            epsilon=epsilon/10

x,x_vec=lagrange_metoda(f,h,La,g_La,x0,ro0,epsilon,tol, itmax)




def ff(x1,x2):

    return x1 + x2
 
    

def h(x1,x2):
    return x1**2 + x2**2 - 2

def fi(x1,x2):
    return ff(x1,x2)+1/2*ro*h(x1,x2)**2
    

theta = np.linspace(0, 2 * np.pi, 100)
x1_circle = np.sqrt(2) * np.cos(theta)
x2_circle = np.sqrt(2) * np.sin(theta)
z_circle = ff(x1_circle, x2_circle)  # Výpočet hodnot z pro kružnici



x1_vals = np.linspace(-4, 4, 400)
x2_vals = np.linspace(-4, 4, 400)
x1_mesh, x2_mesh = np.meshgrid(x1_vals, x2_vals)

# Vytvoření 3D mřížky hodnot funkce
z_mesh = np.vectorize(ff)(x1_mesh, x2_mesh)

#z2_mesh = np.vectorize(f2)(x1_mesh, x2_mesh)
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
    fig.add_trace(go.Scatter3d(x=[float(x_point[0])], y=[float(x_point[1])], z=[ff(float(x_point[0]), float(x_point[1]))], mode='markers', marker=dict(size=7, color='red'), name=f'Bod{j}'))
    fig.add_trace(go.Scatter3d(x=x1_circle, y=x2_circle, z=z_circle, mode='lines', 
                           line=dict(color='red', width=4), name='Kružnice h(x1, x2) = 0'))
    #fig.add_trace(go.Scatter3d(x=x1_range, y=x2_line, z=z_line, mode='lines', line=dict(color='black', width=7), name='Podmínková přímka'))

    j+=1
# fig.add_trace(go.Scatter3d(x=[x_point2[0]], y=[x_point2[1]], z=[f(x_point2[0], x_point2[1])], mode='markers', marker=dict(size=5, color='blue'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point3[0]], y=[x_point3[1]], z=[f(x_point3[0], x_point3[1])], mode='markers', marker=dict(size=5, color='green'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point4[0]], y=[x_point4[1]], z=[f(x_point4[0], x_point4[1])], mode='markers', marker=dict(size=5, color='black'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point5[0]], y=[x_point5[1]], z=[f(x_point5[0], x_point5[1])], mode='markers', marker=dict(size=5, color='pink'), name='Bod'))
# fig.add_trace(go.Scatter3d(x=[x_point6[0]], y=[x_point6[1]], z=[f(x_point6[0], x_point6[1])], mode='markers', marker=dict(size=5, color='purple'), name='Bod'))
fig.add_trace(go.Scatter3d(x=[float(x[0])], y=[float(x[1])], z=[ff(float(x[0]), float(x[1]))], mode='markers', marker=dict(size=15, color='green'), name=f'Bod{j}'))
fig.add_trace(go.Scatter3d(x=x1_circle, y=x2_circle, z=z_circle, mode='lines', 
                           line=dict(color='black', width=4), name='Kružnice h(x1, x2) = 0'))


# Zobrazení grafu
plot(fig, auto_open=True)




