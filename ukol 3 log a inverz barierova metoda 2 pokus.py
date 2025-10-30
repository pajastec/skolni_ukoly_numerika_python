import numpy as np
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from plotly.offline import plot
#from scipy.optimize import minimize
import scipy.optimize


import warnings

# Ignorování specifického typu varování
warnings.filterwarnings('ignore', category=RuntimeWarning)


def draw_plot(x0="",k="",mi=""):
    # Defining the function f(x) = x + 3

    def f(x):
    
        return x + 3
    
    def g1(x):
        return 2*x - 1 #>=0
    


    
    L_o_I="I"

    if L_o_I=="L":

        
        def B(x):
            return -np.log(g1(x))
        
        def fi(x):
            return f(x)+mi*B(x)
        
        def g_fi(x):
            return np.array([1-mi*2/(2*x-1)*2])

    elif L_o_I=="I":
            ###inverzni
            #na podil

            def B(x):
                return 1/(2*x - 1)
            
            def fi(x):
                return f(x)+mi*B(x)
            
            def g_fi(x):
                return np.array([1-mi*2/((2*x-1)**2)])
            
    
    
    
    
    # Range of x values where the constraint 2x - 1 >= 0 is satisfied (x >= 0.5)
    x = np.linspace(0.5, 5, 100)  # Using an upper limit of 5 for illustration
    #x = np.linspace(-3, 5, 100) 
    # Calculating y values for the function
    y = fi(x)
    
    
    # Creating the plot
    plt.plot(x, y, label='f(x) = x + 3')
    plt.scatter(x0, f(x0), color='red')  # Adding scatter points

    plt.xlabel('x')
    plt.ylabel('f(x)')
    plt.title(f'Cyklus {k}')
    plt.axvline(x=0.5, color='gray', linestyle='--', label='podmínka (x = 0.5)')
    #plt.legend()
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
    if x>-tol: return 1/x 
    else: return np.inf





def f(x):
    return x + 3

def g1(x):
    return 2*x - 1 #>=0


    

###logritmicka
#log
L_o_I="I"

if L_o_I=="L":
    epsilon=1e-9
    mi=1/10
    
    def B(x):
        return -mujlog(g1(x))
    
    def fi(x):
        return f(x)+mi*B(x)
    
    def g_fi(x):
        return np.array([1-mi*podil(2*x-1)])

elif L_o_I=="I":
        ###inverzni
        #na podil
        epsilon=1e-9
        mi=1/10
        def B(x):
            return podil(g1(x))
        
        def fi(x):
            return f(x)+mi*B(x)
        
        def g_fi(x):
            return np.array([abs(1-mi*2*podil((2*x-1)**2))])






itmax=20


###inv
#epsilon=2.5e-7


x0=np.array([4])    














#def barierova_log_penalizace(fi,g_fi,x0,epsilon,tol, itmax,mi):    

x=x0
x_vec=[]
x_vec.append(x0)

#k=0
#draw_plot(x, k,mi) 

tol=1e-3
for k in range(itmax):
    print("#############################")
    print(f"CYKLUS {k}")
    
    #draw_plot(x, k,mi) 


# Running the optimization
    #res = scipy.optimize.minimize(fi, x)
    #x_gold=golden(fi, 0.5, 10, tol, 10000)
    #x=x_gold
    #x_min = scipy.optimize.minimize(lambda x: fi(x), x).x
    x_min = scipy.optimize.minimize(fi, x,method="CG",tol=epsilon).x 
    #x = res.x
    #x=np.round(x,5)

    print("x",x,"epsilon",epsilon,"grad norm",np.linalg.norm(g_fi(x)))
    draw_plot(x, k,mi) 
    if np.linalg.norm(x-x_min)<tol:
        print(f"řešení je {x}")
        break
    else:
        x=x_min
        x_vec.append(x)
        if np.linalg.norm(g_fi(x))<=epsilon:
            print(f"došli jsme k optimálnímu řešení {x}")
            draw_plot(x, k,mi) 
            break
            #return x,x_vec
        else:
            mi=mi/10
            epsilon=epsilon/10
        

#x,x_vec = barierova_log_penalizace(fi,g_fi,x0,epsilon,tol, itmax,mi)











