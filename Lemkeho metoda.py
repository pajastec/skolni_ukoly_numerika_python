import numpy as np
import pandas as pd


M = np.array([
    [2, 2, -1, 1],
    [2, 2, 2, 1],
    [1, -2, 0, 0],
    [-1, -1,0, 0]
])

q=np.array([-18, 0, 2, 3]).reshape(-1, 1)
#q.reshape(-1, 1)


# M = np.array([
#     [2, -1, 1],
#     [-1, 2, 1],
#     [-1, -1,0]
# ])

# q=np.array([-3, 0, 2]).reshape(-1, 1)


n = M.shape[0]

# Vytvoření rozšířené matice a vektoru
L = np.hstack([np.eye(n), -M, -np.ones((n, 1)),q]) #udělá array těchto částí
b = q.copy()



columns = [f"w{i}" for i in range(1, n+1)] + [f"z{i}" for i in range(1, n+1)] + ["z0"] +["b"]
df = pd.DataFrame(L, columns=columns)
df.index = [f"w{i}" for i in range(1, n+1)]

print(df)
print("")


if (df['b'] > 0).all():
    print("Všechny hodnoty ve sloupci 'b' jsou kladné, takže máme řešení:" )
else:
    min_value = df["b"].min()
    min_index = df["b"].idxmin()
    #print(min_value)
    #print(min_index)
    
    b_value = df.loc[min_index, "b"]
    
    z0_value=df.loc[min_index, "z0"]
    
    
    #m bude číslo kterým budu násobit řádek tabulky df z0_value*u=1 => u=1/z0_value
    m=1/z0_value
    
    
    #vynásobím takovým číslem aby na z0 byla 1
    df.loc[min_index]=df.loc[min_index]*m

    for i in df.index:
        #print(df.loc[i, "z0"])
        if min_index!=i:
            m2=-df.loc[i, "z0"]/df.loc[min_index, "z0"]
            df.loc[i]=m2*df.loc[min_index]+df.loc[i]
            
    min_index_old=min_index
    
    df = df.rename(index={min_index: "z0"})
    
    print(df)
    
    b_z=[]
    for i in df.index:
        if df.loc[i,f"z{min_index_old[1]}"]>0:
    
            b_z.append(df.loc[i,"b"]/df.loc[i,f"z{min_index_old[1]}"])
        else: b_z.append(np.nan)
    
    print(b_z)
        
    min_index=df.index[b_z.index(min(b_z))]
    

    while "z0" in df.index:
        z_value=df.loc[min_index, f"z{min_index_old[1]}"]
        
        
        #m bude číslo kterým budu násobit řádek tabulky df z0_value*u=1 => u=1/z0_value
        m=1/z_value
        
        
        #vynásobím takovým číslem aby na z0 byla 1
        df.loc[min_index]=df.loc[min_index]*m
        
        
        
        for i in df.index:
            #print(df.loc[i, "z0"])
            if min_index!=i:
                m2=-df.loc[i, f"z{min_index_old[1]}"]/df.loc[min_index, f"z{min_index_old[1]}"]
                df.loc[i]=m2*df.loc[min_index]+df.loc[i]
                
        df = df.rename(index={min_index: f"z{min_index_old[1]}"})    
        min_index_old=min_index
    
        print(df)
        print("")
        
        b_z=[]
        for i in df.index:
            if df.loc[i,f"z{min_index_old[1]}"]>0:
        
                b_z.append(df.loc[i,"b"]/df.loc[i,f"z{min_index_old[1]}"])
            else: b_z.append(np.nan)
        
            
        min_index=df.index[b_z.index(min(b_z))]





