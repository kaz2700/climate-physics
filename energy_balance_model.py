import numpy as np
import matplotlib.pyplot as plt

C = 8.36*10**8
S0 = 1360
alpha = 0.3
A = -367.58
B = 2.09
T0 = (S0/4*(1-alpha)-A)/B
print(T0)
tau0 = C/B
print(tau0)
print(tau0/365*24*3600)

dt = 1*365*24*3600
Nt = 100
time = np.linspace(0, Nt*dt, Nt+1)

T=np.zeros((Nt+1,))
T[0] = 250

for i in range(Nt):
    T[i+1] = T[i]-(T[i]-T0)/tau0*dt

plt.figure()
plt.plot(time/(365*24*3600), T)
plt.show()