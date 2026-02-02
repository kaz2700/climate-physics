import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import welch, detrend


################################ start part to change for the project ################################


# define timestep and length of the simulation. In the physical parameters of the model time is expressed in months, 
# so if you change the value of the timestep remember that the number will be in months!

dt=1/30           # standard timestep 1 day (1/30 months)
N=74*12*30        # length of the simulation in number of timesteps. The time length will be N*dt months

# allocate the arrays for the variables of the model 

Tw=np.zeros((N,))       # western Pacific sea surface temperature, in Celsius degrees
Te=np.zeros((N,))        # eastern Pacific sea surface temperature in Celsius degrees
hw=np.zeros((N,))       # western Pacific thermocline depth anomaly, in meters
he=np.zeros((N,))       # eastern Pacific thermocline depth anomaly, in meters

# define the initial conditions. Note that he[0] is not defined because it is determined automatically from hw[0]

Tw[0]=30
Te[0]=24.5
hw[0]=40

# parameters that regulate the feedbacks and the noise. These are the parameters to change to do the project.

mu=6.9 # global Bjerknes feedback parameter
ad=0     # zonal advective feedback parameter
muH=0   # Hadley cell contribution feedback parameter
sigma=0.16  # standard deviation of the noise. For sigma=0 the model is deterministic.


################################ end part to change for the project ################################


# fixed parameters. Do not change them unless you want to try something extra (maybe increase the temperatures to simulate global warming?)

epsT=1/(150/30)
r=1/(300/30)
bL_alpha=12.5/mu      # this is a bit weird, this parameter does not have a fixed value but changes with mu
DeltaT=1
Tr=30
Tr0=18
Tn=25
H=100
z0=75
hstar=50
Hm=50

# define the initial condition for he

tau_tilde=-(Tw[0]-Te[0])-muH*(Tw[0]+Te[0]-2*Tn)/2-DeltaT
he[0]=hw[0]+bL_alpha*mu*tau_tilde

# loop for single time integration

for i in range(N-1):
    
    # modified wind stress (this line is actually redundant but it’s kept for clarity)
    tau_tilde=-(Tw[i]-Te[i])-muH*(Tw[i]+Te[i]-2*Tn)/2-DeltaT 
    
    # Eastern Pacific subsurface temperature   
    Tse=Tr-(Tr-Tr0)*(1-np.tanh((H+he[i]-z0)/hstar))/2
    
    # zonal advection
    Mw=-ad*mu*tau_tilde
    if Mw<0: Mw=0

    # upwelling
    Me=-(1+ad)*mu*tau_tilde
    if Me<0: Me=0

    # right hand side of Tw, Te and hw equations
    dTw=-epsT*(Tw[i]-Tr)+Mw*(Te[i]-Tw[i])
    dTe=-epsT*(Te[i]-Tr)-Me*(Te[i]-Tse)/Hm
    dhw=-r*hw[i]-r*bL_alpha*mu*tau_tilde/2
    
    # compute updated variables
    Tw[i+1]=Tw[i]+dTw*dt
    Te[i+1]=Te[i]+dTe*dt+sigma*np.random.randn()*np.sqrt(dt)
    hw[i+1]=hw[i]+dhw*dt

    # compute updated tau_tilde and updated he
    tau_tilde=-(Tw[i+1]-Te[i+1])-muH*(Tw[i+1]+Te[i+1]-2*Tn)/2-DeltaT 
    he[i+1]=hw[i+1]+bL_alpha*mu*tau_tilde
    
#plt.figure(figsize=(14, 8))
#plt.subplot(2, 1, 1)
#plt.plot(np.arange(N) * dt, Tw, label="Tw (°C)")
#plt.plot(np.arange(N) * dt, Te, label="Te (°C)")
#plt.xlabel("Time (months)")
#plt.ylabel("Temperature (°C)")
#plt.title("Sea Surface Temperatures")
#plt.legend()

#plt.subplot(2, 1, 2)
#plt.plot(np.arange(N) * dt, hw, label="hw (m)")
#plt.plot(np.arange(N) * dt, he, label="he (m)")
#plt.xlabel("Time (months)")
#plt.ylabel("Thermocline Depth Anomaly (m)")
#plt.title("Thermocline Depth Anomalies")
#plt.legend()
#plt.tight_layout()
#plt.show()

# Spectral Analysis

# Downsample the simulation data to monthly averages
Te_monthly = np.mean(Te.reshape((74*12, 30)), axis=1)

# Detrend the monthly data
Te_monthly_detrended = detrend(Te_monthly)

# Set sampling frequency for monthly data
fs = 12  # Sampling frequency in years^-1

# Compute the power spectral density using Welch's method
frequencies, power_spectrum = welch(Te_monthly_detrended, fs=fs, nperseg=256)

# Plot the PSD
plt.figure(figsize=(10, 6))
plt.semilogx(frequencies, power_spectrum, label="Te Spectrum (Simulation)")
plt.xlabel('Frequency (years$^{-1}$)')
plt.ylabel('PSD (K$^2$ years)')
plt.title("Power Spectrum of Eastern Pacific SST (Te)")
plt.legend()
plt.grid()
plt.tight_layout()
plt.show()