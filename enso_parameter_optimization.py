import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import welch, detrend
from sklearn.metrics import mean_squared_error

# Load ENSO34 data for comparison
a = np.loadtxt('ENSO34.txt')
ENSO34 = a[2:76, 1:13]
ENSO34_ts = np.reshape(ENSO34, (74*12,))
ENSO34_ts_detrended = detrend(ENSO34_ts)

# Define sampling frequency for monthly data
fs = 12  # Sampling frequency in years^-1

# Compute PSD for ENSO34 data
frequencies_enso, power_spectrum_enso = welch(ENSO34_ts_detrended, fs=fs, nperseg=256)

# Define parameter ranges to test
mu_values = []  # Test different mu values
i = 3.5
while i <= 7.5:
    mu_values.append(i)
    i += 0.1

sigma_values = []  # Test different sigma values
i = 0
while i <= 0.5:
    sigma_values.append(i)
    i += 0.02

# Initialize variables to store results
best_mu = None
best_sigma = None
best_mse = float('inf')  # Initialize with a large value
best_power_spectrum = None
best_frequencies = None  # Store frequencies for the best PSD

# Fixed parameters
dt = 1/30  # Timestep in months (1 day)
N = 74*12*30  # Total number of timesteps (74 years, 12 months, 30 days each)
ad = 0  # Zonal advective feedback parameter
muH = 0  # Hadley cell contribution feedback parameter

# Loop over mu and sigma values
for mu in mu_values:
    for sigma in sigma_values:
        print(f"Testing mu = {mu}, sigma = {sigma}")

        # Allocate arrays
        Tw = np.zeros((N,))  # Western Pacific SST (°C)
        Te = np.zeros((N,))  # Eastern Pacific SST (°C)
        hw = np.zeros((N,))  # Western Pacific thermocline depth anomaly (m)
        he = np.zeros((N,))  # Eastern Pacific thermocline depth anomaly (m)

        # Initial conditions
        Tw[0] = 30
        Te[0] = 24.5
        hw[0] = 40

        # Fixed parameters
        epsT = 1/(150/30)
        r = 1/(300/30)
        bL_alpha = 12.5/mu
        DeltaT = 1
        Tr = 30
        Tr0 = 18
        Tn = 25
        H = 100
        z0 = 75
        hstar = 50
        Hm = 50

        # Initial condition for he
        tau_tilde = -(Tw[0] - Te[0]) - muH*(Tw[0] + Te[0] - 2*Tn)/2 - DeltaT
        he[0] = hw[0] + bL_alpha * mu * tau_tilde

        # Time integration loop
        for i in range(N-1):
            tau_tilde = -(Tw[i] - Te[i]) - muH*(Tw[i] + Te[i] - 2*Tn)/2 - DeltaT
            Tse = Tr - (Tr - Tr0)*(1 - np.tanh((H + he[i] - z0)/hstar))/2
            Mw = -ad * mu * tau_tilde
            if Mw < 0:
                Mw = 0
            Me = -(1 + ad) * mu * tau_tilde
            if Me < 0:
                Me = 0
            dTw = -epsT*(Tw[i] - Tr) + Mw*(Te[i] - Tw[i])
            dTe = -epsT*(Te[i] - Tr) - Me*(Te[i] - Tse)/Hm
            dhw = -r*hw[i] - r*bL_alpha*mu*tau_tilde/2
            Tw[i+1] = Tw[i] + dTw * dt
            Te[i+1] = Te[i] + dTe * dt + sigma * np.random.randn() * np.sqrt(dt)
            hw[i+1] = hw[i] + dhw * dt
            tau_tilde = -(Tw[i+1] - Te[i+1]) - muH*(Tw[i+1] + Te[i+1] - 2*Tn)/2 - DeltaT
            he[i+1] = hw[i+1] + bL_alpha * mu * tau_tilde

        # Downsample simulation data to monthly averages
        Te_monthly = np.mean(Te.reshape((74*12, 30)), axis=1)

        # Detrend the monthly data
        Te_monthly_detrended = detrend(Te_monthly)

        # Compute PSD for simulation data
        frequencies_sim, power_spectrum_sim = welch(Te_monthly_detrended, fs=fs, nperseg=256)

        # Compute MSE between simulation PSD and ENSO34 PSD
        mse = mean_squared_error(power_spectrum_enso, power_spectrum_sim)

        # Update best parameters if current MSE is better
        if mse < best_mse:
            best_mse = mse
            best_mu = mu
            best_sigma = sigma
            best_power_spectrum = power_spectrum_sim
            best_frequencies = frequencies_sim  # Store frequencies for the best PSD

        print(f"MSE = {mse}")

# Print the best parameters
print(f"Best mu = {best_mu}, Best sigma = {best_sigma}, Best MSE = {best_mse}")

# Plot the best PSD compared to ENSO34 PSD
plt.figure(figsize=(12, 8))
plt.semilogx(frequencies_enso, power_spectrum_enso, label='ENSO34 Data', linestyle='--', linewidth=2)
plt.semilogx(best_frequencies, best_power_spectrum, label=f'Simulation (mu={best_mu}, sigma={best_sigma})', linestyle='-', linewidth=2)
plt.xlabel('Frequency (years$^{-1}$)', fontsize=14)
plt.ylabel('PSD (K$^2$ years)', fontsize=14)
plt.title('Best PSD Comparison', fontsize=16)
plt.legend(fontsize=12)
plt.grid(True, which="both", linestyle='--', linewidth=0.5)
plt.tight_layout()
plt.show()