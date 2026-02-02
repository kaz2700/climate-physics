import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import welch

##################### start loading ENSO data #####################

# load the data from a text file
a=np.loadtxt('ENSO34.txt')

# in the ENSO data the first rows are “missing values”, and the first column is the calendar years
# so we trim the matrix. We end up with a matrix with 74 rows (the years) and 12 columns (the months)
ENSO34=np.zeros((74,12))
ENSO34[:,:]=a[2:76,1:13]

# define an array long like the total number of months, and use reshape to fill it with the data from the matrix
ENSO34_ts=np.zeros((74*12,))
ENSO34_ts=np.reshape(ENSO34,(74*12,))

##################### end loading ENSO data #####################


##################### start calculating the spectrum #####################

# define the sampling frequency of the data. ENSO data are monthly, so if we want the frequencies
# in years, we have to put 12 (our data have 12 data points per the chosen unit time of 1 year). If we 
# wanted the frequency in months, we would have taken fs=1. If in days, fs=1/30, and so on.
# Pay attention to this when you will compute the spectrum from the Jin model, because in the script I 
# set the time step as 1 day!

fs = 12  

# compute the spectrum and the corresponding frequency. nperseg determines the number of values of the # frequency and spectrum arrays (the size of the arrays will be nperseg/2+1). Try to change it: if you take it  # too large the spectrum will be too sparse and noisy, too small and it will be very low resolution. 

ENSO34_ts_frequency, ENSO34_ts_psd = welch(ENSO34_ts, fs, nperseg=256)

# plot the spectrum as a function of the frequency 

plt.figure()
plt.semilogx(ENSO34_ts_frequency, ENSO34_ts_psd)
plt.xlabel('Frequency ($years^{-1}$)')
plt.ylabel('PSD ($K^2 years$)')               
plt.tight_layout()
plt.show()

# plot the spectrum as a function of the period (inverse of the frequency)

plt.figure()
plt.semilogx(1/ENSO34_ts_frequency, ENSO34_ts_psd)
plt.xlabel('Period ($years$)')
plt.ylabel('PSD ($K^2 years$)')
plt.tight_layout()
plt.show()