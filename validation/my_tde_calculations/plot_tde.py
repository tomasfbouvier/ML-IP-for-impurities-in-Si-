import seaborn as sns
import pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import CloughTocher2DInterpolator as CT
import numpy as np
import matplotlib as mpl

header = ["polar", "azimuth", "tde"]

df = pd.read_csv('results_tde_SW.txt', names=['polar', 'azimuth','tde'], header=None, sep=' ')
rng = np.random.default_rng()


x = df['polar'].to_numpy()# - np.pi/4#*180/np.pi
y = df['azimuth'].to_numpy()#*180/np.pi
z = df['tde'].to_numpy()

X = np.linspace(min(x), max(x), 200)
Y = np.linspace(min(y), max(y), 200)

X, Y = np.meshgrid(X, Y)  # 2D grid for interpolation
interp = CT(list(zip(x, y)), z, rescale=True)
Z = interp(X, Y)
"""
for i in range(len(Z)):
    for j in range(len(Z[i])):
        if Z[i][j] > 40:
            Z[i][j] = 40
        elif Z[i][j] < 10:
            Z[i][j] = 10
"""
#print("max tde: ", max(Z))
fig, ax = plt.subplots(subplot_kw={'projection': 'polar'})
mesh=ax.pcolormesh(X, Y, Z, shading='auto', cmap='inferno')
ax.set_thetamin(0)
ax.set_thetamax(45)

#ax.contour(X, Y, Z, cmap='inferno')
#ax.scatter(x[-1], y[-1])# label="input point")
plt.tight_layout()
fig.colorbar(mesh, ax=ax)#  norm=mpl.colors.Normalize(vmin=5, vmax=15))
plt.show()


I = 0; J = 0; I2 =0
for i in range(len(x)):
    for j in range(len(y)):
        I += z[i]*np.sin(x[i])
        I2 += z[i]**2*np.sin(x[i])
        J += np.sin(x[i])
print("mean tde: ",  I/J)
print("stderr tde: ", np.sqrt(I2/J - (I/J)**2)/np.sqrt(len(x)))
"""
I=0
for i, row in df.iterrows():
    I+=row['tde']*np.sin(row['polar'])
"""
