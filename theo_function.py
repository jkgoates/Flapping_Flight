import numpy as np
import scipy as sp
from scipy.special import jn as j
from scipy.special import yn as y
import matplotlib.pyplot as plt

def theo_func(k):

    F = (j(1,k)*(j(1,k) + y(0,k)) + y(1,k)*(y(1,k) - j(0,k)))/((j(1,k) + y(0,k))**2 + (y(1,k) - j(0,k))**2)
    G = -(y(1,k)*y(0,k) + j(1,k)*j(0,k))/((j(1,k) + y(0,k))**2 + (y(1,k) - j(0,k))**2)

    return F, G

def phillips_func(omega_hat_x, omega_hat_y, alpha_hat_y):

    # Phillips coefficients
    A_15 = 97.29135
    A_14 = -43.97278
    A_13 = -17.06888
    A_12 = 9.97222

    A_23 = 0.546031
    A_22 = -1.041703
    A_21 = 0.961984
    A_20 = 0.108206

    A_30 = 0.587284
    A_31 = 0.804087
    A_32 = 2.611038

    T_A1 = 0.332091
    T_A2 = 0.728294

    B_15 = -544.4944
    B_14 = 49.2633
    B_13 = 109.3024
    B_12 = -26.2319

    B_23 = -14.76825
    B_22 = 11.25173
    B_21 = -2.75989
    B_20 = -0.05111

    B_30 = -0.265167

    T_B1 = 0.226322
    T_B2 = 0.300902

    if (omega_hat_x <= T_A1):
        A_0 = A_15*omega_hat_x**5 + A_14*omega_hat_x**4 +A_13*omega_hat_x**3 + A_12*omega_hat_x**2
    elif (omega_hat_x <= T_A2):
        A_0 = A_23*omega_hat_x**3 + A_22*omega_hat_x**2 +A_21*omega_hat_x + A_20
    else:
        A_0 = A_30 - A_31*np.exp(-A_32*omega_hat_x)

    if (omega_hat_x <= T_B1):
        B_0 = B_15*omega_hat_x**5 + B_14*omega_hat_x**4 +B_13*omega_hat_x**3 + B_12*omega_hat_x**2
    elif (omega_hat_x <= T_B2):
        B_0 = B_23*omega_hat_x**3 + B_22*omega_hat_x**2 +B_21*omega_hat_x + B_20
    else:
        B_0 = B_30

    return A_0, B_0



if __name__ == '__main__':
    inv_k = np.linspace(1e-12,40,100)
    k = 1/inv_k

    F, G = theo_func(k)

    omega_hat_x = np.linspace(0,1,100)
    A = np.zeros_like(omega_hat_x)
    B = np.zeros_like(omega_hat_x)
    for i in range(len(omega_hat_x)):
        A[i], B[i] = phillips_func(omega_hat_x[i], 0, 0)


    plt.figure()
    plt.plot(inv_k,F)
    plt.plot(inv_k,-G)
    plt.show()
    plt.close()

    plt.figure()
    plt.plot(omega_hat_x, A)
    plt.plot(omega_hat_x, B)
    plt.show()
    plt.close()
