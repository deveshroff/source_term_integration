import numpy as np
import sympy as sp

#Simpson's 1/3 Method
def quadratic(f,x_o,x_n, theta, phi, m):
  N = 2*m + 1
  x = np.linspace(x_o,x_n,N)
  h = x[1] - x[0]
  return (h*(f(x[0], theta, phi) + f(x[-1], theta, phi) + 4*np.sum(f(x[1:-1:2], theta, phi)) + 2*np.sum(f(x[2:-1:2], theta, phi)))/3)

rho = 2
p = 0.01
b = 1
h = 1 + ((4/3)/(1/3))*(p/rho)
p_tot = p + (b**2)/2
v1 = 0.1 #convention vi is v upper index i, v_i is v lower index i
v2 = 0.1
v3 = 0.1

#r, theta, phi, a = sp.symbols('r theta phi a')

def sigma(r,theta,phi):
  return r**2 + a**2 * np.cos(theta)**2

def summation(r,theta,phi):
  return r**2 + a**2 - 2*r

def alpha(r, theta, phi):
  return np.sqrt(sigma(r,theta,phi)*summation(r,theta,phi)/((r**2 + a**2)*sigma(r,theta,phi) + 2*r*(a**2)*(np.sin(theta)**2)))

def beta(r, theta, phi):
  return -2*a*r/((r**2 + a**2)*sigma(r,theta,phi) + 2*r*(a**2)*(np.sin(theta)**2))

def Y_11(r, theta, phi):
  return (r**2 + a**2 * np.cos(theta)**2)/(r**2 - 2*r + a**2)

def Y_22(r, theta, phi):
  return sigma(r, theta, phi)

def Y_33(r, theta, phi):
  return (r**2 + a**2 + (2*r*(a**2)*(np.sin(theta)**2)/sigma(r, theta, phi))) * np.sin(theta)**2

def Y11(r, theta, phi):
  return 1/Y_11(r,theta,phi)

def Y22(r, theta, phi):
  return 1/Y_22(r,theta,phi)

def Y33(r, theta, phi):
  return 1/Y_33(r,theta,phi) - (beta(r,theta,phi)**2)/(alpha(r,theta,phi)**2)

def v_1(r, theta, phi):
  return v1*Y_11(r,theta,phi)

def v_2(r, theta, phi):
  return v2*Y_22(r,theta,phi)

def v_3(r, theta, phi):
  return v3*Y_33(r,theta,phi)

def S_1(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  return rho * h * gamma**2 * v_1(r, theta, phi)

def S_2(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  return rho * h * gamma**2 * v_2(r, theta, phi)

def S_3(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  return rho * h * gamma**2 * v_3(r, theta, phi)

def S1(r,theta,phi):
  return Y11(r,theta,phi)*S_1(r,theta,phi)

def S2(r,theta,phi):
  return Y22(r,theta,phi)*S_2(r,theta,phi)

def S3(r,theta,phi):
  return Y33(r,theta,phi)*S_3(r,theta,phi)

def W11(r,theta,phi):
  return S1(r,theta,phi)*v1 + p_tot*Y11(r,theta,phi)

def W13(r,theta,phi):
  return S1(r,theta,phi)*v3 

def W22(r,theta,phi):
  return S2(r,theta,phi)*v2 + p_tot*Y22(r,theta,phi)

def W23(r,theta,phi):
  return S2(r,theta,phi)*v3

def W33(r,theta,phi):
  return S3(r,theta,phi)*v3 + p_tot*Y33(r,theta,phi)

def W1_3(r,theta,phi):
  return Y_33(r,theta,phi)*W13(r,theta,phi)

def W2_3(r,theta,phi):
  return Y_33(r,theta,phi)*W23(r,theta,phi)

def W3_3(r,theta,phi):
  return Y_33(r,theta,phi)*W33(r,theta,phi)

#gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
#U = rho*h*(gamma**2) - p

def del_1_gamma_11(r, theta, phi):
  SIG = sigma(r,theta,phi)
  SUMM = summation(r,theta,phi)
  return 2*r/(SUMM) + (2 - 2*r)*(SIG)/(SUMM)**2

def del_1_gamma_22(r,theta,phi):
  return 2*r

def del_1_gamma_33(r,theta,phi):
  SIG = sigma(r,theta,phi)
  
  return (-4*a**2*r**2*np.sin(theta)**2/(SIG)**2 + 2*a**2*np.sin(theta)**2/(SIG) + 2*r)*np.sin(theta)**2

def del_2_gamma_11(r, theta, phi):

  SUMM = summation(r,theta,phi)
  
  return -a**2*np.sin(2*theta)/(SUMM)

def del_2_gamma_22(r,theta,phi):
  return -a**2*np.sin(2*theta)

def del_2_gamma_33(r,theta,phi):
  SIG = sigma(r,theta,phi)

  return (4*a**4*r*np.sin(theta)**3*np.cos(theta)/(SIG)**2 + 2*a**2*r*np.sin(2*theta)/(SIG))*np.sin(theta)**2 + 2*(Y_33(r,theta,phi)/np.sin(theta))*np.cos(theta)

def del_1_beta(r,theta,phi):
  SIG = sigma(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)
  return -2*a*r*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 2*r*(SIG))/(f)**2 - 2*a/(f)

def del_2_beta(r,theta,phi):
  SIG = sigma(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)
  return -2*a*r*(-4*a**2*r*np.sin(theta)*np.cos(theta) + 2*a**2*(a**2 + r**2)*np.sin(theta)*np.cos(theta))/(f)**2

def del_1_alpha(r,theta,phi):
  SIG = sigma(r,theta,phi)
  SUMM = summation(r,theta,phi)
  ALPHA = alpha(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)
  return ALPHA*(f)*(r*(SUMM)/(f) + (2*r - 2)*(SIG)/(2*(f)) + (SIG)*(SUMM)*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 2*r*(SIG))/(2*(f)**2))/((SIG)*(SUMM))

def del_2_alpha(r,theta,phi):
  SIG = sigma(r,theta,phi)
  SUMM = summation(r,theta,phi)
  ALPHA = alpha(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)
  return ALPHA*(f)*(-a**2*(SUMM)*np.sin(theta)*np.cos(theta)/(f) + (SIG)*(-2*a**2*r*np.sin(2*theta) + a**2*(a**2 + r**2)*np.sin(2*theta))*(SUMM)/(2*(f)**2))/((SIG)*(SUMM))
'''  
S_2_1 = 0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*sp.diff(Y_11(r, theta, phi), r) + W22(r,theta,phi)*sp.diff(Y_22(r, theta, phi), r)
         + W33(r,theta,phi)*sp.diff(Y_33(r, theta, phi), r)) + S_3(r,theta,phi)*sp.diff(beta(r,theta,phi), r) - U*sp.diff(alpha(r,theta,phi), r)

S_2_2 = 0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*sp.diff(Y_11(r, theta, phi), theta) + W22(r,theta,phi)*sp.diff(Y_22(r, theta, phi), theta)
         + W33(r,theta,phi)*sp.diff(Y_33(r, theta, phi), theta)) + S_3(r,theta,phi)*sp.diff(beta(r,theta,phi), theta) - U*sp.diff(alpha(r,theta,phi), theta)

S_2_3 = 0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*sp.diff(Y_11(r, theta, phi), phi) + W22(r,theta,phi)*sp.diff(Y_22(r, theta, phi), phi)
         + W33(r,theta,phi)*sp.diff(Y_33(r, theta, phi), phi)) + S_3(r,theta,phi)*sp.diff(beta(r,theta,phi), phi) - U*sp.diff(alpha(r,theta,phi), phi)


S_3_1 = W1_3(r,theta,phi)*sp.diff(beta(r,theta,phi), r) - S1(r,theta,phi)*sp.diff(alpha(r,theta,phi), r)

S_3_2 = W2_3(r,theta,phi)*sp.diff(beta(r,theta,phi), theta) - S2(r,theta,phi)*sp.diff(alpha(r,theta,phi), theta)

S_3_3 = 0.5*(W11(r,theta,phi)*beta(r, theta, phi)*sp.diff(Y_11(r,theta,phi), phi) + W22(r,theta,phi)*beta(r, theta, phi)*sp.diff(Y_22(r,theta,phi), phi) 
        + W33(r,theta,phi)*beta(r, theta, phi)*sp.diff(Y_33(r,theta,phi), phi)) + W3_3(r,theta,phi)*sp.diff(beta(r,theta,phi), phi) - S3(r,theta,phi)*sp.diff(alpha(r,theta,phi), phi)

S_tau = S_3_1 + S_3_2 + S_3_3

S = np.array([[0, 0, 0],
              [S_2_1,S_2_2,S_2_3],
              [S_tau,0,0],
              [0, 0, 0]])
print(S_tau)'''

def S_2_1(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  U = rho*h*(gamma**2) - p
  return (0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*del_1_gamma_11(r,theta,phi) + W22(r,theta,phi)*del_1_gamma_22(r,theta,phi) 
    + W33(r,theta,phi)*del_1_gamma_33(r,theta,phi)) + S_3(r,theta,phi)*del_1_beta(r,theta,phi) - U*del_1_alpha(r,theta,phi))

def S_2_1_sympy(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  U = rho*h*(gamma**2) - p
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(sigma(r,theta,phi))
  return (-np.sqrt((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*
    (a**2*np.cos(theta)**2 + r**2)))*(-0.01 + 2.04/(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 
    + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*
    np.sin(theta)**2 + 1))*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))*(r*(a**2 + r**2 - 2*r)
    /(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2)) + (2*r - 2)*(a**2*np.cos(theta)**2 + r**2)/
    (2*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))) + (a**2*np.cos(theta)**2 + r**2)*
    (a**2 + r**2 - 2*r)*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 2*r*(a**2*np.cos(theta)**2 + r**2))/(2*(2*a**2*r
    *np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2))/((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r))
    + 0.5*np.sqrt((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 
    + r**2)))*(2*r*(0.204*(0.1*a**2*np.cos(theta)**2 + 0.1*r**2)/((a**2*np.cos(theta)**2 + r**2)*(-0.01*a**2*np.cos(theta)**2 
    - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2
    /(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1)) + 0.51/(a**2*np.cos(theta)**2 + r**2)) + 
    (2*r/(a**2 + r**2 - 2*r) + (2 - 2*r)*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r)**2)*(0.0204/
    (-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 
    0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1) + 0.51*
    (a**2 + r**2 - 2*r)/(a**2*np.cos(theta)**2 + r**2)) + (-4*a**2*r**2*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2)**2 
    + 2*a**2*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + 2*r)*(-2.04*a**2*r**2/((a**2*np.cos(theta)**2 + r**2)*
    (2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))*(a**2 + r**2 - 2*r)) + 
    0.0204*(-4*a**2*r**2/((a**2*np.cos(theta)**2 + r**2)*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 
    + r**2))*(a**2 + r**2 - 2*r)) + 1/((2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2))
    *(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2/(-0.01*a**2*np.cos(theta)**2 -
    0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 
    + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1) + 0.51/((2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)
    *np.sin(theta)**2))*np.sin(theta)**2) + 0.204*(-2*a*r*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 2*r*(a**2*np.cos(theta)**2 
    + r**2))/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2 - 2*a/(2*a**2*r*np.sin(theta)**2 
    + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2)))*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)
    *np.sin(theta)**2/(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) 
    - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1))

def S_2_2(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  U = rho*h*(gamma**2) - p
  return (0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*del_2_gamma_11(r,theta,phi) + W22(r,theta,phi)*del_2_gamma_22(r,theta,phi) 
    + W33(r,theta,phi)*del_2_gamma_33(r,theta,phi)) + S_3(r,theta,phi)*del_2_beta(r,theta,phi) - U*del_2_alpha(r,theta,phi))

def S_2_2_sympy(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  U = rho*h*(gamma**2) - p
  return (-0.408*a*r*(-4*a**2*r*np.sin(theta)*np.cos(theta) + 2*a**2*(a**2 + r**2)*np.sin(theta)*np.cos(theta))*
  (2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2/((2*a**2*r*np.sin(theta)**2 
  + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2*(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 
  + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 
  + 1)) - np.sqrt((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*
  (a**2*np.cos(theta)**2 + r**2)))*(-0.01 + 2.04/(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)
  /(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1))
  *(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))*(-a**2*(a**2 + r**2 - 2*r)*np.sin(theta)*np.cos(theta)
  /(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2)) + (a**2*np.cos(theta)**2 + r**2)*(-4*a**2*r*np.sin(theta)
  *np.cos(theta) + 2*a**2*(a**2 + r**2)*np.sin(theta)*np.cos(theta))*(a**2 + r**2 - 2*r)/(2*(2*a**2*r*np.sin(theta)**2 + 
  (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2))/((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)) + 
  0.5*np.sqrt((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2
  + r**2)))*(-2*a**2*(0.204*(0.1*a**2*np.cos(theta)**2 + 0.1*r**2)/((a**2*np.cos(theta)**2 + r**2)*(-0.01*a**2*np.cos(theta)**2 
  - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 
  + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1)) + 0.51/(a**2*np.cos(theta)**2 + r**2))*np.sin(theta)*np.cos(theta) - 
  2*a**2*(0.0204/(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) 
  - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1) + 0.51*
  (a**2 + r**2 - 2*r)/(a**2*np.cos(theta)**2 + r**2))*np.sin(theta)*np.cos(theta)/(a**2 + r**2 - 2*r) + 
  ((4*a**4*r*np.sin(theta)**3*np.cos(theta)/(a**2*np.cos(theta)**2 + r**2)**2 + 4*a**2*r*np.sin(theta)*np.cos(theta)/
  (a**2*np.cos(theta)**2 + r**2))*np.sin(theta)**2 + 2*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)
  *np.sin(theta)*np.cos(theta))*(-2.04*a**2*r**2/((a**2*np.cos(theta)**2 + r**2)*(2*a**2*r*np.sin(theta)**2 + 
  (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))*(a**2 + r**2 - 2*r)) + 0.0204*(-4*a**2*r**2/((a**2*np.cos(theta)**2 + r**2)
  *(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))*(a**2 + r**2 - 2*r)) + 
  1/((2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2))*(2*a**2*r*np.sin(theta)**2
  /(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2/(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 
  0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) 
  + a**2 + r**2)*np.sin(theta)**2 + 1) + 0.51/((2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*
  np.sin(theta)**2))))

def S_tau(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  U = rho*h*(gamma**2) - p
  j_1 = W1_3(r,theta,phi)*del_1_beta(r,theta,phi) - S1(r,theta,phi)*del_1_alpha(r,theta,phi)
  j_2 = W2_3(r,theta,phi)*del_2_beta(r,theta,phi) - S2(r,theta,phi)*del_2_alpha(r,theta,phi)
  S_tau = j_1 + j_2 

  return S_tau

def S_tau_sympy(r, theta, phi):
  gamma = 1/np.sqrt(1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3)
  U = rho*h*(gamma**2) - p
  return (-0.408*a*r*(0.1*a**2*np.cos(theta)**2 + 0.1*r**2)*(-4*a**2*r*np.sin(theta)*np.cos(theta) + 2*a**2*(a**2 + r**2)
  *np.sin(theta)*np.cos(theta))*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2/
  ((a**2*np.cos(theta)**2 + r**2)*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2*
  (-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 
  0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1)) - 
  2.04*np.sqrt((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)
  *(a**2*np.cos(theta)**2 + r**2)))*(0.1*a**2*np.cos(theta)**2 + 0.1*r**2)*(2*a**2*r*np.sin(theta)**2 + 
  (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))*(-a**2*(a**2 + r**2 - 2*r)*np.sin(theta)*np.cos(theta)/(2*a**2*r*np.sin(theta)**2 
  + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2)) + (a**2*np.cos(theta)**2 + r**2)*(-4*a**2*r*np.sin(theta)*np.cos(theta) + 
  2*a**2*(a**2 + r**2)*np.sin(theta)*np.cos(theta))*(a**2 + r**2 - 2*r)/(2*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*
  (a**2*np.cos(theta)**2 + r**2))**2))/((a**2*np.cos(theta)**2 + r**2)**2*(a**2 + r**2 - 2*r)*(-0.01*a**2*np.cos(theta)**2 
  - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 
  + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1)) - 0.204*np.sqrt((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)/
  (2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2)))*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*
  (a**2*np.cos(theta)**2 + r**2))*(r*(a**2 + r**2 - 2*r)/(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 
  + r**2)) + (2*r - 2)*(a**2*np.cos(theta)**2 + r**2)/(2*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 
  + r**2))) + (a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 
  2*r*(a**2*np.cos(theta)**2 + r**2))/(2*(2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2))
  /((a**2*np.cos(theta)**2 + r**2)*(a**2 + r**2 - 2*r)*(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 
  + r**2)/(a**2 + r**2 - 2*r) - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 
  + 1)) + 0.0204*(-2*a*r*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 2*r*(a**2*np.cos(theta)**2 + r**2))/
  (2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2))**2 - 2*a/(2*a**2*r*np.sin(theta)**2 + 
  (a**2 + r**2)*(a**2*np.cos(theta)**2 + r**2)))*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + 
  r**2)*np.sin(theta)**2/(-0.01*a**2*np.cos(theta)**2 - 0.01*r**2 - 0.01*(a**2*np.cos(theta)**2 + r**2)/(a**2 + r**2 - 2*r) 
  - 0.01*(2*a**2*r*np.sin(theta)**2/(a**2*np.cos(theta)**2 + r**2) + a**2 + r**2)*np.sin(theta)**2 + 1))

a = 0.5 #spin parameter of blackhole (0 - 1)

print(f"Difference in S_2_1 --> {S_2_1_sympy(2, np.pi/4, np.pi/4) - S_2_1(2, np.pi/4, np.pi/4)}")
print(f"Difference in S_2_2 --> {S_2_2_sympy(2, np.pi/4, np.pi/4) - S_2_2(2, np.pi/4, np.pi/4)}")
print(f"Difference in S_tau --> {S_tau_sympy(2, np.pi/4, np.pi/4) - S_tau(2, np.pi/4, np.pi/4)}")
