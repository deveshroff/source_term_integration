import numpy as np

rho =  1000 #2e-3 #1000
p =  100 #2e-6 #put constraint so speed of sound doesnt exceed c
b = 2 #magnetic field strength
h = 1 + ((4/3)/(1/3))*(p/rho)

sound_speed = np.sqrt((4/3)*p/(rho*h)) #0.3 - 0.4
if sound_speed >= 1:
  raise ValueError("Speed of sound exceeded 1!")
print(f"Speed of sound = {sound_speed:3f}")

p_tot = p + (b**2)/2
v1 = 0.1 #7e-3 #convention vi is v upper index i, v_i is v lower index i
v2 = 0.1
v3 = 0.1
a = -0.95 #spin parameter of blackhole (0 - 1)

r_horizon = 1 + np.sqrt(1 - a**2) #r = M + root(M**2 - a**2)
print(f"R_horizon = {r_horizon:.3f}")
r_i = r_horizon + 0.1
r_f = r_i + 0.2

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
  root_term = 1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3
  gamma = 1/np.sqrt(root_term)
  return rho * h * gamma**2 * v_1(r, theta, phi)

def S_2(r, theta, phi):
  root_term = 1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3
  gamma = 1/np.sqrt(root_term)
  return rho * h * gamma**2 * v_2(r, theta, phi)
  

def S_3(r, theta, phi):
  root_term = 1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3
  gamma = 1/np.sqrt(root_term)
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

  return ((2*a**2*r*np.sin(2*theta)/(SIG))*(a**2*np.sin(theta)**2/(SIG) + 1)*np.sin(theta)**2 
          + 2*(Y_33(r,theta,phi)/np.sin(theta))*np.cos(theta))

def del_1_beta(r,theta,phi):
  SIG = sigma(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)

  return -2*a*r*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) - 2*r*(SIG))/(f)**2 - 2*a/(f)

def del_2_beta(r,theta,phi):
  SIG = sigma(r,theta,phi)
  SUMM = summation(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)

  return -2*r*a**3*np.sin(2*theta)*(SUMM)/(f)**2

def del_1_alpha(r,theta,phi):
  SIG = sigma(r,theta,phi)
  SUMM = summation(r,theta,phi)
  ALPHA = alpha(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)

  return (ALPHA*(r*(SUMM) + (2*r - 2)*(SIG)/(2) + (SIG)*(SUMM)*(-2*a**2*np.sin(theta)**2 - 2*r*(a**2 + r**2) 
          - 2*r*(SIG))/(2*f))/((SIG)*(SUMM)))

def del_2_alpha(r,theta,phi):
  SIG = sigma(r,theta,phi)
  SUMM = summation(r,theta,phi)
  ALPHA = alpha(r,theta,phi)
  f = 2*a**2*r*np.sin(theta)**2 + (a**2 + r**2)*(SIG)

  return ALPHA*(-a**2*(SUMM)*np.sin(theta)*np.cos(theta) + (SIG)*(-2*a**2*r*np.sin(2*theta) 
          + a**2*(a**2 + r**2)*np.sin(2*theta))*(SUMM)/(2*f))/((SIG)*(SUMM))

#Simpson's 1/3 Method using centers
def quadratic(f,x_o,x_n, theta, phi, m):
  N = 2*m + 1
  x = np.linspace(x_o,x_n,N) 
  h = x[1] - x[0]
  return (h*(f(x[0], theta, phi) + f(x[-1], theta, phi) + 4*np.sum(f(x[1:-1:2], theta, phi), axis = -1) + 2*np.sum(f(x[2:-1:2], theta, phi),axis = -1))/3)

#Simpson's composite method for unevenly spaced data
def simpson_nonuniform(x, f):
    N = len(x) - 1
    dx = x[-1] - x[0]
    if N == 1:
      return 0.5*(x[1] - x[0])*(f[1] + f[0])
    h = []
    for i in range(N):
      h.append((x[i+1] - x[i])*dx)

    result = np.array([0.0,0.0,0.0])
    for i in range(1,N,2):
      h0, h1 = h[i-1], h[i]
      hph, hdh, hmh = h1 + h0, h1/h0, h1*h0
      result += (hph/6)*((2 - hdh)*f[i-1] + (hph**2 / hmh)*f[i] + (2 - 1/hdh)*f[i+1])

    if N//2 == 1:
      h0, h1 = h[N - 2], h[N - 1]
      result += f[N] * (2 * h1**2 + 3 * h0 * h1) / (6 * (h0 + h1))
      result += f[N - 1] * (h1**2 + 3 * h1 * h0) / (6 * h0)
      result -= f[N - 2] * h1**3 / (6 * h0 * (h0 + h1))

    return result
 
def centroid_num(r, theta, phi):
  return r*sigma(r, theta, phi)*np.sin(theta)/alpha(r,theta,phi)

def centroid_den(r, theta, phi):
  return sigma(r, theta, phi)*np.sin(theta)/alpha(r,theta,phi)

#Simpson's 1/3 Method using centroids
def simpson_centroid(f,x_o,x_n, theta, phi, m):
  N = m + 1
  x = np.linspace(x_o,x_n,N) 
  x_cen = []
  x_cen.append(x[0])
  for i in range(len(x)-1):
    centroid_x = quadratic(centroid_num, x[i], x[i+1], theta, phi, 64)/quadratic(centroid_den, x[i], x[i+1], theta, phi, 64)
    x_cen.append(centroid_x)
    x_cen.append(x[i+1])
  x_cen = np.array(x_cen)
  f_ = [f(x_i, theta, phi) for x_i in x_cen]
  simp_sum = simpson_nonuniform(x_cen, f_)
  return simp_sum

def source_term(r, theta, phi):
  root_term = 1 - v_1(r, theta, phi)*v1 - v_2(r, theta, phi)*v2 - v_3(r, theta, phi)*v3
  if np.all(root_term > 0):
    gamma = 1/np.sqrt(root_term)
    U = rho*h*(gamma**2) - p
    del_1_gamma_11_val = del_1_gamma_11(r, theta, phi)
    del_1_gamma_22_val = del_1_gamma_22(r,theta,phi)
    del_1_gamma_33_val = del_1_gamma_33(r,theta,phi)
    del_2_gamma_11_val = del_2_gamma_11(r, theta, phi)
    del_2_gamma_22_val = del_2_gamma_22(r,theta,phi)
    del_2_gamma_33_val =  del_2_gamma_33(r,theta,phi)
    del_1_beta_val = del_1_beta(r,theta,phi)
    del_2_beta_val = del_2_beta(r,theta,phi)
    del_1_alpha_val = del_1_alpha(r,theta,phi)
    del_2_alpha_val = del_2_alpha(r,theta,phi)

    S_2_1  = (0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*del_1_gamma_11_val + W22(r,theta,phi)*del_1_gamma_22_val 
      + W33(r,theta,phi)*del_1_gamma_33_val) + S_3(r,theta,phi)*del_1_beta_val - U*del_1_alpha_val)

    S_2_2 = (0.5*alpha(r,theta,phi)*(W11(r,theta,phi)*del_2_gamma_11_val + W22(r,theta,phi)*del_2_gamma_22_val 
      + W33(r,theta,phi)*del_2_gamma_33_val) + S_3(r,theta,phi)*del_2_beta_val - U*del_2_alpha_val)

    S_tau = W1_3(r,theta,phi)*del_1_beta_val - S1(r,theta,phi)*del_1_alpha_val + W2_3(r,theta,phi)*del_2_beta_val - S2(r,theta,phi)*del_2_alpha_val
    
    return r*np.array([S_2_1, S_2_2, S_tau])

  else:
    raise ValueError(f"Invalid Lorentz factor")

  

theta, phi = np.pi/2, 0

#with center
analytic_val = quadratic(source_term, r_i, r_f, theta, phi, 500)/quadratic(centroid_den, r_i, r_f, theta, phi, 500) #1000 grids
print(f"Analytical Value with center --> {analytic_val}")
#print("\n")

#grid_i corresponds to 2^i number of grids
data_center = {
"grid_1" : quadratic(source_term, r_i, r_f, theta, phi, 1)/quadratic(centroid_den, r_i, r_f, theta, phi, 1), 
"grid_2" : quadratic(source_term, r_i, r_f, theta, phi, 2)/quadratic(centroid_den, r_i, r_f, theta, phi, 2),
"grid_3" : quadratic(source_term, r_i, r_f, theta, phi, 4)/quadratic(centroid_den, r_i, r_f, theta, phi, 4),
"grid_4" : quadratic(source_term, r_i, r_f, theta, phi, 8)/quadratic(centroid_den, r_i, r_f, theta, phi, 8),
"grid_5" : quadratic(source_term, r_i, r_f, theta, phi, 16)/quadratic(centroid_den, r_i, r_f, theta, phi, 16),
"grid_6" : quadratic(source_term, r_i, r_f, theta, phi, 32)/quadratic(centroid_den, r_i, r_f, theta, phi, 32),
"grid_7" : quadratic(source_term, r_i, r_f, theta, phi, 64)/quadratic(centroid_den, r_i, r_f, theta, phi, 64),
"grid_8" : quadratic(source_term, r_i, r_f, theta, phi, 128)/quadratic(centroid_den, r_i, r_f, theta, phi, 128),
}
for i in range(1,9):
  print(f"absolute error grid_{i} --> {np.abs(analytic_val - data_center[f'grid_{i}'])}")
print("\n")
  
for i in range(2,9):
  print(f"log2 of grid_{i-1}/grid_{i} -- >{np.log2(np.abs((analytic_val - data_center[f'grid_{i-1}'])/(analytic_val - data_center[f'grid_{i}'])))}")
print("\n")

#with centroid
analytic_val = simpson_centroid(source_term, r_i, r_f, theta, phi, 500)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 500) #1000 grids
print(f"Analytical Value with centroid --> {analytic_val}")
print("\n")

#grid_i corresponds to 2^i number of grids
data_centroid = {
"grid_1" : simpson_centroid(source_term, r_i, r_f, theta, phi, 1)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 1), 
"grid_2" : simpson_centroid(source_term, r_i, r_f, theta, phi, 2)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 2),
"grid_3" : simpson_centroid(source_term, r_i, r_f, theta, phi, 4)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 4),
"grid_4" : simpson_centroid(source_term, r_i, r_f, theta, phi, 8)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 8),
"grid_5" : simpson_centroid(source_term, r_i, r_f, theta, phi, 16)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 16),
"grid_6" : simpson_centroid(source_term, r_i, r_f, theta, phi, 32)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 32),
"grid_7" : simpson_centroid(source_term, r_i, r_f, theta, phi, 64)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 64),
"grid_8" : simpson_centroid(source_term, r_i, r_f, theta, phi, 128)/simpson_centroid(centroid_den, r_i, r_f, theta, phi, 128),
}
for i in range(1,9):
  print(f"absolute error grid_{i} --> {np.abs(analytic_val - data_centroid[f'grid_{i}'])}")
print("\n")
  
for i in range(2,9):
  print(f"log2 of grid_{i-1}/grid_{i} -- >{np.log2(np.abs((analytic_val - data_centroid[f'grid_{i-1}'])/(analytic_val - data_centroid[f'grid_{i}'])))}")
print("\n")

'''

#centroid testing
r_i = 1.5
r_f = r_i + 0.2
a = -0.95
theta, phi = np.pi/2, 0

m = 1
N = 2*m + 1
N_ = m + 1

x = np.linspace(r_i,r_f,N_) 
x_ = np.linspace(r_i,r_f,N)

x_cen = []
x_cen.append(x[0])
for i in range(len(x)-1):
  centroid_x = quadratic(centroid_num, x[i], x[i+1], theta, phi, 64)/quadratic(centroid_den, x[i], x[i+1], theta, phi, 64)
  x_cen.append(centroid_x)
  x_cen.append(x[i+1])
x_cen = np.array(x_cen)

print(x_)
print(x_cen)
print((x_ - x_cen))
'''