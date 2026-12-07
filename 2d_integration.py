import numpy as np

def f_cartesian(x,y):
	return x**2 + y**2
	
def integration_cartesian(f, x0, xf, y0, yf):
	hx = xf - x0
	hy = yf - y0
	i = (x0 + xf)/2
	j = (y0 + yf)/2
	a = f(i,j) 
	b = ((f(i + hx,j) - 2*f(i,j) + f(i - hx,j)) + (f(i,j + hy) - 2*f(i,j) + f(i,j - hy)))
	avg = a + b/24
	
	return avg

def integration_polar(f, x0, xf, y0, yf):
	hx = xf - x0
	hy = yf - y0
	i = (x0 + xf)/2
	j = (y0 + yf)/2
	
	center = f(i,j) * (1/3)
	left_i = f(i - hx/2,j) * (-hx/(12*i) + 1/6)
	right_i = f(i + hx/2,j) * (hx/(12*i) + 1/6)
	up_j = f(i,j + hy/2) * (1/6)
	down_j = f(i,j - hy/2) * (1/6)

	return center + left_i + right_i + up_j + down_j


# print(integration_cartesian(f_cartesian, 0,1,0,1))
print("Integration in Polar Coordinates for various dummy functions.")

print(f"{integration_polar(lambda r, theta: r**2, 0, 2, 0, np.pi/2):4f}, analytic value is 2.0000")
print(f"{integration_polar(lambda r, theta: r, 1, 2, 0, np.pi/2):.4f}, analytic value is 1.5556")
print(f"{integration_polar(lambda r, theta: r**2, 1, 2, 0, np.pi/2):.4f}, analytic value is 2.5000")
print(f"{integration_polar(lambda r, theta: 1/r, 1, 2, 0, np.pi/2):.4f}, analytic value is 0.6667")
print(f"{integration_polar(lambda r, theta: np.sin(theta), 1, 2, 0, np.pi/2):.4f}, analytic value is 0.6366")
print(f"{integration_polar(lambda r, theta: r*np.cos(theta), 1, 2, 0, np.pi/2):.4f}, analytic value is 0.9903")
print(f"{integration_polar(lambda r, theta: r*np.sin(theta), 1, 2, 0, np.pi/2):.4f}, analytic value is 0.9903")
print(f"{integration_polar(lambda r, theta: r**2 * np.sin(theta)**2, 1, 2, 0, np.pi/2):.4f}, analytic value is 1.2500")
print(f"{integration_polar(lambda r, theta: np.exp(-r**2), 1, 2, 0, np.pi/2):.4f}, analytic value is 0.1165")
print(f"{integration_polar(lambda r, theta: np.exp(-r**2) * np.sin(theta), 1, 2, 0, np.pi/2):.4f}, analytic value is 0.0742")
print(f"{integration_polar(lambda r, theta: 1/r, 1, 1.1, 0.3, 0.4):.4f}, analytic value is 0.9524")