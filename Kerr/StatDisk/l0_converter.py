import json

import numpy as np
import scipy as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import bisect

def rho2(r):
	return r**2

def Delta(M, a, r):
	return r**2 - 2.*M*r + a**2

def g_tt(M, a, r):
	return -(1.-(2*M*r)/(rho2(r)))

def g_tphi(M, a, r):
	return -(2*M*a*r)/(rho2(r))

def g_phiphi(M, a, r):
	return r**2 + a**2 + (2*M*(a**2)*r)/(rho2(r))

def r_mb(M, a):
	a_star = a/M
	return 2*M*(1- a_star/2 + np.sqrt(1-a_star))

def r_ms(M, a):
	a_star = a/M
	Z1 = 1 + ((1-a_star**2)**(1/3.))*((1+a_star)**(1/3.)+(1-a_star)**(1/3.))
	Z2 = np.sqrt(3*(a_star**2)+Z1**2)
	return M*(3+Z2-np.sign(a_star)*np.sqrt((3-Z1)*(3+Z1+2*Z2)))

def l_k(M, a, r):
	return (np.sqrt(M)*(r**2-2*a*np.sqrt(M*r)+a**2))/(r**(3/2.)-2*M*np.sqrt(r)+a*np.sqrt(M))

def potential(M, a, r, l):
	gtt = g_tt(M, a, r)
	gtphi = g_tphi(M, a, r)
	gphiphi = g_phiphi(M, a, r)
	determinant = gtphi**2-gtt*gphiphi
	denominator = gphiphi+2*l*gtphi+l*l*gtt
	valid = (determinant>0)&(denominator>0)&(gphiphi+l*gtphi>0)
	with np.errstate(invalid='ignore',divide='ignore'):
		value = .5*np.log(determinant/denominator)
	return np.where(valid,value,np.nan)

# Same input convention as create_metric_input.f90: mass and angular momentum.
M, J = np.loadtxt('first_metric_parameters.dat', unpack=1)
if not np.isfinite([M,J]).all() or M<=0 or abs((J/M)/M)>=1:
	raise ValueError('Require finite M>0 and subextremal abs(J/M**2)<1')
a = J/M

rmb = r_mb(M, a)
rms = r_ms(M, a)
lmb = l_k(M, a, rmb)
lms = l_k(M, a, rms)
print("l_mb = ", lmb)
print("l_ms = ", lms)

l = input("Provide the desired value of l_0 (>l_ms): ")
l = float(l)

if not np.isfinite(l) or l <= lms:
	print("l must be > l_ms ")
	exit()

radial_points = np.linspace(0.998*rmb, 8*rmb, num=50000)
potential_values = potential(M,a,radial_points,l)
valid = np.isfinite(potential_values)
if valid.sum()<4 or np.any(np.diff(np.flatnonzero(valid))!=1):
	raise ValueError('The requested ell has no continuous timelike potential branch in the converter domain')
potential_spline = CubicSpline(radial_points[valid], potential_values[valid], extrapolate=False)
potential_lmb_spline = CubicSpline(radial_points, potential(M, a, radial_points, lmb), extrapolate=False)

def dr_potential(r):
	return potential_spline(r, nu=1)

def dr_potential_lmb(r):
	return potential_lmb_spline(r, nu=1)

r_center_lmb = bisect(dr_potential_lmb, 1.00001*rmb, 8*rmb)


if l <= lmb:
	r_cusp = bisect(dr_potential, 0.999*rmb, 1.00001*rms)
	r_center = bisect(dr_potential, 1.0001*r_cusp, 8*rmb)
	potential_at_r_in_min = potential(M, a, r_cusp, l)
	new_sub_or_super_l0_lmb = -1
else:
	r_center = bisect(dr_potential, 1.0001*rmb, 8*rmb)
	potential_at_r_in_min = 0.0
	new_sub_or_super_l0_lmb = 1


max_potential_gap = -potential(M, a, r_center_lmb, lmb)
potential_at_center = potential(M, a, r_center, l)
print("Maximum potential gap for this combination of (M, a) = ", max_potential_gap)
current_potential_gap = potential_at_r_in_min - potential_at_center
print("Potential gap for l = ", l, "is = ", current_potential_gap)

potential_fraction = current_potential_gap/max_potential_gap
print("W_frac = ", potential_fraction)

print("KEYS AND VALUES FOR disk_model.json:\n \"new_W_frac\":", potential_fraction, "\n \"new_sub_or_super_l0_lmb\": ", new_sub_or_super_l0_lmb)


# print(potential_spline(rmb, nu=1))
