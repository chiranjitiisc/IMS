import numpy as np
import math

no_particles = 10
box = [0,20]
temp = 1
kb = 1
mass = 1
sigma_mb = np.sqrt(kb*temp/mass)
sigma_lj = 1
epsilon = 1
del_t = 0.005
steps = 10000
q = 0.1

rn = np.random.default_rng(seed=10)
r = rn.uniform(box[0],box[1],3*no_particles)
r = np.array(r)
r = r.reshape(no_particles,3)
v = rn.normal(0.0,sigma_mb,size=(no_particles,3))

def f(r):
    f_tot = np.zeros_like(r)
    u_tot = 0
    for i in range(no_particles):
        for j in range(i+1,no_particles):
            r_vec = r[i]-r[j]
            r_vec = r_vec - box[1] * np.round(r_vec/box[1])
            r_mod = np.linalg.norm(r_vec)
            coff = sigma_lj/r_mod
            u = 4*epsilon*(coff**12 - coff**6)
            f_pair = ((24*epsilon/r_mod**2)*(2*coff**12 - coff**6))*r_vec
            u_tot += u
            f_tot[i] += f_pair
            f_tot[j] -= f_pair
    r_wrapped = box[0] + (r - box[0])%(box[1]-box[0])
    return r_wrapped,u_tot,f_tot,v

v_zeta = 0
zeta = 0
for i in range(steps):
    r_old,u_old,f_old,v_old = f(r)
    
    g = (1/q)*(mass*np.sum((v_old)**2) - 3*no_particles*kb*temp)
    v_zeta += g * (del_t/4)
    zeta += v_zeta*(del_t/2)
    v_old = v_old * np.exp(-v_zeta*(0.5*del_t))
    g = (1/q)*(mass*np.sum(v_old**2) - 3*no_particles*kb*temp)
    v_zeta += g * (del_t/4)

    r_new = r_old + v_old*(del_t) + 0.5*(f_old/mass)*del_t**2
    r_new,u_new,f_new,v_new = f(r_new)
    v_new = v_old + ((0.5/mass) * (f_old + f_new) * del_t)

    g = (1/q)*(mass*np.sum(v_new**2) - 3*no_particles*kb*temp)   
    v_zeta += g * (del_t/4)
    zeta += v_zeta*(del_t/2)          
    v_new = v_new * np.exp(-v_zeta*(0.5*del_t))
    g = (1/q)*(mass*np.sum(v_new**2) - 3*no_particles*kb*temp)
    v_zeta += g * (del_t/4)

    r = r_new
    v = v_new
    
    if i % 10 == 0:
        ke = 0.5*mass*np.sum(v**2)
        T_inst = 2*ke/(3*no_particles*kb)
        print(f"steps: {i}", f"KE: {ke:0.5f}", f"Temp: {T_inst:0.5f}")