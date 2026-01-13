# -*- coding: utf-8 -*-
"""
Created on Wed Aug 10 17:00:51 2022

@author: Administrator
"""

import numpy as np
import matplotlib.pyplot as plt
# import math

arr = np.loadtxt("gamma_d_beta=0.csv", delimiter=",")
deg = arr[0]
rad = deg*np.pi/180
gamma1=arr[1]
gamma2=arr[2]
gamma3=arr[3]
gammaT=arr[4]
gamma_inv = arr[5]

g12= gamma2 + gamma1

g13 = gamma1 + gamma3

# increase the number below to get greater size
fig  = plt.figure(figsize=(12, 12))  
fig1 = plt.figure(figsize=(12, 12))
# plt.suptitle('Gc and Gc inverse variation with preferred direction at beta = 20')
# plt.figure(dpi=75)

# fig.add_subplot(221, projection='polar')
plt.polar(rad,gamma1,color='y')

# fig.add_subplot(222, projection='polar')
plt.polar(rad,gamma2,color='b')

# # fig.add_subplot(223, projection='polar')
plt.polar(rad,gamma3,color='g')

# # fig.add_subplot(224, projection='polar')
plt.polar(rad,gammaT,color='r')
# plt.polar(rad,gamma_inv,color='r')
plt.savefig('plot.png')

# IN CASE MORE PLOTS NEEDED
# fig.add_subplot(223, projection='polar')
# # Define Data
# a = 8
# # Plot
# for radian in radius:
#     r = a + (a*np.sin(radian))  
#     plt.polar(radian,r,'o') 
# # Create fourth subplot
# fig.add_subplot(224, projection='polar')
# # Define Data
# a = 1
# n = 10
# # Plot
# for radian in radius:
#     r = a * np.cos(n*radian)  
#     plt.polar(radian,r,'o')   

# plt.tight_layout() 
plt.show()


