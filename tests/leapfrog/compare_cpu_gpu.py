import numpy as np
import h5py
import sys
import os

sol_dsets = ['/ParticleWake/WakePoints', '/ParticleWake/WakeVort'] 
sol_descr = ['Particles position   ', 'Particles Intensity  ']

folder = './output/' 
suffix = '.h5'
res = '_res_0011' 
name_cpu = 'ring_cpu'
name_gpu = 'ring_gpu'

cpu_filename = folder+name_cpu+res+suffix
gpu_filename = folder+name_gpu+res+suffix 

cpu_file = h5py.File(cpu_filename, 'r')
gpu_file = h5py.File(gpu_filename, 'r')
for j, dset_name in enumerate(sol_dsets): 
    cpu_data = np.array(cpu_file[dset_name])
    gpu_data = np.array(gpu_file[dset_name])
    err = np.linalg.norm(gpu_data-cpu_data)/np.linalg.norm(cpu_data) 
    print('Difference on ', dset_name,': ',err)
