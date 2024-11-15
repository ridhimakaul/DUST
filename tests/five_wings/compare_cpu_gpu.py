import numpy as np
import h5py

sol_dsets = ['/Components/Comp001/Solution/Vort', '/Components/Comp001/Solution/Pres', 
            '/Components/Comp002/Solution/Vort',  '/Components/Comp002/Solution/Pres',
            '/Components/Comp003/Solution/Vort',  '/Components/Comp003/Solution/Pres',
            '/Components/Comp004/Solution/Vort',  '/Components/Comp004/Solution/Pres',
            '/Components/Comp005/Solution/Vort',  '/Components/Comp005/Solution/Pres',
            '/ParticleWake/WakePoints',           '/ParticleWake/WakeVort'] 

sol_descr = ['Component 1 Intensity', 'Component 1 Pressure ', 
            'Component 2 Intensity',  'Component 2 Pressure ',
            'Component 3 Intensity',  'Component 3 Pressure ',
            'Component 4 Intensity',  'Component 4 Pressure ',
            'Component 5 Intensity',  'Component 5 Pressure ',
            'Particles position   ',  'Particles Intensity  ']

folder = './Output/' 
suffix = '.h5'
res = '_res_0007' 
name_cpu = 'wings_cpu'
name_gpu = 'wings_gpu'

cpu_filename = folder+name_cpu+res+suffix
gpu_filename = folder+name_gpu+res+suffix 

cpu_file = h5py.File(cpu_filename, 'r')
gpu_file = h5py.File(gpu_filename, 'r')
for j, dset_name in enumerate(sol_dsets): 
    cpu_data = np.array(cpu_file[dset_name])
    gpu_data = np.array(gpu_file[dset_name])
    err = np.linalg.norm(gpu_data-cpu_data)/np.linalg.norm(cpu_data) 
    print('Difference on ', dset_name,': ',err)