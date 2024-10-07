from launcher import Launcher, CMPanel, CMPart, LaunchDUST
import os

class leapfrog():
    def __init__(self):
        self.path = "tests/leapfrog/"
        self.name = "dust_test.in"
        self.folder_name = self.path + "output"

        # Check if the folder exists
        if not os.path.exists(self.folder_name):
            # If it doesn't exist, create the folder
            os.makedirs(self.folder_name)
            print(f"Created folder: {self.folder_name}")
        else:
            print(f"Folder already exists: {self.folder_name}")

        leap = Launcher(self.path+self.name)
    
        leap.u_inf = [0.0, 0.0, 0.0]
        leap.u_ref = 10

        leap.tstart = 0.0
        leap.tend = 0.011    
        leap.dt = 0.001
        leap.dt_out = 0.001
        leap.output_start = "T"
        leap.rho_inf = 1.225
        leap.mu_inf = 0.000413 
        leap.integrator = "euler"
        leap.gpu = "F" 

        leap.particles_file = self.path + "leapfrog.dat"

        leap.vortex_rad   = 0.0735    
        leap.rankine_rad  = 0.0735
        leap.fmm = "T"
        leap.vortstretch = "T"
        leap.diffusion = "T"
        leap.divergence_filtering = "T"

        leap.n_wake_panels = 1
        leap.n_wake_particles = 100000
        leap.particles_box_min = [-2.0, -2.0, -1.0]
        leap.particles_box_max = [ 2.0,  2.0,  11.0 ]

        leap.box_length = 4
        leap.n_box = [1 , 1, 3]
        leap.octree_origin = [-2.0, -2.0, -1.0]
        leap.n_octree_levels = 6
        leap.min_octree_part = 5
        leap.multipole_degree = 2

        self.run_type = ["cpu", "gpu"]

        self.run(leap)
        self.tol()

    def run(self, leap):

        for idx, name in enumerate(self.run_type):

            leap.basename = "./"+ self.folder_name + "/ring_"+ name

            if name == "gpu":
                leap.gpu = "T"
            else:
                leap.gpu = "F"

            leap.GenerateDUST()
            leap.SaveToFile('./'+self.path+self.name)

            LaunchDUST('./build/bin/dust_test',self.path+self.name)

    def tol(self):

        folder = './'+self.folder_name
        suffix = '.h5'
        res = '_res_0011' 
        name_cpu = '/ring_cpu'
        name_gpu = '/ring_gpu'

        cpu_filename = folder+name_cpu+res+suffix
        gpu_filename = folder+name_gpu+res+suffix 

        CMPart(cpu_filename, gpu_filename, tol=1e-6)


if __name__ == "__main__":
    leapfrog()

    
#self.tstart = 10000
#self.GenerateDUST()
#self.SaveToFile('./dust_test.in')
#