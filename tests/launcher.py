import numpy as np
import h5py
import os

class Launcher():
    
    # init constructor
    def __init__(self, name):
        self.name = name
        self.create_empty_file()

        # Time parameters
        self.tstart = 0.0  # Starting time
        self.tend = 0.0    # Ending time
        self.dt = 0.0     # Time step
        self.timesteps = None  # Number of timesteps
        self.dt_out = self.dt  # Output time interval
        self.dt_debug_out = self.dt  # Debug output time interval
        self.ndt_update_wake = 1  # n. dt between two wake updates

        # Reformulated formulation
        self.reformulated = "T"  # Employ rVPM by Alvarez
        self.f = 0.0  # rVPM coefficient f
        self.g = 0.2  # rVPM coefficient g

        # Treatment of the initial wake
        self.suppress_wake = "F"  # Suppress the initial wake
        self.suppress_wake_nsteps = 100  # Suppress the initial wake after n timesteps

        # Integration
        self.integrator = "euler"  # Integrator solver: Euler or low storage RK

        # Input
        self.geometry_file = "geo_input.h5"  # Main geometry definition file
        self.reference_file = "References.in"  # Reference frames file

        # Output
        self.basename = "./"  # Output basename
        self.basename_debug = self.basename  # Output basename for debug
        self.output_start = "F"  # Output values at starting iteration
        self.output_detailed_geo = "F"  # Output detailed geometry at each timestep
        self.debug_level = 1  # Level of debug verbosity/output

        # Restart
        self.restart_from_file = "F"  # Restarting from file?
        self.restart_file = None  # Restart file name
        self.reset_time = "F"  # Reset the time from previous execution?

        # Reference conditions
        self.altitude = 0.0  # Altitude in meters
        self.units = "SI"  # Units of the input data
        self.u_inf = [1.0, 0.0, 0.0]  # Free stream velocity
        self.u_ref = 1.0  # Reference velocity
        self.P_inf = 101325  # Free stream pressure
        self.rho_inf = 1.225  # Free stream density
        self.a_inf = 340.0  # Speed of sound (m/s)
        self.mu_inf = 0.000018

        # GPU options
        self.gpu = "F"  # Employ GPU

        # Wake parameters
        self.n_wake_panels = 1  # Number of wake panels
        self.n_wake_particles = 10000  # Number of wake particles
        self.particles_box_min = [-10.0, -10.0, -10.0]  # Min coordinates of the particles bounding box
        self.particles_box_max = [10.0, 10.0, 10.0]  # Max coordinates of the particles bounding box
        self.mag_threshold = 1.0e-9  # Minimum particle magnitude allowed

        # Implicit panel settings
        self.implicit_panel_scale = 0.3  # Scaling of the first implicit wake panel
        self.implicit_panel_min_vel = 1.0e-8  # Minimum velocity at the trailing edge

        # Rigid wake options
        self.rigid_wake = "F"  # Rigid wake?
        self.rigid_wake_vel = None  # Rigid wake velocity
        self.join_te = "F"  # Join trailing edge
        self.join_te_factor = 1.0  # Join trailing edges when closer than this factor times te element size
        self.refine_wake = "F"  # Refined wake with subparticles
        self.k_refine = 1  # Refine factor for wake subdivision with subparticles
        self.tol_refine = 0.2  # Tolerance for wake refinement
        self.interpolate_wake = "F"  # Interpolate wake subparticles
        self.autoscale_te = "F"  # Autoscale the first te panel

        # Regularization
        self.particles_file = None  # File with particles initial condition
        self.far_field_ratio_doublet = 10.0  # Multiplier for far field threshold computation on doublet
        self.far_field_ratio_source = 10.0  # Multiplier for far field threshold computation on sources
        self.doublet_threshold = 1.0e-6  # Threshold for considering the point in plane in doublets
        self.rankine_rad = 0.1  # Radius of Rankine correction for vortex induction near core
        self.octree_vortex_rad = 0.1  # Vortex particle core size for octree initialization
        self.vortex_rad = 0.1  # Radius of vortex core for particles
        self.k_vortex_rad = 1.0  # Radius coefficient of vortex core for particles
        self.k_vol = 1.0  # Radius coefficient of volume for particles
        self.cutoff_rad = 0.001  # Radius of complete cutoff for vortex induction near core

        # Lifting Line elements
        self.ll_solver = "GammaMethod"  # Solver for the LL elements
        self.ll_reynolds_corrections = "F"  # Use Reynolds corrections for .c81 tables?
        self.ll_reynolds_corrections_nfact = 0.2  # Exponent in (Re/Re_T)^n correction
        self.ll_max_iter = 100  # Maximum number of iterations in LL algorithm
        self.ll_tol = 1.0e-6  # Tolerance for the relative error in fixed point iteration for LL
        self.ll_damp = 25.0  # Damping parameter in fixed point iteration for LL
        self.ll_stall_regularisation = "T"  # Avoid "unphysical" separations in inner sections of LL?
        self.ll_stall_regularisation_nelems = 1  # Number of "unphysical" separations to be removed
        self.ll_stall_regularisation_niters = 1  # Number of timesteps between two regularizations
        self.ll_stall_regularisation_alpha_stall = 15.0  # Stall angle threshold for regularization (degrees)
        self.ll_artificial_viscosity = 0.0  # Constant artificial viscosity for regularization
        self.ll_artificial_viscosity_adaptive = "F"  # Adaptive artificial viscosity algorithm
        self.ll_artificial_viscosity_adaptive_alpha = 15.0  # Adaptive artificial viscosity reference AOA (degrees)
        self.ll_artificial_viscosity_adaptive_dalpha = 3.0  # Adaptive artificial viscosity delta AOA (degrees)
        self.ll_loads_avl = "F"  # Use AVL expression for inviscid load computation

        # VL correction parameters
        self.vl_relax = 0.3  # Relaxation factor for RHS update
        self.vl_maxiter = 100  # Maximum number of iterations in VL algorithm
        self.vl_tol = 1.0e-2  # Tolerance for the absolute error on lift coefficient in VL
        self.vl_start_step = 0  # Step in which the VL correction starts
        self.vl_dynstall = "F"  # Dynamic stall on corrected VL
        self.aitken_relaxation = "T"  # Employ Aitken acceleration method during iteration
        self.vl_average = "F"  # Average panel intensity between the last iterations
        self.vl_average_iter = 10  # Number of iterations to average

        # Kutta correction parameters
        self.kutta_correction = "F"  # Employ Kutta condition
        self.kutta_beta = 0.01  # Perturbation factor for Kutta condition
        self.kutta_tol = 1.0e-4  # Tolerance for Kutta condition
        self.kutta_maxiter = 100  # Maximum number of iterations for Kutta condition
        self.kutta_start_step = 1  # Step in which the Kutta condition starts
        self.kutta_update_jacobian = 1  # Step frequency for updating the Jacobian

        # Octree and multipole data
        self.fmm = "T"  # Employ fast multipole method
        self.fmm_panels = "F"  # Employ fast multipole method for panels
        self.box_length = None  # Length of the octree box (to be defined)
        self.n_box = None  # Number of boxes in each direction (to be defined)
        self.octree_origin = None  # Octree origin (to be defined)
        self.n_octree_levels = None  # Number of octree levels (to be defined)
        self.min_octree_part = 1  # Minimum number of octree particles
        self.multipole_degree = None  # Multipole expansion degree (to be defined)
        self.dyn_layers = False  # Use dynamic layers
        self.nmax_octree_levels = None  # Maximum number of octree levels (to be defined)
        self.leaves_time_ratio = None  # Ratio triggering increase of octree levels (to be defined)

        # Models options
        self.vortstretch = "T"  # Employ vortex stretching
        self.vortstretch_from_elems = "F"  # Vortex stretching from geometry elements
        self.divergence_filtering = "T"  # Employ divergence filtering
        self.alpha_divfilt = 0.3  # Pedrizzetti relaxation coefficient
        self.diffusion = "T"  # Employ vorticity diffusion
        self.turbulent_viscosity = "F"  # Employ turbulent viscosity
        self.penetration_avoidance = "F"  # Employ penetration avoidance
        self.penetration_avoidance_check_radius = 5.0  # Check radius for penetration avoidance
        self.penetration_avoidance_element_radius = 1.5  # Element impact radius for penetration avoidance
        self.viscosity_effects = "F"  # Simulate viscosity effects
        self.particles_redistribution = "F"  # Employ particles redistribution
        self.octree_level_solid = None  # Octree level for considering panels during redistribution
        self.particles_redistribution_ratio = 3.0  # Ratio for particle elimination during redistribution

        # HCAS (Hover Convergence Augmentation System)
        self.HCAS = "F"  # Hover Convergence Augmentation System
        self.HCAS_time = None  # HCAS deployment time (to be defined)
        self.HCAS_velocity = None  # HCAS velocity (to be defined)

        # Variable wind options
        self.time_varying_u_inf = "F"  # Use time-varying free stream velocity
        self.non_uniform_u_inf = "F"  # Use non-uniform free stream velocity
        self.non_uniform_u_inf_dir = None  # Direction of variation for non-uniform u_inf
        self.u_inf_file = None  # File with time/coordinates + variable Ux, Uy, Uz
        self.gust = "F"  # Gust perturbation
        self.gust_type = "AMC"  # Gust model
        self.gust_origin = None  # Gust origin point (to be defined)
        self.gust_front_direction = None  # Gust front direction vector (to be defined)
        self.gust_front_speed = None  # Gust front speed (to be defined)
        self.gust_u_des = None  # Design gust velocity (to be defined)
        self.gust_perturbation_direction = [0.0, 0.0, 1.0]  # Gust perturbation direction vector
        self.gust_gradient = None  # Gust gradient (to be defined)
        self.gust_start_time = 0.0  # Gust starting time

    def create_empty_file(self):
        # Create an empty file with the specified name
        try:
            with open(self.name, 'w') as file:
                pass  # Just create the file, do nothing
            print(f"Created an empty file: {self.name}")
        except Exception as e:
            print(f"Error creating file {self.name}: {e}")
            
    def GenerateDUST(self):
        self.content = f'''
! ----- Time and timestep options -----        
tstart = {self.tstart}  ! Starting time
tend = {self.tend}  ! Ending time
dt = {self.dt}  ! Time step
timesteps = {self.timesteps}  ! Number of timesteps
dt_out = {self.dt_out}  ! Output time interval
dt_debug_out = {self.dt_debug_out}  ! Debug output time interval
ndt_update_wake = {self.ndt_update_wake}  ! Number of dt between two wake updates

! ----- Reformulated formulation options -----
reformulated = {self.reformulated}  ! Employ rVPM by Alvarez
f = {self.f}  ! rVPM coefficient f
g = {self.g}  ! rVPM coefficient g

! ----- Treatment of the initial wake -----
suppress_wake = {self.suppress_wake}  ! Suppress the initial wake
suppress_wake_nsteps = {self.suppress_wake_nsteps}  ! Suppress initial wake after n timesteps

! ----- Integration options -----
integrator = {self.integrator}  ! Integrator solver: Euler or low-storage RK

! ----- Input options -----
geometry_file = {self.geometry_file}  ! Main geometry definition file
reference_file = {self.reference_file}  ! Reference frames file

! ----- Output options -----
basename = {self.basename}  ! Output basename
basename_debug = {self.basename_debug}  ! Output basename for debug
output_start = {self.output_start}  ! Output values at starting iteration
output_detailed_geo = {self.output_detailed_geo}  ! Output detailed geometry in results file
debug_level = {self.debug_level}  ! Level of debug verbosity/output

! ----- Restart options -----
restart_from_file = {self.restart_from_file}  ! Restarting from file?
restart_file = {self.restart_file}  ! Restart file name
reset_time = {self.reset_time}  ! Reset the time from previous execution?

! ----- Reference conditions parameters -----
altitude = {self.altitude}  ! Altitude in meters
units = {self.units}  ! Units of the input data
u_inf = (/{self.u_inf[0]} , {self.u_inf[1]} , {self.u_inf[2]}/)
u_ref = {self.u_ref}  ! Reference velocity
P_inf = {self.P_inf}  ! Free stream pressure
rho_inf = {self.rho_inf}  ! Free stream density
a_inf = {self.a_inf}  ! Speed of sound
mu_inf = {self.mu_inf}  ! Dynamic viscosity

! ----- GPU options -----
gpu = {self.gpu}  ! Employ GPU

! ----- Wake options -----
n_wake_panels = {self.n_wake_panels}  ! Number of wake panels
n_wake_particles = {self.n_wake_particles}  ! Number of wake particles
particles_box_min = (/{self.particles_box_min[0]} , {self.particles_box_min[1]} , {self.particles_box_min[2]}/) ! Min coordinates of the particles bounding box
particles_box_max = (/{self.particles_box_max[0]} , {self.particles_box_max[1]} , {self.particles_box_max[2]}/)  ! Max coordinates of the particles bounding box
mag_threshold = {self.mag_threshold}  ! Minimum particle magnitude allowed
implicit_panel_scale = {self.implicit_panel_scale}  ! Scaling of the first implicit wake panel
implicit_panel_min_vel = {self.implicit_panel_min_vel}  ! Minimum velocity at the trailing edge
rigid_wake = {self.rigid_wake}  ! Rigid wake?
rigid_wake_vel = {self.rigid_wake_vel}  ! Rigid wake velocity
join_te = {self.join_te}  ! Join trailing edge
join_te_factor = {self.join_te_factor}  ! Factor for joining trailing edges
refine_wake = {self.refine_wake}  ! Refined wake with subparticles
k_refine = {self.k_refine}  ! Refine factor for wake subdivision with subparticles
tol_refine = {self.tol_refine}  ! Tolerance for wake refinement
interpolate_wake = {self.interpolate_wake}  ! Interpolate wake subparticles
autoscale_te = {self.autoscale_te}  ! Autoscale the first trailing edge panel

! ----- Regularization -----
particles_file = {self.particles_file}  ! File with particles initial condition
far_field_ratio_doublet = {self.far_field_ratio_doublet}  ! Multiplier for far field threshold computation on doublet
far_field_ratio_source = {self.far_field_ratio_source}  ! Multiplier for far field threshold computation on sources
doublet_threshold = {self.doublet_threshold}  ! Threshold for considering the point in plane in doublets
rankine_rad = {self.rankine_rad}  ! Radius of Rankine correction for vortex induction near core
octree_vortex_rad = {self.octree_vortex_rad}  ! Vortex particle core size for octree initialization
vortex_rad = {self.vortex_rad}  ! Radius of vortex core for particles
k_vortex_rad = {self.k_vortex_rad}  ! Radius coefficient of vortex core for particles (default is ON)
k_vol = {self.k_vol}  ! Radius coefficient of volume for particles
cutoff_rad = {self.cutoff_rad}  ! Radius of complete cutoff for vortex induction near core

! ----- Lifting line elements -----
ll_solver = {self.ll_solver}  ! Solver for the LL elements
ll_reynolds_corrections = {self.ll_reynolds_corrections}  ! Use Reynolds corrections for the .c81 tables?
ll_reynolds_corrections_nfact = {self.ll_reynolds_corrections_nfact}  ! Exponent in (Re/Re_T)^n correction
ll_max_iter = {self.ll_max_iter}  ! Maximum number of iterations in LL algorithm
ll_tol = {self.ll_tol}  ! Tolerance for the relative error in fixed point iteration for LL
ll_damp = {self.ll_damp}  ! Damping parameter in fixed point iteration for LL to avoid oscillations
ll_stall_regularisation = {self.ll_stall_regularisation}  ! Avoid "unphysical" separations in inner sections of LL?
ll_stall_regularisation_nelems = {self.ll_stall_regularisation_nelems}  ! Number of "unphysical" separations to be removed
ll_stall_regularisation_niters = {self.ll_stall_regularisation_niters}  ! Number of timesteps between two regularisations
ll_stall_regularisation_alpha_stall = {self.ll_stall_regularisation_alpha_stall}  ! Stall angle used as threshold for regularisation [deg]
ll_artificial_viscosity = {self.ll_artificial_viscosity}  ! Constant artificial viscosity for regularisation
ll_artificial_viscosity_adaptive = {self.ll_artificial_viscosity_adaptive}  ! Adaptive artificial viscosity algorithm
ll_artificial_viscosity_adaptive_alpha = {self.ll_artificial_viscosity_adaptive_alpha}  ! Adaptive Artificial Viscosity algorithm, reference AOA [deg]
ll_artificial_viscosity_adaptive_dalpha = {self.ll_artificial_viscosity_adaptive_dalpha}  ! Adaptive Artificial Viscosity algorithm, reference AOA [deg]
ll_loads_avl = {self.ll_loads_avl}  ! Use AVL expression for inviscid load computation

! ----- VL correction parameters -----
vl_relax = {self.vl_relax}  ! Relaxation factor for rhs update
vl_maxiter = {self.vl_maxiter}  ! Maximum number of iterations in VL algorithm
vl_tol = {self.vl_tol}  ! Tolerance for the absolute error on lift coefficient in fixed point iteration for VL
vl_start_step = {self.vl_start_step}  ! Step in which the VL correction starts
vl_dynstall = {self.vl_dynstall}  ! Dynamic stall on corrected VL
aitken_relaxation = {self.aitken_relaxation}  ! Employ Aitken acceleration method during fixed point iteration
vl_average = {self.vl_average}  ! Average panel intensity between the last iterations
vl_average_iter = {self.vl_average_iter}  ! Number of iterations to average

! ----- Kutta correction parameters -----
kutta_correction = {self.kutta_correction}  ! Employ Kutta condition
kutta_beta = {self.kutta_beta}  ! Perturbation factor for Kutta condition
kutta_tol = {self.kutta_tol}  ! Tolerance for Kutta condition
kutta_maxiter = {self.kutta_maxiter}  ! Maximum number of iterations for Kutta condition
kutta_start_step = {self.kutta_start_step}  ! Step in which the Kutta condition starts
kutta_update_jacobian = {self.kutta_update_jacobian}  ! Step frequency where the Jacobian is updated

! ----- Octree and multipole data -----
fmm = {self.fmm}  ! Employ fast multipole method?
fmm_panels = {self.fmm_panels}  ! Employ fast multipole method also for panels?
box_length = {self.box_length}  ! Length of the octree box
n_box = (/{self.n_box[0]} , {self.n_box[1]} , {self.n_box[2]}/) ! Number of boxes in each direction
octree_origin = (/{self.octree_origin[0]}, {self.octree_origin[1]}, {self.octree_origin[2]}/) 
n_octree_levels = {self.n_octree_levels}  ! Number of octree levels
min_octree_part = {self.min_octree_part}  ! Minimum number of octree particles
multipole_degree = {self.multipole_degree}  ! Multipole expansion degree
dyn_layers = {self.dyn_layers}  ! Use dynamic layers?
nmax_octree_levels = {self.nmax_octree_levels}  ! Maximum number of octree levels
leaves_time_ratio = {self.leaves_time_ratio}  ! Ratio that triggers the increase of the number of levels

! ----- Models options -----
vortstretch = {self.vortstretch}  ! Employ vortex stretching
vortstretch_from_elems = {self.vortstretch_from_elems}  ! Employ vortex stretching from geometry elements
divergence_filtering = {self.divergence_filtering}  ! Employ divergence filtering
alpha_divfilt = {self.alpha_divfilt}  ! Pedrizzetti relaxation coefficient
diffusion = {self.diffusion}  ! Employ vorticity diffusion
turbulent_viscosity = {self.turbulent_viscosity}  ! Employ turbulent viscosity
penetration_avoidance = {self.penetration_avoidance}  ! Employ penetration avoidance
penetration_avoidance_check_radius = {self.penetration_avoidance_check_radius}  ! Check radius for penetration avoidance
penetration_avoidance_element_radius = {self.penetration_avoidance_element_radius}  ! Element impact radius for penetration avoidance
viscosity_effects = {self.viscosity_effects}  ! Simulate viscosity effects
particles_redistribution = {self.particles_redistribution}  ! Employ particles redistribution
octree_level_solid = {self.octree_level_solid}  ! Level at which the panels are considered for particles redistribution
particles_redistribution_ratio = {self.particles_redistribution_ratio}  ! How many times a particle need to be smaller than the average of the cell to be eliminated

! ----- HCAS -----
HCAS = {self.HCAS}  ! Hover Convergence Augmentation System
HCAS_time = {self.HCAS_time}  ! HCAS deployment time
HCAS_velocity = {self.HCAS_velocity}  ! HCAS velocity

! ----- Variable wind -----
time_varying_u_inf = {self.time_varying_u_inf}  ! Use time-varying free stream velocity
non_uniform_u_inf = {self.non_uniform_u_inf}  ! Use non-uniform free stream velocity
non_uniform_u_inf_dir = {self.non_uniform_u_inf_dir}  ! Direction of variation of non-uniform u_inf
u_inf_file = {self.u_inf_file}  ! File containing time/coordinates + variable Ux, Uy, Uz
gust = {self.gust}  ! Gust perturbation
gust_type = {self.gust_type}  ! Gust model
gust_origin = {self.gust_origin}  ! Gust origin point
gust_front_direction = {self.gust_front_direction}  ! Gust front direction vector
gust_front_speed = {self.gust_front_speed}  ! Gust front speed
gust_u_des = {self.gust_u_des}
gust_perturbation_direction = (/{self.gust_perturbation_direction[0]} , {self.gust_perturbation_direction[1]} , {self.gust_perturbation_direction[2]}/) 
gust_gradient = {self.gust_gradient}
gust_start_time = {self.gust_start_time}
        '''
    
    def SaveToFile(self, file_path):
        with open(file_path, "w") as file:
            for line in self.content.splitlines():
                # Check if the line is not empty or does not contain "None"
                if "None" not in line:  
                    file.write(line + "\n")  # Write the line followed by a newline
        print(f"File '{file_path}' has been created.")


def CMPart(ref_path, test_path, tol):

    sol_dsets = ['/ParticleWake/WakePoints', '/ParticleWake/WakeVort'] 

    ref_file  = h5py.File(ref_path, 'r')
    test_file = h5py.File(test_path, 'r')

    for idx, dset_name in enumerate(sol_dsets):

        ref_data = np.array(ref_file[dset_name])
        test_data = np.array(test_file[dset_name])

        err = np.linalg.norm(test_data-ref_data)/np.linalg.norm(ref_data) 
        print('Difference on ', dset_name,': ',err)
        if err > tol:
            raise TypeError('Test Failed!')

    return None

def CMPanel(ref_path, test_path, n_comp, tol):

    sol_dsets = []
    
    for i in range(1, n_comp+1):
        sol_dsets.append('/Components/Comp'+str(i).zfill(3)+'/Solution/Vort')
        sol_dsets.append('/Components/Comp'+str(i).zfill(3)+'/Solution/Pres')

    print(sol_dsets)
    ref_file  = h5py.File(ref_path, 'r')
    test_file = h5py.File(test_path, 'r')

    for idx, dset_name in enumerate(sol_dsets):

        ref_data = np.array(ref_file[dset_name])
        test_data = np.array(test_file[dset_name])

        err = np.linalg.norm(test_data-ref_data)/np.linalg.norm(ref_data) 
        print('Difference on ', dset_name,': ',err)
        if err > tol:
            raise TypeError('Test Failed!')

    return None


def LaunchDUST(path_dust, path_in):
    print(path_dust + " " + path_in)
    os.system(path_dust + " " + path_in)
    return None
#input = Launcher()
#input.tstart = 10000
#input.GenerateDUST()
#input.SaveToFile('./dust_test.in')
#