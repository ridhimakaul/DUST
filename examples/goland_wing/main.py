#!/usr/bin/env python3
"""
Goland Wing coupled simulation example.
"""

import os

from run_dust import run_dust_pre, run_dust, run_dust_post, DustConfig
from run_mbdyn import run_mbdyn, MBDynConfig
from run_precice import cleanup, setup_socket, run_precice

# ===========================================================================
# Configuration
# ===========================================================================

# Time step
dt = 0.001

# Paths
path2mbdyn = os.path.join('structure')
path2dust = os.path.join('dust')
path2precice = os.path.join('')

# MBDyn model
mbdyn_model = 'wing.mbd'

# Configure DUST
dust_config = DustConfig(
    dust_pre_input='dust_pre.in',
    dust_input='dust.in',
    working_dir=path2dust
)

# Configure MBDyn
mbdyn_config = MBDynConfig(
    model_file=mbdyn_model,
    output_basename='Output',
    working_dir=path2mbdyn,
    coupled=True
)

# ===========================================================================
# Run coupled simulation
# ===========================================================================

# Clean up previous .log and cached files
cleanup(path2mbdyn, path2dust, path2precice)

# Set up socket for MBDyn communication
socket_path = setup_socket()

# Run DUST preprocessor
run_dust_pre(dust_config)

# Run DUST solver in background
run_dust(dust_config, background=True)

# Run MBDyn in coupled mode (background)
run_mbdyn(mbdyn_config)

# Run PreCICE coupling
run_precice(socket_path, dt, path2mbdyn, file_config='refConfigNodes.in')

# Run DUST postprocessor
run_dust_post(working_dir=path2dust)
