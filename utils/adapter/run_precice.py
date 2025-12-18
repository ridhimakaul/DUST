#!/usr/bin/env python3
"""
PreCICE adapter for MBDyn coupling.

This module provides functionality to couple MBDyn with other solvers
using the PreCICE coupling library.
"""

import os
import sys
import tempfile
import logging
from pathlib import Path

# Set path for MBDyn support for python communication
sys.path.append('/usr/local/mbdyn/libexec/mbpy')

from mbdynInterface import MBDynInterface
from mbdynAdapter import MBDynAdapter

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def cleanup(path2mbdyn: str, path2dust: str, path2precice: str) -> None:
    """
    Clean up PreCICE simulation artifacts and temporary files.
    
    Args:
        path2mbdyn: Path to MBDyn working directory
        path2dust: Path to DUST working directory
        path2precice: Path to PreCICE working directory
    """
    mbdyn_path = Path(path2mbdyn)
    dust_path = Path(path2dust)
    precice_path = Path(path2precice)
    
    # Clean MBDyn artifacts
    mbdyn_files = [
        mbdyn_path / 'precice-MBDyn-events.json',
        mbdyn_path / 'precice-MBDyn-iterations.log',
    ]
    
    for file_path in mbdyn_files:
        if file_path.exists():
            try:
                file_path.unlink()
                logger.info(f"Removed {file_path}")
            except OSError as e:
                logger.warning(f"Failed to remove {file_path}: {e}")
    
    # Clean __pycache__
    pycache = mbdyn_path / '__pycache__'
    if pycache.is_dir():
        try:
            import shutil
            shutil.rmtree(pycache)
            logger.info(f"Removed {pycache}")
        except OSError as e:
            logger.warning(f"Failed to remove {pycache}: {e}")
    
    # Remove temporary MBDyn folders
    mbdyn_temp_pattern = mbdyn_path / 'mbdyn'
    if mbdyn_temp_pattern.exists():
        for temp_dir in mbdyn_temp_pattern.glob('.mbdyn_*'):
            try:
                import shutil
                shutil.rmtree(temp_dir)
                logger.info(f"Removed {temp_dir}")
            except OSError as e:
                logger.warning(f"Failed to remove {temp_dir}: {e}")
    
    # Clean DUST artifacts
    dust_files = [
        dust_path / 'precice-dust-convergence.log',
        dust_path / 'precice-dust-events.json',
        dust_path / 'precice-dust-iterations.log',
    ]
    
    for file_path in dust_files:
        if file_path.exists():
            try:
                file_path.unlink()
                logger.info(f"Removed {file_path}")
            except OSError as e:
                logger.warning(f"Failed to remove {file_path}: {e}")
    
    # Clean PreCICE artifacts
    precice_run_dir = precice_path / 'precice-run'
    if precice_run_dir.is_dir():
        try:
            import shutil
            shutil.rmtree(precice_run_dir)
            logger.info(f"Removed {precice_run_dir}")
        except OSError as e:
            logger.warning(f"Failed to remove {precice_run_dir}: {e}")
    
    nnodes_file = precice_path / 'nnodes.dat'
    if nnodes_file.exists():
        try:
            nnodes_file.unlink()
            logger.info(f"Removed {nnodes_file}")
        except OSError as e:
            logger.warning(f"Failed to remove {nnodes_file}: {e}")


def setup_socket() -> str:
    """
    Set up a temporary socket for MBDyn communication.
    
    Creates a temporary directory and socket file path, then sets
    the MBSOCK environment variable for MBDyn to use.
    
    Returns:
        str: Path to the created socket file
    """
    tmpdir = tempfile.mkdtemp(prefix='.mbdyn_')
    socket_path = str(Path(tmpdir) / 'mbdyn.sock')
    os.environ['MBSOCK'] = socket_path
    logger.info(f"Socket path set to: {socket_path}")
    return socket_path

def run_precice(
    socket_path: str,
    dt: float,
    path2mbdyn: str,
    file_config: str,
    verbose: bool = False
) -> None:
    """
    Run PreCICE coupling simulation with MBDyn.
    
    This function initializes the MBDyn interface, sets up the PreCICE adapter,
    and runs the coupled simulation.
    
    Args:
        socket_path: Path to the MBDyn socket file
        dt: Time step for the simulation
        path2mbdyn: Path to MBDyn working directory
        file_config: Path to MBDyn configuration file
        verbose: Enable verbose output (default: False)
        
    Raises:
        RuntimeError: If initialization or coupling fails
    """
    original_dir = Path.cwd()
    mbdyn_path = Path(path2mbdyn)
    
    try:
        # Change to MBDyn working directory
        os.chdir(mbdyn_path)
        logger.info(f"Changed working directory to: {mbdyn_path}")
        
        # Initialize MBDyn interface
        logger.info("Initializing MBDyn interface")
        mbd_interface = MBDynInterface()
        
        # Get node configuration
        ref_config = mbd_interface.refConfigNodes(file_config)
        num_nodes = ref_config.shape[0]
        logger.info(f"Number of nodes: {num_nodes}")
        
        # Initialize socket for data exchange
        mbd_interface.initialize(
            path=socket_path,
            verbose=1 if verbose else 0,
            nnodes=num_nodes,
            accels=1,
            dumpAuxFile=True
        )
        
        # Verify node count
        if mbd_interface.socket.nnodes != num_nodes:
            logger.warning(
                f"Node count mismatch: expected {num_nodes}, "
                f"got {mbd_interface.socket.nnodes}"
            )
        
        # Initialize PreCICE adapter
        logger.info("Initializing MBDyn-PreCICE adapter")
        adapter = MBDynAdapter(mbd_interface)
        
        # Log adapter configuration if in debug mode
        if adapter.debug:
            logger.debug(f"Participant: {adapter.config.name}")
            logger.debug(f"Mesh: {adapter.config.mesh.name}")
            logger.debug(f"Fields: {list(adapter.config.fields.keys())}")
        
        # Run coupled simulation
        logger.info("Starting PreCICE coupled simulation")
        adapter.runPreCICE(dt)
        logger.info("PreCICE simulation completed successfully")
        
    except Exception as e:
        logger.error(f"Error during PreCICE simulation: {e}")
        raise RuntimeError(f"PreCICE coupling failed: {e}") from e
        
    finally:
        # Clean up environment variable
        if "MBSOCK" in os.environ:
            os.environ.pop("MBSOCK")
            logger.debug("Removed MBSOCK environment variable")
        
        # Restore original working directory
        os.chdir(original_dir)
        logger.info(f"Restored working directory to: {original_dir}") 
