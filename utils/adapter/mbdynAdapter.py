#!/usr/bin/env python3
"""
MBDyn PreCICE Adapter.

This module implements the coupling adapter between MBDyn and PreCICE,
managing data exchange and time stepping for coupled simulations.
"""

import os
import time
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Any, Optional, List, Tuple

import numpy as np
import precice

# Configure logging
logger = logging.getLogger(__name__)


@dataclass
class MeshConfig:
    """Configuration for coupling mesh.
    
    Attributes:
        name: Name of the mesh
        nodes: Node coordinates array
        node_ids: PreCICE vertex IDs
        nnodes: Number of nodes
        dim: Spatial dimension
    """
    name: str
    nodes: np.ndarray = field(default_factory=lambda: np.array([]))
    node_ids: np.ndarray = field(default_factory=lambda: np.array([]))
    nnodes: int = 0
    dim: int = 3
    
    def __post_init__(self) -> None:
        """Validate mesh configuration."""
        if self.nnodes < 0:
            raise ValueError(f"Number of nodes must be non-negative, got {self.nnodes}")
        if self.dim not in (2, 3):
            raise ValueError(f"Dimension must be 2 or 3, got {self.dim}")


@dataclass
class CouplingField:
    """Configuration for a coupling field.
    
    Attributes:
        name: Name of the field
        field_type: Type of field ('vector' or 'scalar')
        io_mode: I/O mode ('read' or 'write')
    """
    name: str
    field_type: str
    io_mode: str
    
    def __post_init__(self) -> None:
        """Validate field configuration."""
        if self.field_type not in ('vector', 'scalar'):
            raise ValueError(f"Invalid field_type: {self.field_type}")
        if self.io_mode not in ('read', 'write'):
            raise ValueError(f"Invalid io_mode: {self.io_mode}")
    
    def is_readable(self) -> bool:
        """Check if field is readable from coupled solver."""
        return self.io_mode == 'read'
    
    def is_writable(self) -> bool:
        """Check if field is writable to coupled solver."""
        return self.io_mode == 'write'


@dataclass
class ParticipantConfig:
    """Configuration for PreCICE participant.
    
    Attributes:
        name: Participant name
        mesh: Mesh configuration
        fields: Dictionary of coupling fields
    """
    name: str
    mesh: MeshConfig
    fields: Dict[str, CouplingField] = field(default_factory=dict)


class MBDynAdapter:
    """Adapter for coupling MBDyn with other solvers via PreCICE.
    
    This class manages the PreCICE participant interface, handles data
    exchange between MBDyn and coupled solvers, and controls the coupling
    time stepping.
    
    Attributes:
        mbd: MBDyn interface instance
        interface: PreCICE participant interface
        config: Participant configuration using dataclass
        debug: Debug mode flag
    """
    
    # Constants
    SPATIAL_DIM = 3
    PARTICIPANT_NAME = 'MBDyn'
    MESH_NAME = 'MBDynNodes'
    
    # Exchangeable fields configuration
    FIELD_CONFIG: List[Tuple[str, str, str]] = [
        ('Position', 'vector', 'write'),
        ('Velocity', 'vector', 'write'),
        ('Rotation', 'vector', 'write'),
        ('AngularVelocity', 'vector', 'write'),
        ('Force', 'vector', 'read'),
        ('Moment', 'vector', 'read'),
    ]
    
    def __init__(
        self,
        mbdInterface,
        config_file_name: str = './../precice-config.xml',
        debug: bool = False
    ) -> None:
        """Initialize the MBDyn-PreCICE adapter.
        
        Args:
            mbdInterface: Initialized MBDyn interface instance
            config_file_name: Path to PreCICE configuration XML file
            debug: Enable debug output
            
        Raises:
            RuntimeError: If PreCICE initialization fails
        """
        self.debug = debug
        self.mbd = mbdInterface
        
        # Initialize participant configuration using dataclass
        mesh_config = MeshConfig(name=self.MESH_NAME, dim=self.SPATIAL_DIM)
        self.config = ParticipantConfig(
            name=self.PARTICIPANT_NAME,
            mesh=mesh_config,
            fields={}
        )
        
        try:
            # Initialize PreCICE interface
            logger.info(f"Initializing PreCICE participant: {self.config.name}")
            comm_rank = 0
            comm_size = 1
            
            self.interface = precice.Participant(
                self.config.name,
                config_file_name,
                comm_rank,
                comm_size
            )
            
            # Get mesh dimensions from PreCICE
            self.dim = self.interface.get_mesh_dimensions(self.config.mesh.name)
            logger.info(f"Mesh dimensions: {self.dim}")
            
            # Configure fields for data exchange
            self._setup_fields()
            
            # Setup mesh and vertices
            self._setup_mesh()
            
            # Initialize PreCICE
            logger.info("Initializing PreCICE coupling")
            self.interface.initialize()
            logger.info("PreCICE adapter initialized successfully")
            
            if self.debug:
                self._log_configuration()
                
        except Exception as e:
            logger.error(f"Failed to initialize PreCICE adapter: {e}")
            raise RuntimeError(f"PreCICE adapter initialization failed: {e}") from e
    
    def _setup_fields(self) -> None:
        """Configure data fields for coupling."""
        for field_name, field_type, field_io in self.FIELD_CONFIG:
            mbd_field = self.mbd.data[field_name]
            self.config.fields[field_name] = CouplingField(
                name=field_name,
                field_type=mbd_field.field_type,
                io_mode=mbd_field.io_mode
            )
        logger.debug(f"Configured {len(self.config.fields)} coupling fields")
    
    def _setup_mesh(self) -> None:
        """Setup mesh vertices for PreCICE coupling."""
        # Set node coordinates from reference configuration
        self.config.mesh.nodes = self.mbd.rr
        self.config.mesh.nnodes = self.mbd.data['Position'].data.shape[0]
        self.config.mesh.dim = self.mbd.data['Position'].data.shape[1]
        
        # Register mesh vertices with PreCICE
        self.config.mesh.node_ids = self.interface.set_mesh_vertices(
            self.config.mesh.name,
            self.config.mesh.nodes
        )
        
        logger.info(f"Registered {self.config.mesh.nnodes} mesh vertices")
        
        if self.debug:
            for i in range(self.mbd.socket.nnodes):
                logger.debug(
                    f"Node {i}: ID={self.config.mesh.node_ids[i]}, "
                    f"pos={self.config.mesh.nodes[i, :]}"
                )
    
    def _log_configuration(self) -> None:
        """Log adapter configuration for debugging."""
        logger.debug(f"Participant: {self.config.name}")
        logger.debug(f"Mesh: {self.config.mesh.name}")
        logger.debug(f"Fields: {list(self.config.fields.keys())}")



    def runPreCICE(self, dt_set: float) -> None:
        """Run the PreCICE coupled simulation.
        
        Main coupling loop that handles data exchange, time stepping,
        and checkpointing for implicit coupling schemes.
        
        Args:
            dt_set: Desired time step size
            
        Raises:
            RuntimeError: If communication with MBDyn fails
        """
        n = self.mbd.socket.nnodes
        nd = self.SPATIAL_DIM
        
        # Initialize simulation parameters
        t = 0.0
        niter = 0
        start_time = None
        
        # Checkpoint storage for implicit coupling
        checkpoint: Dict[str, np.ndarray] = {}
        
        logger.info("Starting PreCICE coupling loop")
        
        try:
            while self.interface.is_coupling_ongoing():
                niter += 1
                
                # Start timing for first iteration
                if niter == 1:
                    start_time = time.time()
                
                logger.info(f"Iteration {niter}")
                
                # Save checkpoint if required by coupling scheme
                if self.interface.requires_writing_checkpoint():
                    checkpoint = {
                        'Position': self.mbd.data['Position'].data.copy(),
                        'Velocity': self.mbd.data['Velocity'].data.copy(),
                        'Rotation': self.mbd.data['Rotation'].data.copy(),
                        'AngularVelocity': self.mbd.data['AngularVelocity'].data.copy()
                    }
                    logger.debug("Checkpoint saved")
                
                # Transfer forces and moments to MBDyn
                for i in range(n):
                    self.mbd.nodal.n_f[i*nd:(i+1)*nd] = self.mbd.data['Force'].data[i, :]
                    self.mbd.nodal.n_m[i*nd:(i+1)*nd] = self.mbd.data['Moment'].data[i, :]
                
                # Get actual time step (limited by PreCICE)
                dt_precice = self.interface.get_max_time_step_size()
                dt = min(dt_set, dt_precice)
                logger.debug(f"Time step: {dt}")
                
                # Send forces to MBDyn and receive new kinematics
                if self.mbd.nodal.send(False):
                    logger.warning("MBDyn signaled end of simulation")
                    break
                
                if self.mbd.nodal.recv():
                    logger.error("Failed to receive data from MBDyn")
                    break
                
                # Update kinematic data from MBDyn
                self.mbd.data['Position'].data = np.reshape(self.mbd.nodal.n_x, (n, nd))
                self.mbd.data['Velocity'].data = np.reshape(self.mbd.nodal.n_xp, (n, nd))
                self.mbd.data['Rotation'].data = np.reshape(self.mbd.nodal.n_theta, (n, nd))
                self.mbd.data['AngularVelocity'].data = np.reshape(self.mbd.nodal.n_omega, (n, nd))
                
                # Write data to coupled solver
                self._write_coupling_data()
                logger.debug("Sent data to coupled solver")
                
                # Advance coupling
                self.interface.advance(dt)
                
                # Read data from coupled solver
                self._read_coupling_data(dt)
                logger.debug("Received data from coupled solver")
                
                # Handle checkpointing for implicit coupling
                if self.interface.requires_reading_checkpoint():
                    # Restore checkpoint (iteration not converged)
                    logger.debug("Restoring checkpoint")
                    for field_name, data in checkpoint.items():
                        self.mbd.data[field_name].data = data.copy()
                else:
                    # Time step converged - finalize and advance
                    if self.mbd.nodal.send(True):
                        logger.warning("MBDyn signaled end of simulation")
                        break
                    
                    if self.mbd.nodal.recv():
                        logger.error("Failed to receive data from MBDyn")
                        break
                    
                    t += dt
                    
                    # Log progress
                    if start_time:
                        elapsed = time.time() - start_time
                        logger.info(f"Elapsed time: {elapsed:.6f} s")
                        start_time = None
                    
                    logger.info(f"Simulation time: {t:.6f}")
                    niter = 0
            
            logger.info("Coupling loop completed")
            
        except Exception as e:
            logger.error(f"Error during coupling loop: {e}")
            raise RuntimeError(f"Coupling loop failed: {e}") from e
        
        finally:
            # Finalize PreCICE
            logger.info("Finalizing PreCICE coupling")
            self.interface.finalize()
            
            # Clean up MBDyn communication
            self.mbd.nodal.destroy()
            logger.info("Coupling finalized")
    
    def _write_coupling_data(self) -> None:
        """Write data fields to coupled solver via PreCICE."""
        for field_name, field_info in self.config.fields.items():
            if field_info.is_writable():
                self.interface.write_data(
                    self.config.mesh.name,
                    field_info.name,
                    self.config.mesh.node_ids,
                    self.mbd.data[field_name].data
                )
    
    def _read_coupling_data(self, dt: float) -> None:
        """Read data fields from coupled solver via PreCICE.
        
        Args:
            dt: Time step size for reading
        """
        for field_name, field_info in self.config.fields.items():
            if field_info.is_readable():
                self.mbd.data[field_name].data = self.interface.read_data(
                    self.config.mesh.name,
                    field_info.name,
                    self.config.mesh.node_ids,
                    dt
                )


