#!/usr/bin/env python3
"""
MBDyn Interface for PreCICE coupling.

This module provides an interface to MBDyn's mbc_py communication layer,
handling kinematics and force exchange between MBDyn and coupled solvers.
"""

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Optional

import numpy as np
from mbc_py_interface import mbcNodal

# Configure logging
logger = logging.getLogger(__name__)


@dataclass
class SocketConfig:
    """Configuration for MBDyn-mbc_py socket communication.
    
    Attributes:
        path: Unix socket path
        host: Host address for TCP socket
        port: Port number for TCP socket
        timeout: Connection timeout in seconds
        verbose: Verbosity level (0=quiet, 1=verbose)
        data_and_next: Data exchange mode flag
        refnode: Reference node ID
        nnodes: Number of nodes
        labels: Node labeling flag
        rot: Rotation representation format (default: 0x100)
        accels: Include accelerations flag
    """
    path: str = ""
    host: str = ""
    port: int = 0
    timeout: int = -1
    verbose: int = 0
    data_and_next: int = 1
    refnode: int = 0
    nnodes: int = 1
    labels: int = 0
    rot: int = 0x100
    accels: int = 0
    
    def __post_init__(self) -> None:
        """Validate configuration after initialization."""
        if self.nnodes < 1:
            raise ValueError(f"Number of nodes must be positive, got {self.nnodes}")
        if self.verbose not in (0, 1):
            logger.warning(f"Unusual verbose level: {self.verbose}")
        logger.debug(f"SocketConfig initialized with {self.nnodes} nodes")


@dataclass
class FieldData:
    """Data structure for a single coupling field.
    
    Attributes:
        field_type: Type of field ('vector' or 'scalar')
        io_mode: I/O mode ('read' or 'write')
        data: Numpy array containing field data
    """
    field_type: str
    io_mode: str
    data: np.ndarray = field(default_factory=lambda: np.array([]))
    
    def __post_init__(self) -> None:
        """Validate field configuration."""
        if self.field_type not in ('vector', 'scalar'):
            raise ValueError(f"Invalid field_type: {self.field_type}")
        if self.io_mode not in ('read', 'write'):
            raise ValueError(f"Invalid io_mode: {self.io_mode}")


class MBDynInterface:
    """MBDyn interface for collecting kinematics and forces.
    
    This class manages the communication between MBDyn and the PreCICE
    coupling library, handling the exchange of kinematic data and forces.
    
    Attributes:
        SPATIAL_DIM: Number of spatial dimensions (3D)
        initialized: Whether the interface has been initialized
        socket: Socket configuration
        nodal: MBDyn nodal communication interface
        rr: Reference node positions
        data: Dictionary of field data for coupling
    """
    
    # Dimensions for spatial data
    SPATIAL_DIM = 3
    
    def __init__(self) -> None:
        """Initialize the MBDyn interface with default data structures."""
        self.initialized = False
        self.socket: Optional[SocketConfig] = None
        self.nodal: Optional[mbcNodal] = None
        self.rr: Optional[np.ndarray] = None
        
        # Data structure for all exchangeable fields using FieldData dataclass
        self.data: Dict[str, FieldData] = {
            "Position": FieldData(field_type="vector", io_mode="write"),
            "Velocity": FieldData(field_type="vector", io_mode="write"),
            "Rotation": FieldData(field_type="vector", io_mode="write"),
            "AngularVelocity": FieldData(field_type="vector", io_mode="write"),
            "Force": FieldData(field_type="vector", io_mode="read"),
            "Moment": FieldData(field_type="vector", io_mode="read"),
        }
    
    def initialize(
        self,
        path: str = '.mbdyn/mbdyn.sock',
        verbose: int = 0,
        nnodes: int = 1,
        accels: int = 0,
        forceType: str = 'Nodal',
        dumpAuxFile: bool = False,
        dumpAuxFilen: str = './../nnodes.dat'
    ) -> None:
        """Initialize the MBDyn communication interface.
        
        Sets up the socket connection, negotiates communication parameters,
        and initializes data structures for kinematic and force exchange.
        
        Args:
            path: Path to the MBDyn socket file
            verbose: Verbosity level (0=quiet, 1=verbose)
            nnodes: Number of structural nodes
            accels: Include accelerations in data exchange
            forceType: Type of force exchange ('Nodal' only for now)
            dumpAuxFile: Write auxiliary file with node count
            dumpAuxFilen: Auxiliary file path
            
        Raises:
            NotImplementedError: If forceType is not 'Nodal'
            RuntimeError: If negotiation or initialization fails
        """
        # Initialize socket communication using dataclass
        self.socket = SocketConfig(
            path=path,
            verbose=verbose,
            nnodes=nnodes,
            accels=accels
        )
        logger.info(f"Socket initialized with {self.socket.nnodes} nodes")
        
        if forceType != 'Nodal':
            raise NotImplementedError(
                f"Force type '{forceType}' not implemented. "
                "Only 'Nodal' is currently supported."
            )
        
        try:
            # Create MBDyn nodal interface
            self.nodal = mbcNodal(
                self.socket.path,
                self.socket.host,
                self.socket.port,
                self.socket.timeout,
                self.socket.verbose,
                self.socket.data_and_next,
                self.socket.refnode,
                self.socket.nnodes,
                self.socket.labels,
                self.socket.rot,
                self.socket.accels
            )
            
            # Negotiate communication and receive initial kinematics
            logger.info("Negotiating MBDyn communication")
            self.nodal.negotiate()
            self.nodal.recv()
            logger.info("Initial kinematics received from MBDyn")
            
            # Write auxiliary file if requested
            if dumpAuxFile:
                aux_path = Path(dumpAuxFilen)
                aux_path.write_text(str(self.socket.nnodes))
                logger.info(f"Wrote node count to {aux_path}")
            
            # Initialize data structures
            n = self.socket.nnodes
            nd = self.SPATIAL_DIM
            
            # Store received kinematic data
            self.data["Position"].data = np.reshape(self.nodal.n_x, (n, nd))
            self.data["Velocity"].data = np.reshape(self.nodal.n_xp, (n, nd))
            self.data["Rotation"].data = np.reshape(self.nodal.n_theta, (n, nd))
            self.data["AngularVelocity"].data = np.reshape(self.nodal.n_omega, (n, nd))
            
            # Initialize force/moment fields
            self.data["Force"].data = np.zeros((n, nd))
            self.data["Moment"].data = np.zeros((n, nd))
            
            # Initialize nodal force/moment arrays
            self.nodal.n_f[:] = 0.0
            self.nodal.n_m[:] = 0.0
            
            self.initialized = True
            logger.info("MBDyn interface initialized successfully")
            
        except Exception as e:
            logger.error(f"Failed to initialize MBDyn interface: {e}")
            raise RuntimeError(f"MBDyn initialization failed: {e}") from e

    def finalize(self) -> None:
        """Finalize and clean up the MBDyn interface.
        
        Destroys the nodal communication interface and releases resources.
        """
        if self.nodal is not None:
            try:
                self.nodal.destroy()
                logger.info("MBDyn interface finalized")
            except Exception as e:
                logger.warning(f"Error during finalization: {e}")
        self.initialized = False
    
    def refConfigNodes(self, filen: str = './refConfigNodes.in') -> np.ndarray:
        """Load reference configuration of structural nodes.
        
        Reads node positions from a file and stores them for use in
        coupling initialization.
        
        Args:
            filen: Path to reference configuration file
            
        Returns:
            numpy.ndarray: Node positions (shape: [nnodes, 3])
            
        Raises:
            FileNotFoundError: If configuration file doesn't exist
            ValueError: If file format is invalid
        """
        config_path = Path(filen)
        
        if not config_path.exists():
            raise FileNotFoundError(f"Configuration file not found: {filen}")
        
        try:
            rr = np.loadtxt(fname=filen)
            
            # Ensure 2D array format (handle single node case)
            if len(rr.shape) == 1:
                rr = rr.reshape(1, self.SPATIAL_DIM)
            
            self.rr = rr
            logger.info(f"Loaded {rr.shape[0]} node(s) from {filen}")
            return rr
            
        except Exception as e:
            logger.error(f"Failed to load configuration from {filen}: {e}")
            raise ValueError(f"Invalid configuration file format: {e}") from e
