#!/usr/bin/env python3
"""
MBDyn Runner Utilities.

This module provides functions to run MBDyn (MultiBody Dynamics)
simulations in both coupled and standalone modes.
"""

import os
import logging
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

# Configure logging
logger = logging.getLogger(__name__)


@dataclass
class MBDynConfig:
    """Configuration for MBDyn simulation.
    
    Attributes:
        model_file: Path to MBDyn model file (relative to working_dir)
        output_basename: Output file base name (without extension)
        working_dir: Working directory for MBDyn execution
        coupled: Run in coupled mode (background process)
    """
    model_file: str
    output_basename: str
    working_dir: str
    coupled: bool = False
    
    def __post_init__(self) -> None:
        """Validate configuration."""
        work_path = Path(self.working_dir)
        if not work_path.exists():
            raise FileNotFoundError(f"Working directory not found: {self.working_dir}")
        if not work_path.is_dir():
            raise NotADirectoryError(f"Not a directory: {self.working_dir}")
        
        model_path = work_path / self.model_file
        if not model_path.exists():
            raise FileNotFoundError(f"Model file not found: {model_path}")
    
    @property
    def model_path(self) -> Path:
        """Get full path to model file."""
        return Path(self.working_dir) / self.model_file


def run_mbdyn(config: MBDynConfig) -> Optional['subprocess.Popen[str]']:
    """Run MBDyn simulation.
    
    Executes MBDyn with the specified model file and output configuration.
    When coupled mode is enabled, MBDyn runs in the background to allow
    communication with coupled solvers.
    
    Args:
        config: MBDyn configuration with model file, output, and execution mode
        
    Returns:
        subprocess.Popen: Process handle if coupled=True, None otherwise
        
    Raises:
        FileNotFoundError: If working directory or model file doesn't exist
        RuntimeError: If MBDyn execution fails
    """
    mbdyn_path = Path(config.working_dir)
    original_dir = Path.cwd()
    
    try:
        os.chdir(mbdyn_path)
        logger.info(f"Running MBDyn with model: {config.model_file}")
        logger.info(f"Output base name: {config.output_basename}")
        logger.info(f"Coupled mode: {config.coupled}")
        
        # Build command
        cmd = ['mbdyn', config.model_file, '-o', config.output_basename]
        
        if config.coupled:
            # Run in background for coupled simulations
            process = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True
            )
            logger.info(f"MBDyn started in coupled mode (PID: {process.pid})")
            return process
        else:
            # Run and wait for completion
            result = subprocess.run(
                cmd,
                check=True,
                capture_output=True,
                text=True
            )
            logger.info("MBDyn completed successfully")
            if result.stdout:
                logger.debug(f"Output: {result.stdout}")
            return None
        
    except subprocess.CalledProcessError as e:
        logger.error(f"MBDyn execution failed: {e}")
        if e.stderr:
            logger.error(f"Error output: {e.stderr}")
        raise RuntimeError(f"MBDyn execution failed: {e}") from e
        
    except FileNotFoundError:
        logger.error("mbdyn executable not found. Is MBDyn installed?")
        raise RuntimeError("mbdyn executable not found") from None
        
    except Exception as e:
        logger.error(f"Unexpected error running MBDyn: {e}")
        raise RuntimeError(f"MBDyn execution error: {e}") from e
        
    finally:
        os.chdir(original_dir)
        logger.debug(f"Restored working directory to: {original_dir}")
