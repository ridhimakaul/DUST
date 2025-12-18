#!/usr/bin/env python3
"""
DUST Runner Utilities.

This module provides functions to run DUST (Delft University Simulation Tool)
 preprocessor, solver, and postprocessor in a controlled environment.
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
class DustConfig:
    """Configuration for DUST simulation.
    
    Attributes:
        dust_pre_input: Input file for DUST preprocessor
        dust_input: Input file for DUST solver
        working_dir: Working directory for DUST execution
    """
    dust_pre_input: str
    dust_input: str
    working_dir: str
    
    def __post_init__(self) -> None:
        """Validate configuration."""
        work_path = Path(self.working_dir)
        if not work_path.exists():
            raise FileNotFoundError(f"Working directory not found: {self.working_dir}")
        if not work_path.is_dir():
            raise NotADirectoryError(f"Not a directory: {self.working_dir}")


def run_dust_pre(config: DustConfig) -> bool:
    """Run DUST preprocessor.
    
    Changes to the DUST working directory and executes the dust_pre
    command with the specified input file.
    
    Args:
        config: DUST configuration containing working directory and input files
        
    Returns:
        bool: True if successful, False otherwise
    """
    dust_path = Path(config.working_dir)
    original_dir = Path.cwd()
    
    try:
        os.chdir(dust_path)
        logger.info(f"Running DUST preprocessor with input: {config.dust_pre_input}")
        
        result = subprocess.run(
            ['dust_pre', config.dust_pre_input],
            check=True,
            capture_output=True,
            text=True
        )
        
        logger.info("DUST preprocessor completed successfully")
        if result.stdout:
            logger.debug(f"Output: {result.stdout}")
        
        return True
        
    except subprocess.CalledProcessError as e:
        logger.error(f"DUST preprocessor failed: {e}")
        if e.stderr:
            logger.error(f"Error output: {e.stderr}")
        return False
        
    except FileNotFoundError:
        logger.error("dust_pre executable not found. Is DUST installed?")
        return False
        
    except Exception as e:
        logger.error(f"Unexpected error running DUST preprocessor: {e}")
        return False
        
    finally:
        os.chdir(original_dir)


def run_dust(config: DustConfig, background: bool = True) -> Optional['subprocess.Popen[str]']:
    """Run DUST solver.
    
    Changes to the DUST working directory and executes the dust
    command with the specified input file, optionally in background mode.
    
    Args:
        config: DUST configuration containing working directory and input files
        background: Run solver in background (default: True)
        
    Returns:
        subprocess.Popen: Process handle if background=True, None otherwise
    """
    dust_path = Path(config.working_dir)
    original_dir = Path.cwd()
    
    try:
        os.chdir(dust_path)
        logger.info(f"Running DUST solver with input: {config.dust_input}")
        
        if background:
            # Run in background
            process = subprocess.Popen(
                ['dust', config.dust_input],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True
            )
            logger.info(f"DUST solver started in background (PID: {process.pid})")
            return process
        else:
            # Run and wait for completion
            result = subprocess.run(
                ['dust', config.dust_input],
                check=True,
                capture_output=True,
                text=True
            )
            logger.info("DUST solver completed successfully")
            if result.stdout:
                logger.debug(f"Output: {result.stdout}")
            return None
        
    except subprocess.CalledProcessError as e:
        logger.error(f"DUST solver failed: {e}")
        if e.stderr:
            logger.error(f"Error output: {e.stderr}")
        return None
        
    except FileNotFoundError:
        logger.error("dust executable not found. Is DUST installed?")
        return None
        
    except Exception as e:
        logger.error(f"Unexpected error running DUST solver: {e}")
        return None
        
    finally:
        os.chdir(original_dir)


def run_dust_post(working_dir: Optional[str] = None) -> bool:
    """Run DUST postprocessor.
    
    Executes the dust_post command in the specified or current directory.
    
    Args:
        working_dir: Optional working directory for postprocessor
        
    Returns:
        bool: True if successful, False otherwise
    """
    original_dir = Path.cwd()
    
    try:
        if working_dir:
            os.chdir(working_dir)
            logger.info(f"Running DUST postprocessor in: {working_dir}")
        else:
            logger.info("Running DUST postprocessor")
        
        result = subprocess.run(
            ['dust_post'],
            check=True,
            capture_output=True,
            text=True
        )
        
        logger.info("DUST postprocessor completed successfully")
        if result.stdout:
            logger.debug(f"Output: {result.stdout}")
        
        return True
        
    except subprocess.CalledProcessError as e:
        logger.error(f"DUST postprocessor failed: {e}")
        if e.stderr:
            logger.error(f"Error output: {e.stderr}")
        return False
        
    except FileNotFoundError:
        logger.error("dust_post executable not found. Is DUST installed?")
        return False
        
    except Exception as e:
        logger.error(f"Unexpected error running DUST postprocessor: {e}")
        return False
        
    finally:
        os.chdir(original_dir)