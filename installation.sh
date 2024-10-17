#!/bin/bash

# Update and upgrade system
sudo apt update && sudo apt upgrade -y

# Detect the Ubuntu version (jammy, focal, etc.)
UBUNTU_VERSION=$(lsb_release -cs)

# Install essential compilers and libraries
sudo apt install -y gcc g++ gfortran cmake cmake-curses-gui liblapack-dev libblas-dev libopenblas-dev libopenblas0 libcgns-dev libhdf5-dev \
libltdl-dev libsuitesparse-dev libnetcdf-dev libnetcdf-c++4-dev python-is-python3 python3-pip python3-numpy python3-venv swig autoconf automake libtool autotools-dev

# Install preCICE library
wget https://github.com/precice/precice/releases/download/v3.1.2/libprecice3_3.1.2_${UBUNTU_VERSION}.deb
sudo apt install -y ./libprecice3_3.1.2_${UBUNTU_VERSION}.deb

# Clone and build the Dust project
git clone https://public.gitlab.polimi.it/DAER/dust.git
DUST_DIR=$(pwd)/dust  # Store the Dust folder path
cd dust || exit
git checkout develop
mkdir build && cd build
cmake ..
sudo make install
cd ../..

# Clone and build the MBDyn project
git clone https://public.gitlab.polimi.it/DAER/mbdyn.git
cd mbdyn || exit
git checkout develop

# Run the bootstrap script for MBDyn
sh bootstrap.sh

# Configure the build options for MBDyn
./configure --enable-netcdf --with-lapack --enable-python

# Build and install MBDyn
make -j8
sudo make install

# Add MBDyn to the system PATH by updating .bashrc
echo 'export PATH="/usr/local/mbdyn/bin:$PATH"' >> ~/.bashrc

# Add Dust utils/adapter to PYTHONPATH by updating .bashrc
echo "export PYTHONPATH=\"$DUST_DIR/utils/adapter:\$PYTHONPATH\"" >> ~/.bashrc

# Source .bashrc to update the current session
source ~/.bashrc

# Create and activate a Python virtual environment
python3 -m venv .venv
source .venv/bin/activate

# Install pyprecice in the virtual environment
pip install pyprecice
