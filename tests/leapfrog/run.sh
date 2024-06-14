#!/bin/bash
dust_test dust_cpu.in > log_cpu.log
dust_test dust_gpu.in > log_gpu.log 
python compare_cpu_gpu.py
