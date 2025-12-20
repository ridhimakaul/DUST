#!/bin/bash
dust_pre
dust dust_cpu.in > log_cpu.log
dust dust_gpu.in > log_gpu.log
python compare_cpu_gpu.py