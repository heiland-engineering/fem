#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Dec 13 13:46:15 2025

@author: stefan
"""

import shm_module
import numpy as np
import time

SIZE = 1

# Create shared memory
shm = shm_module.SharedMemory(SIZE,"specHeatCap", create=True)

data = 1.
shm.write(data)

print("Python wrote:", data)

while True:
    read_back = shm.read()
    print("Python reads:", read_back)
    time.sleep(1)
