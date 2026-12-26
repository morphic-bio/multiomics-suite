#!/usr/bin/env python3
"""Write a .npy array as the raw little-endian file the probe reads.

  npy_to_raw.py IN.npy OUT [dtype]     dtype: float32 (default: the array's own), float64, int32, ...
"""
import sys

import numpy as np

a = np.load(sys.argv[1])
if len(sys.argv) > 3:
    a = a.astype(sys.argv[3])
np.ascontiguousarray(a).tofile(sys.argv[2])
print(sys.argv[2], a.dtype, a.shape)
