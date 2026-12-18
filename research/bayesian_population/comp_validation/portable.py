"""Explicit nonfinite-control encoding for JSON artifacts, never target repair."""
import math
import numpy as np


def encode(value):
    if isinstance(value,dict):return {k:encode(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [encode(v) for v in value]
    if isinstance(value,np.ndarray):return encode(value.tolist())
    if isinstance(value,(float,np.floating)):
        if math.isnan(value):raise ValueError('NaN result requires an explicit failure record')
        if math.isinf(value):return 'infinity' if value>0 else '-infinity'
        return float(value)
    if isinstance(value,np.integer):return int(value)
    if isinstance(value,np.bool_):return bool(value)
    return value
