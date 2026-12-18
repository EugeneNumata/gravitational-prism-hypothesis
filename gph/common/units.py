import numpy as np
KM = 1000.
G_CM3 = 1000.
def positive(value, name):
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite")
    return float(value)
