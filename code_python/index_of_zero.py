import numpy as np

def index_of_zero(data_row):
    """
    Return 0-based indexes of intermediate zeros 
    and extincted (i.e., first final) zero (if existed).
    """
    data_row = np.asarray(data_row)

    zero_idx = np.flatnonzero(data_row == 0)
    positive_idx = np.flatnonzero(data_row > 0)
    
    if not len(positive_idx):
        return {
            "intermediate": [],
            "extincted": zero_idx[:1].tolist(),
        }

    last_positive_idx = positive_idx[-1]

    return {
        "intermediate": zero_idx[zero_idx < last_positive_idx].tolist(),
        "extincted": zero_idx[zero_idx > last_positive_idx][:1].tolist(),
    }
