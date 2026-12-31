import numpy as np
import stdatamodels.jwst.datamodels as dm


def foreoptics_ref_model_func(xstart=50, ystart=0, shape=(300, 600), pad=100):
    """Make a mock fore-optics reference file."""  # numpydoc ignore: RT01
    fore = dm.WFSSForeModel()
    fore.meta.xstart = xstart
    fore.meta.ystart = ystart
    fore.mask = np.zeros(shape)
    fore.mask[pad:-pad, pad:-pad] = 1
    fore.mask[pad + 20 : pad + 30, pad + 30 : pad + 37] = [0, 1, 0.4, 2, 2, -1, -1]
    dtype = [("WAVELENGTH", "f8"), ("TRANSMISSION", "f8")]
    fore.throughputs.append(
        {"maskindx": 2, "throughput": np.array([(1, 0.2), (2, 0.8)], dtype=dtype)}
    )
    fore.throughputs.append(
        {"maskindx": -1, "throughput": np.array([(1, 0.4), (2, 0.6)], dtype=dtype)}
    )
    return fore
