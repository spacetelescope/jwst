import numpy as np
import stdatamodels.jwst.datamodels as dm


def foreoptics_ref_model_func(xstart=50, ystart=0, shape=(300, 600), pad=100):
    """Make a mock fore-optics reference file."""  # numpydoc ignore: RT01
    fore = dm.WFSSForeModel()
    fore.meta.xstart = xstart
    fore.meta.ystart = ystart
    fore.mask = np.zeros(shape)
    fore.mask[pad:-pad, pad:-pad] = 1
    return fore
