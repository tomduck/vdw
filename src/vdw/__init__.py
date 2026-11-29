"""vdw - van der Waals fluid functions."""

# The function and argument names (Tr, pr, vr, ds, ...) follow the physics
# notation, so arguments deliberately share names with the functions.
# pylint: disable=redefined-outer-name

from typing import cast, overload

import numpy
from numpy import cosh, sinh, exp
from numpy.typing import NDArray
import scipy.optimize

# Type aliases.  Most functions work elementwise on floats or numpy arrays.
# Each is overloaded so that float input gives float output, and numpy
# array input gives numpy array output.
FloatArray = NDArray[numpy.floating]
FloatOrArray = float | FloatArray

# Equations numbers are from Johnston (2014)

# van der Waals state functions ----------------------------------------------

@overload
def pr(Tr: float, vr: float) -> float: ...
@overload
def pr(Tr: FloatOrArray, vr: FloatOrArray) -> FloatArray: ...
def pr(Tr: FloatOrArray, vr: FloatOrArray) -> FloatOrArray:
    """Returns the reduced pressure.

    Tr - the reduced temperature
    vr - the reduced volume
    """
    return 8*Tr/(3*vr-1) - 3/vr**2                       # Eq. 38

@overload
def Tr(pr: float, vr: float) -> float: ...
@overload
def Tr(pr: FloatOrArray, vr: FloatOrArray) -> FloatArray: ...
def Tr(pr: FloatOrArray, vr: FloatOrArray) -> FloatOrArray:
    """Returns the reduced temperature.

    pr - the reduced pressure
    vr - the reduced volume
    """
    return (pr + 3/vr**2)*(3*vr-1)/8                     # Eq. 38 (rearranged)

@overload
def s(Tr: float, vr: float) -> float: ...
@overload
def s(Tr: FloatOrArray, vr: FloatOrArray) -> FloatArray: ...
def s(Tr: FloatOrArray, vr: FloatOrArray) -> FloatOrArray:
    """Returns the non-dimensional entropy.

    Tr - the reduced temperature
    vr - the reduced volume
    """
    return numpy.log(Tr**1.5*(3*vr-1)/2)                 # Eq. 58

# Maxwell construction functions ---------------------------------------------

@overload
def f(y: float) -> float: ...
@overload
def f(y: FloatArray) -> FloatArray: ...
def f(y: FloatOrArray) -> FloatOrArray:
    """Returns the auxiliary function f(y)."""
    return (y*cosh(y) - sinh(y))/(sinh(y)*cosh(y)-y)     # Eq. 78b

@overload
def g(y: float) -> float: ...
@overload
def g(y: FloatArray) -> FloatArray: ...
def g(y: FloatOrArray) -> FloatOrArray:
    """Returns the auxiliary function g(y)."""
    return 1 + 2*f(y)*cosh(y) + f(y)**2                  # Eq. 78c

@overload
def Trsat(ds: float) -> float: ...
@overload
def Trsat(ds: FloatArray) -> FloatArray: ...
def Trsat(ds: FloatOrArray) -> FloatOrArray:
    """Returns the reduced saturation temperature.
    ds - the non-dimensional entropy difference between pure gas and
         pure liquid phases; use ds().
    """
    y = ds/2
    return 27*f(y)*(f(y)+cosh(y))/(4*g(y)**2)            # Eq. 79b

@overload
def prsat(ds: float) -> float: ...
@overload
def prsat(ds: FloatArray) -> FloatArray: ...
def prsat(ds: FloatOrArray) -> FloatOrArray:
    """Returns the reduced saturation pressure.
    ds - the non-dimensional entropy difference between pure gas and
         pure liquid phases; use ds().
    """
    y = ds/2
    return 27*f(y)**2*(1-f(y)**2)/g(y)**2                # Eq. 79c

@overload
def vrsat(ds: float) -> tuple[float, float]: ...
@overload
def vrsat(ds: FloatArray) -> tuple[FloatArray, FloatArray]: ...
def vrsat(ds: FloatOrArray) -> tuple[FloatOrArray, FloatOrArray]:
    """Returns the reduced saturation volumes.
    ds - the non-dimensional entropy difference between pure gas and
         pure liquid phases; use ds().
    """
    y = ds/2
    return (1 + exp(-y)/f(y))/3, (1 + exp(y)/f(y))/3     # Eq. 79f, 79e

def ds(*, Tr: float | None = None, pr: float | None = None) -> float:
    """Returns the non-dimensional entropy difference between pure gas and
    pure liquid phases.

    Exactly one of the following parameters must be defined:

    Tr - the reduced temperature during the phase transition
    pr - the reduced pressure during the phase transition

    Raises ValueError unless exactly one of Tr and pr is given.
    """

    # Make sure only one of Tr and pr is defined, and pick the saturation
    # function and target value to match
    if Tr is not None and pr is None:
        sat, target = Trsat, Tr
    elif pr is not None and Tr is None:
        sat, target = prsat, pr
    else:
        raise ValueError('exactly one of Tr and pr must be given')

    # Define the function to optimize
    def residual(ds_: float) -> float:
        return sat(ds_) - target

    # Return the optimized entropy change (brentq returns a float unless
    # full_output=True)
    return cast(float, scipy.optimize.brentq(residual, 1e-5, 700))

def maxwell(Tr: FloatOrArray, vr: FloatArray,
            pr: FloatOrArray) -> FloatArray:
    """Applies Maxwell construction to a van der Waals isoline
    (either an isotherm or isobar).

    Tr - the reduced temperature value or array
    vr - the reduced volume array
    pr - the reduced pressure value or array

    The Maxwell construction will be applied to whichever one of Tr and pr
    is a numpy array.  The other must be a value.

    The array is modified in place (pass a copy to keep the original), and
    is also returned.  If the Maxwell construction can't be applied
    (supercritical value), then the array is passed through unchanged.

    Raises TypeError unless exactly one of Tr and pr is a numpy array.
    """

    # Isotherm: pr is the isoline array
    if isinstance(pr, numpy.ndarray) and not isinstance(Tr, numpy.ndarray):

        # If the Maxwell construction doesn't apply, return the isoline
        if Tr >= 1:
            return pr

        # Get the normalized entropy change and the bounding volume indices
        ds_ = ds(Tr=Tr)
        i1, i2 = numpy.searchsorted(vr, numpy.array(vrsat(ds_)))

        # Flatten the isoline
        pr[i1:i2] = prsat(ds_)
        return pr

    # Isobar: Tr is the isoline array
    if isinstance(Tr, numpy.ndarray) and not isinstance(pr, numpy.ndarray):

        # If the Maxwell construction doesn't apply, return the isoline
        if pr >= 1:
            return Tr

        # Get the normalized entropy change and the bounding volume indices
        ds_ = ds(pr=pr)
        i1, i2 = numpy.searchsorted(vr, numpy.array(vrsat(ds_)))

        # Flatten the isoline
        Tr[i1:i2] = Trsat(ds_)
        return Tr

    raise TypeError('exactly one of Tr and pr must be a numpy array')
