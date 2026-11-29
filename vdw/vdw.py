"""vdw - van der Waals fluid functions."""

# The function and argument names (Tr, pr, vr, ds, ...) follow the physics
# notation, so arguments deliberately share names with the functions.
# pylint: disable=redefined-outer-name

import math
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

# Precision of f(y) for small y.
#
# The problem: f(y) (Eq. 78b) is a ratio of two differences of nearly equal
# terms.  As y -> 0 the numerator y*cosh(y) - sinh(y) is of order y**3/3,
# but it is computed as the difference of two terms of order y, so a
# rounding error of eps*y (eps ~ 2.2e-16 is the float64 precision) is a
# relative error of about 3*eps/y**2.  The same happens in the denominator.
# Near the critical point y = ds/2 is small, so f(y) and everything
# computed from it go wrong: at ds = 1e-5 (the lower bound of the search
# in ds()), f(y) is off by about 1e-5 relative, which puts the saturated
# liquid volume from vrsat() above 1, on the wrong side of the critical
# volume.  At y = 0 the formula gives 0/0 = nan.
#
# The fix: for |y| < 1, use Taylor series for the numerator and
# denominator and cancel their common factor y**3 by hand, so that no
# cancellation happens in floating point:
#
#   y*cosh(y) - sinh(y)    = sum_{n>=1} 2n/(2n+1)! * y**(2n+1)
#   sinh(y)*cosh(y) - y    = sinh(2y)/2 - y
#                          = sum_{n>=1} 4**n/(2n+1)! * y**(2n+1)
#
#   f(y) = sum_n 2n/(2n+1)! * (y**2)**(n-1) / sum_n 4**n/(2n+1)! * (y**2)**(n-1)
#
# Both series have positive terms, so they are summed without loss of
# precision, and f(0) = 1/2.  At |y| < 1 the terms after n = 12 are below
# 1e-18 of the sum (the denominator, a series for sinh(2y), converges the
# more slowly).  At |y| >= 1 the direct formula's relative error, about
# 3*eps/y**2, is already within a few eps, so it is used there unchanged.
_F_SERIES_TERMS = 12
_F_NUM_COEFFS = [2*n/math.factorial(2*n+1)
                 for n in range(1, _F_SERIES_TERMS+1)]
_F_DEN_COEFFS = [4**n/math.factorial(2*n+1)
                 for n in range(1, _F_SERIES_TERMS+1)]

@overload
def f(y: float) -> float: ...
@overload
def f(y: FloatArray) -> FloatArray: ...
def f(y: FloatOrArray) -> FloatOrArray:
    """Returns the auxiliary function f(y)."""

    # Series form for |y| < 1 (see the comment above)
    y2 = numpy.square(y)
    series = (numpy.polynomial.polynomial.polyval(y2, _F_NUM_COEFFS) /
              numpy.polynomial.polynomial.polyval(y2, _F_DEN_COEFFS))
                                                         # Eq. 78b (series)

    # Direct form for |y| >= 1.  It is evaluated everywhere and discarded
    # where |y| < 1, so silence the 0/0 warning at y = 0.
    with numpy.errstate(invalid='ignore', divide='ignore'):
        direct = (y*cosh(y) - sinh(y))/(sinh(y)*cosh(y)-y)  # Eq. 78b

    # [()] unwraps a 0-d result, so that float input gives float output
    return numpy.where(numpy.abs(y) < 1, series, direct)[()]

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
