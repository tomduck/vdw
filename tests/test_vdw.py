"""Tests for vdw.

Run from the project root with: python3 -m unittest
"""

import decimal
import unittest
import warnings

import numpy
from numpy.testing import assert_allclose, assert_array_equal

import vdw

# Subcritical reduced temperatures and pressures to test across
TRS = (0.3, 0.6, 0.9, 0.99)
PRS = (0.001, 0.1, 0.5, 0.9, 0.99)


# State functions ------------------------------------------------------------

class TestStateFunctions(unittest.TestCase):
    """Tests for pr(), Tr() and s()."""

    def test_critical_point(self):
        """The critical point is at Tr = pr = vr = 1."""
        self.assertAlmostEqual(vdw.pr(1.0, 1.0), 1.0)
        self.assertAlmostEqual(vdw.Tr(1.0, 1.0), 1.0)

    def test_critical_inflection(self):
        """The critical isotherm has zero slope and curvature at vr = 1."""
        h = 1e-4
        p0, p1, p2 = (vdw.pr(1.0, 1.0 + d) for d in (-h, 0.0, h))
        self.assertAlmostEqual((p2 - p0)/(2*h), 0.0, places=6)
        self.assertAlmostEqual((p2 - 2*p1 + p0)/h**2, 0.0, places=4)

    def test_pr_tr_inverse(self):
        """Tr() inverts pr() at fixed volume."""
        Tr = numpy.linspace(0.2, 2.0, 7)[:, None]
        vr = numpy.linspace(0.5, 10.0, 11)[None, :]
        assert_allclose(vdw.Tr(vdw.pr(Tr, vr), vr), Tr*numpy.ones_like(vr))

    def test_entropy_reference(self):
        """s() is zero at the critical point (Eq. 58)."""
        self.assertAlmostEqual(vdw.s(1.0, 1.0), 0.0)

    def test_float_in_float_out(self):
        """Float arguments give float results."""
        for result in (vdw.pr(0.9, 2.0), vdw.Tr(0.5, 2.0), vdw.s(0.9, 2.0)):
            self.assertIsInstance(result, float)

    def test_array_in_array_out(self):
        """Array arguments give array results of the broadcast shape."""
        vr = numpy.linspace(0.5, 5.0, 10)
        for result in (vdw.pr(0.9, vr), vdw.Tr(0.5, vr), vdw.s(0.9, vr)):
            self.assertIsInstance(result, numpy.ndarray)
            self.assertEqual(result.shape, vr.shape)


# Auxiliary functions --------------------------------------------------------

def f_reference(y: float) -> float:
    """Returns f(y) (Eq. 78b) computed with 60 significant digits."""
    with decimal.localcontext() as context:
        context.prec = 60
        y_ = decimal.Decimal(y)
        e = y_.exp()
        sinh, cosh = (e - 1/e)/2, (e + 1/e)/2
        return float((y_*cosh - sinh)/(sinh*cosh - y_))


class TestAuxiliary(unittest.TestCase):
    """Tests for f() and g()."""

    def test_f_accuracy(self):
        """f() agrees with a high-precision evaluation, on both sides of the
        switch from the series to the direct form at y = 1."""
        for y in (1e-6, 1e-3, 0.1, 0.5, 0.999, 1.0, 1.001, 2.0, 10.0, 100.0):
            with self.subTest(y=y):
                assert_allclose(vdw.f(y), f_reference(y), rtol=1e-15)

    def test_f_small_y(self):
        """f() matches its Taylor expansion 1/2 - y**2/20 + 19*y**4/8400."""
        for y in (1e-8, 1e-5, 1e-3):
            with self.subTest(y=y):
                assert_allclose(vdw.f(y), 0.5 - y**2/20 + 19*y**4/8400,
                                rtol=1e-15)

    def test_f_zero(self):
        """f(0) is the limit 1/2, with no 0/0 warning."""
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            self.assertEqual(vdw.f(0.0), 0.5)

    def test_f_even(self):
        """f() is an even function."""
        y = numpy.linspace(0.0, 3.0, 31)
        assert_array_equal(vdw.f(-y), vdw.f(y))

    def test_float_in_float_out(self):
        """Float arguments give float results."""
        for y in (0.5, 2.0):
            self.assertIsInstance(vdw.f(y), float)
            self.assertIsInstance(vdw.g(y), float)

    def test_array_in_array_out(self):
        """Array arguments give array results, across the series switch."""
        y = numpy.array([0.0, 0.5, 1.0, 2.0])
        result = vdw.f(y)
        self.assertIsInstance(result, numpy.ndarray)
        self.assertEqual(result.shape, y.shape)
        assert_allclose(result[1:], [f_reference(v) for v in y[1:]],
                        rtol=1e-15)


# Saturation functions -------------------------------------------------------

class TestSaturation(unittest.TestCase):
    """Tests for ds(), Trsat(), prsat() and vrsat()."""

    def test_ds_tr_roundtrip(self):
        """Trsat() inverts ds(Tr=...)."""
        for Tr in TRS:
            with self.subTest(Tr=Tr):
                self.assertAlmostEqual(vdw.Trsat(vdw.ds(Tr=Tr)), Tr,
                                       places=10)

    def test_ds_pr_roundtrip(self):
        """prsat() inverts ds(pr=...)."""
        for pr in PRS:
            with self.subTest(pr=pr):
                self.assertAlmostEqual(vdw.prsat(vdw.ds(pr=pr)), pr,
                                       places=10)

    def test_ds_positive_and_monotonic(self):
        """ds is positive and grows as the temperature falls."""
        dss = [vdw.ds(Tr=Tr) for Tr in TRS]
        self.assertTrue(all(d > 0 for d in dss))
        self.assertTrue(all(a > b for a, b in zip(dss, dss[1:])))

    def test_volumes_ordered(self):
        """The liquid volume is below 1 and the gas volume above it."""
        for Tr in TRS:
            with self.subTest(Tr=Tr):
                vl, vg = vdw.vrsat(vdw.ds(Tr=Tr))
                self.assertLess(1/3, vl)
                self.assertLess(vl, 1.0)
                self.assertLess(1.0, vg)

    def test_volumes_on_isotherm(self):
        """Both saturation volumes lie on the isotherm at prsat."""
        for Tr in TRS:
            with self.subTest(Tr=Tr):
                ds = vdw.ds(Tr=Tr)
                p = vdw.prsat(ds)
                for v in vdw.vrsat(ds):
                    self.assertAlmostEqual(vdw.pr(Tr, v), p, places=10)

    def test_equal_areas(self):
        """The Maxwell equal-area rule holds between the saturation volumes.

        The integral of pr dvr from vl to vg (done analytically using
        Eq. 38) must equal prsat*(vg - vl).
        """
        for Tr in TRS:
            with self.subTest(Tr=Tr):
                ds = vdw.ds(Tr=Tr)
                vl, vg = vdw.vrsat(ds)
                area = 8*Tr/3*numpy.log((3*vg-1)/(3*vl-1)) + 3*(1/vg - 1/vl)
                self.assertAlmostEqual(area/(vg - vl), vdw.prsat(ds),
                                       places=10)

    def test_entropy_difference(self):
        """s(gas) - s(liquid) along the saturation isotherm equals ds."""
        for Tr in TRS:
            with self.subTest(Tr=Tr):
                ds = vdw.ds(Tr=Tr)
                vl, vg = vdw.vrsat(ds)
                self.assertAlmostEqual(vdw.s(Tr, vg) - vdw.s(Tr, vl), ds,
                                       places=10)

    def test_approaches_critical_point(self):
        """Saturation values tend to 1 as ds tends to 0.

        To leading order in ds, the volumes are 1 -/+ ds/3 (Eqs. 79e, 79f
        with f(y) ~ 1/2).  ds = 1e-5 is the lower bound of the search in
        ds(), where the direct form of f(y) used to lose precision.
        """
        for ds in (1e-3, 1e-5):
            with self.subTest(ds=ds):
                self.assertAlmostEqual(vdw.Trsat(ds), 1.0, places=6)
                self.assertAlmostEqual(vdw.prsat(ds), 1.0, places=6)
                vl, vg = vdw.vrsat(ds)
                self.assertLess(vl, 1.0)
                self.assertLess(1.0, vg)
                self.assertAlmostEqual((1 - vl)/(ds/3), 1.0, places=3)
                self.assertAlmostEqual((vg - 1)/(ds/3), 1.0, places=3)

    def test_regression_tr_0_9(self):
        """Regression check of the computed coexistence point at Tr = 0.9."""
        ds = vdw.ds(Tr=0.9)
        vl, vg = vdw.vrsat(ds)
        self.assertAlmostEqual(vdw.prsat(ds), 0.6470, places=4)
        self.assertAlmostEqual(vl, 0.6034, places=4)
        self.assertAlmostEqual(vg, 2.3488, places=4)

    def test_array_input(self):
        """The saturation functions work elementwise on arrays."""
        dss = numpy.array([vdw.ds(Tr=Tr) for Tr in TRS])
        assert_allclose(vdw.Trsat(dss), TRS)
        vl, vg = vdw.vrsat(dss)
        self.assertEqual(vl.shape, dss.shape)
        self.assertEqual(vg.shape, dss.shape)

    def test_ds_needs_exactly_one_argument(self):
        """ds() raises ValueError unless exactly one of Tr, pr is given."""
        with self.assertRaises(ValueError):
            vdw.ds()
        with self.assertRaises(ValueError):
            vdw.ds(Tr=0.9, pr=0.5)

    def test_ds_supercritical(self):
        """ds() raises ValueError for supercritical values."""
        with self.assertRaises(ValueError):
            vdw.ds(Tr=1.2)
        with self.assertRaises(ValueError):
            vdw.ds(pr=1.2)


# Maxwell construction -------------------------------------------------------

class TestMaxwell(unittest.TestCase):
    """Tests for maxwell()."""

    def setUp(self):
        self.vr = numpy.linspace(0.4, 5.0, 1000)

    def test_isotherm(self):
        """The isotherm is flat at prsat between the saturation volumes and
        unchanged outside them."""
        Tr = 0.9
        original = vdw.pr(Tr, self.vr)
        result = vdw.maxwell(Tr, self.vr, original.copy())
        ds = vdw.ds(Tr=Tr)
        vl, vg = vdw.vrsat(ds)
        inside = (self.vr >= vl) & (self.vr < vg)
        assert_allclose(result[inside], vdw.prsat(ds))
        assert_array_equal(result[~inside], original[~inside])

    def test_isobar(self):
        """The isobar is flat at Trsat between the saturation volumes and
        unchanged outside them."""
        pr = 0.5
        original = vdw.Tr(pr, self.vr)
        result = vdw.maxwell(original.copy(), self.vr, pr)
        ds = vdw.ds(pr=pr)
        vl, vg = vdw.vrsat(ds)
        inside = (self.vr >= vl) & (self.vr < vg)
        assert_allclose(result[inside], vdw.Trsat(ds))
        assert_array_equal(result[~inside], original[~inside])

    def test_in_place(self):
        """The isoline array is modified in place and returned."""
        pr = vdw.pr(0.9, self.vr)
        self.assertIs(vdw.maxwell(0.9, self.vr, pr), pr)

    def test_supercritical_passthrough(self):
        """Supercritical isolines pass through unchanged."""
        pr = vdw.pr(1.1, self.vr)
        expected = pr.copy()
        assert_array_equal(vdw.maxwell(1.1, self.vr, pr), expected)
        Tr = vdw.Tr(1.1, self.vr)
        expected = Tr.copy()
        assert_array_equal(vdw.maxwell(Tr, self.vr, 1.1), expected)

    def test_needs_exactly_one_array(self):
        """maxwell() raises TypeError unless exactly one of Tr, pr is an
        array."""
        array = numpy.ones_like(self.vr)
        with self.assertRaises(TypeError):
            vdw.maxwell(0.9, self.vr, 0.5)
        with self.assertRaises(TypeError):
            vdw.maxwell(array, self.vr, array.copy())


if __name__ == '__main__':
    unittest.main()
