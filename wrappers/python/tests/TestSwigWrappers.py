import unittest
import openmm as mm
import openmm.unit as unit


class TestSwigWrappers(unittest.TestCase):
    def test_1(self):
        # This tests for a refcounting bug in the swig wrappers
        # that was previously problematic.
        # See https://github.com/pandegroup/openmm/issues/1214
        for cycle in range(10):
            system = mm.System()
            system.getDefaultPeriodicBoxVectors()

    def test_constructor_unit_conversion_short_args(self):
        # Calls with fewer positional arguments than the unit-annotated
        # constructor parameters must not fail with IndexError in
        # %pythonprepend before SWIG raises TypeError.
        with self.assertRaises(TypeError):
            mm.VerletIntegrator()
        with self.assertRaises(TypeError):
            mm.LangevinIntegrator(300.0)
        with self.assertRaises(TypeError):
            mm.MonteCarloBarostat(1.0)

        # Valid calls with unit.Quantity arguments and omitted default
        # arguments continue to convert units normally.
        integrator = mm.VerletIntegrator(2.0 * unit.femtosecond)
        self.assertAlmostEqual(integrator.getStepSize().value_in_unit(unit.picosecond), 0.002)
        barostat = mm.MonteCarloBarostat(1.5 * unit.bar, 310.0 * unit.kelvin)
        self.assertAlmostEqual(barostat.getDefaultPressure().value_in_unit(unit.bar), 1.5)
        self.assertAlmostEqual(barostat.getDefaultTemperature().value_in_unit(unit.kelvin), 310.0)

if __name__ == '__main__':
    unittest.main()
