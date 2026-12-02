import unittest
from openmm import *
import numpy as np

class TestPme(unittest.TestCase):
    """Test the CPU PME implementation"""

    def testCpuPme(self):
        """Test the CPU PME implementation with GPU platforms."""
        numParticles = 51
        boxWidth = 4.7
        system = System()
        system.setDefaultPeriodicBoxVectors(Vec3(boxWidth, 0, 0), Vec3(0, boxWidth, 0), Vec3(0, 0, boxWidth))
        nb = NonbondedForce()
        nb.setNonbondedMethod(NonbondedForce.PME)
        for i in range(numParticles):
            system.addParticle(1.0)
            nb.addParticle(-1.0+i*2.0/(numParticles-1), 1.0, 0.0)
        system.addForce(nb)
        positions = boxWidth*np.random.random((numParticles, 3))

        # Loop over all platforms and test ones that can optionally use CPU PME.

        for i in range(Platform.getNumPlatforms()):
            platform = Platform.getPlatform(i)
            if 'UseCpuPme' not in platform.getPropertyNames():
                continue
            properties = {}
            if 'DeterministicForces' in platform.getPropertyNames():
                properties['DeterministicForces'] = 'true'

            # Compute forces twice with the platform's standard implementation.

            integrator1 = VerletIntegrator(0.01)
            try:
                context1 = Context(system, integrator1, platform, properties)
            except:
                # This happens on Github runners where there's no GPU.
                continue
            context1.setPositions(positions)
            forces1 = context1.getState(forces=True).getForces(asNumpy=True)._value
            forces2 = context1.getState(forces=True).getForces(asNumpy=True)._value

            # Now repeat with the CPU PME implementation.

            properties['UseCpuPme'] = 'true'
            integrator2 = VerletIntegrator(0.01)
            context2 = Context(system, integrator2, platform, properties)
            context2.setPositions(positions)
            forces3 = context2.getState(forces=True).getForces(asNumpy=True)._value

            # The first two sets of forces should be identical.  The third should be close but not identical.

            self.assertTrue(np.all(forces1 == forces2))
            self.assertFalse(np.all(forces1 == forces3))
            self.assertTrue(np.allclose(forces1, forces3, rtol=1e-3, atol=0.3))