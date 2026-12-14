/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit.                   *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2015 Stanford University and the Authors.           *
 * Authors: Peter Eastman                                                     *
 * Contributors:                                                              *
 *                                                                            *
 * Permission is hereby granted, free of charge, to any person obtaining a    *
 * copy of this software and associated documentation files (the "Software"), *
 * to deal in the Software without restriction, including without limitation  *
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,   *
 * and/or sell copies of the Software, and to permit persons to whom the      *
 * Software is furnished to do so, subject to the following conditions:       *
 *                                                                            *
 * The above copyright notice and this permission notice shall be included in *
 * all copies or substantial portions of the Software.                        *
 *                                                                            *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR *
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,   *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL    *
 * THE AUTHORS, CONTRIBUTORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,    *
 * DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR      *
 * OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE  *
 * USE OR OTHER DEALINGS IN THE SOFTWARE.                                     *
 * -------------------------------------------------------------------------- */

#include "CpuTests.h"
#include "TestNonbondedForce.h"

void testSharedExclusions() {
    // Both forces must apply their own direct-space PME correction for the same excluded pair.
    System system;
    system.addParticle(1.0);
    system.addParticle(1.0);
    for (double charge : {1.0, 2.0}) {
        NonbondedForce* force = new NonbondedForce();
        system.addForce(force);
        force->setNonbondedMethod(NonbondedForce::PME);
        force->setPMEParameters(2.0, 16, 16, 16);
        force->setReciprocalSpaceForceGroup(1);
        force->addParticle(charge, 1, 0);
        force->addParticle(-charge, 1, 0);
        force->addException(0, 1, 0, 1, 0);
    }
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions({Vec3(), Vec3(0.5, 0, 0)});
    double energy = context.getState(State::Energy, false, 1).getPotentialEnergy();
    ASSERT_EQUAL_TOL(ONE_4PI_EPS0*(1.0+4.0)*erf(2.0*0.5)/0.5, energy, TOL);
}

void runPlatformTests() {
    testSharedExclusions();
    testHugeSystem();
}
