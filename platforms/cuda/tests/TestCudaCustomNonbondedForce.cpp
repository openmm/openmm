/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit.                   *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2008-2024 Stanford University and the Authors.      *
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

#include "CudaTests.h"
#include "TestCustomNonbondedForce.h"
#include "CudaContext.h"
#include "ReferencePlatform.h"
#include "openmm/HarmonicBondForce.h"
#include "openmm/internal/ContextImpl.h"

/**
 * Identical molecules should be recognized as identical, and exchanged by atom reordering, even if their
 * exclusions, bonds and constraints were added in a different order.  Molecules that differ only in which
 * bond has which parameters must not be exchanged.
 */
void testReorderingIgnoresTermOrder() {
    const int numMolecules = 300;
    const double boxSize = 5.0;
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    CustomNonbondedForce* nonbonded = new CustomNonbondedForce("exp(-(r/0.15)^2)");
    nonbonded->setNonbondedMethod(CustomNonbondedForce::CutoffPeriodic);
    nonbonded->setCutoffDistance(1.0);
    HarmonicBondForce* bonds = new HarmonicBondForce();
    system.addForce(nonbonded);
    system.addForce(bonds);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    vector<Vec3> positions;
    vector<int> moleculeType;
    for (int i = 0; i < numMolecules; i++) {
        // Types 0 and 1 are the same molecule with its terms listed in opposite orders.  Type 2 has
        // the bond parameters swapped.

        int type = i%3;
        int a = system.getNumParticles();
        for (int j = 0; j < 3; j++) {
            system.addParticle(1.0);
            nonbonded->addParticle();
            moleculeType.push_back(type);
        }
        double k1 = (type == 2 ? 200.0 : 100.0);
        double k2 = (type == 2 ? 100.0 : 200.0);
        if (type == 1) {
            nonbonded->addExclusion(a+1, a+2);
            nonbonded->addExclusion(a, a+2);
            nonbonded->addExclusion(a, a+1);
            bonds->addBond(a+1, a+2, 0.1, k2);
            bonds->addBond(a, a+1, 0.1, k1);
            system.addConstraint(a, a+2, 0.15);
        }
        else {
            nonbonded->addExclusion(a, a+1);
            nonbonded->addExclusion(a, a+2);
            nonbonded->addExclusion(a+1, a+2);
            bonds->addBond(a, a+1, 0.1, k1);
            bonds->addBond(a+1, a+2, 0.1, k2);
            system.addConstraint(a, a+2, 0.15);
        }
        Vec3 pos(boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt));
        positions.push_back(pos);
        positions.push_back(pos+Vec3(0.1, 0, 0));
        positions.push_back(pos+Vec3(0.1, 0.11, 0));
    }
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    State state = context.getState(State::Forces | State::Energy);

    // Make sure the forces are correct.

    ReferencePlatform reference;
    VerletIntegrator integrator2(0.001);
    Context context2(system, integrator2, reference);
    context2.setPositions(positions);
    State state2 = context2.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(state2.getPotentialEnergy(), state.getPotentialEnergy(), 1e-4);
    for (int i = 0; i < system.getNumParticles(); i++)
        ASSERT_EQUAL_VEC(state2.getForces()[i], state.getForces()[i], 1e-3);

    // See which molecules were exchanged.

    ContextImpl* contextImpl = *reinterpret_cast<ContextImpl**>(&context);
    CudaPlatform::PlatformData& data = *reinterpret_cast<CudaPlatform::PlatformData*>(contextImpl->getPlatformData());
    const vector<int>& atomIndex = data.contexts[0]->getAtomIndex();
    bool exchanged01 = false;
    for (int i = 0; i < system.getNumParticles(); i++) {
        int type1 = moleculeType[i], type2 = moleculeType[atomIndex[i]];
        if (type1 != type2) {
            ASSERT(type1 != 2 && type2 != 2);
            exchanged01 = true;
        }
    }
    ASSERT(exchanged01);
}

void runPlatformTests() {
    testParallelComputation();
    testReorderingIgnoresTermOrder();
}
