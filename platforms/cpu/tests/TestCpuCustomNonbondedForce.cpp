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
#include "TestCustomNonbondedForce.h"

void testInteractionGroupRuns(CustomNonbondedForce::NonbondedMethod method) {
    // The first five pairs share atom 0.  Two threads split them across their ranges.
    // The last three pairs each have a different first atom.  All pairs pass the
    // nonperiodic cutoff.  In the second periodic frame atom 2 lies exactly
    // at the cutoff and atom 5 wraps back into range after several rejections.
    const double cutoff = (method == CustomNonbondedForce::CutoffPeriodic ? 0.75 : 2.0);
    for (int threads : {1, 2}) {
        System system;
        system.setDefaultPeriodicBoxVectors(Vec3(2, 0, 0), Vec3(0, 2, 0), Vec3(0, 0, 2));
        auto* force = new CustomNonbondedForce("(a1*a2+v1*v2)*r^2");
        system.addForce(force);
        force->addPerParticleParameter("a");
        force->addComputedValue("v", "a*a+1");
        force->setNonbondedMethod(method);
        force->setCutoffDistance(cutoff);
        vector<double> a = {1, 2, 3, 4, 5, 6};
        vector<Vec3> x;
        for (int i = 0; i < a.size(); i++) {
            system.addParticle(1);
            force->addParticle({a[i]});
            x.push_back(Vec3(i*0.25, 0, 0));
        }
        force->addInteractionGroup({0}, {1, 2, 3, 4, 5});
        force->addInteractionGroup({1, 2, 3}, {5});
        VerletIntegrator integrator(0.001);
        Context context(system, integrator, platform, {{"Threads", to_string(threads)}});
        for (int frame = 0; frame < 3; frame++) {
            if (frame == 1) {
                a[0] = 7;
                force->setParticleParameters(0, {a[0]});
                force->updateParametersInContext(context);
                x[0] = Vec3(-0.25, 0, 0);
            }
            else if (frame == 2) {
                // The first periodic partner is out of range, but the next one is in range.
                x[0] = Vec3(1.125, 0, 0);
            }
            context.setPositions(x);
            double energy = 0;
            vector<Vec3> forces(a.size());
            for (int i = 0; i < 4; i++) {
                for (int j = (i == 0 ? 1 : 5); j <= 5; j++) {
                    double k = a[i]*a[j]+(a[i]*a[i]+1)*(a[j]*a[j]+1);
                    Vec3 delta = x[j]-x[i];
                    if (method == CustomNonbondedForce::CutoffPeriodic && delta[0] > 1)
                        delta[0] -= 2;
                    if (method != CustomNonbondedForce::NoCutoff && delta.dot(delta) >= cutoff*cutoff)
                        continue;
                    energy += k*delta.dot(delta);
                    forces[i] += 2*k*delta;
                    forces[j] -= 2*k*delta;
                }
            }
            State state = context.getState(State::Energy | State::Forces);
            ASSERT_EQUAL_TOL(energy, state.getPotentialEnergy(), TOL);
            for (int i = 0; i < forces.size(); i++)
                ASSERT_EQUAL_VEC(forces[i], state.getForces()[i], TOL);
        }
    }
}

void runPlatformTests() {
    for (auto method : {CustomNonbondedForce::NoCutoff, CustomNonbondedForce::CutoffNonPeriodic, CustomNonbondedForce::CutoffPeriodic})
        testInteractionGroupRuns(method);
}
