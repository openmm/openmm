/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit.                   *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2016 Stanford University and the Authors.           *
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

#ifdef WIN32
  #define _USE_MATH_DEFINES // Needed to get M_PI
#endif
#include "openmm/internal/AssertionUtilities.h"
#include "openmm/Context.h"
#include "openmm/GayBerneForce.h"
#include "openmm/NonbondedForce.h"
#include "openmm/System.h"
#include "openmm/VerletIntegrator.h"
#include "sfmt/SFMT.h"
#include <iostream>
#include <vector>
#include <set>
#include <cmath>

using namespace OpenMM;
using namespace std;

const double TOL = 1e-5;

void testPointParticles() {
    // For point particles, it should be identical to a standard Lennard-Jones force.

    const int numParticles = 10;
    const double sigma = 0.5;
    const double epsilon = 1.5;
    System system;
    GayBerneForce* gb = new GayBerneForce();
    NonbondedForce* nb = new NonbondedForce();
    system.addForce(gb);
    system.addForce(nb);
    gb->setForceGroup(1);
    vector<Vec3> positions;
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        gb->addParticle(sigma, epsilon, -1, -1, sigma, sigma, sigma, 1, 1, 1);
        nb->addParticle(0, sigma, epsilon);
        positions.push_back(Vec3(2.0*genrand_real2(sfmt), 2.0*genrand_real2(sfmt), 2.0*genrand_real2(sfmt)));
    }
    VerletIntegrator integ(0.001);

    // Compute forces and energy with each one and compare them.

    Context context(system, integ, platform);
    context.setPositions(positions);
    State state1 = context.getState(State::Forces | State::Energy, false, 1);
    State state2 = context.getState(State::Forces | State::Energy, false, 2);
    ASSERT_EQUAL_TOL(state1.getPotentialEnergy(), state2.getPotentialEnergy(), 1e-5);
    for (int i = 0; i < numParticles; i++)
        ASSERT_EQUAL_VEC(state1.getForces()[i], state2.getForces()[i], 1e-4);
}

void testEnergyScales() {
    // Create two Lennard-Jones particles for which the energy scale factors vary.

    const double sigma = 0.5;
    const double epsilon = 1.5;
    System system;
    for (int i = 0; i < 6; i++)
        system.addParticle(1.0);
    GayBerneForce* gb = new GayBerneForce();
    system.addForce(gb);
    gb->addParticle(sigma, epsilon, 1, 2, sigma, sigma, sigma, 1.1, 1.5, 1.8);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addParticle(sigma, epsilon, 4, 5, sigma, sigma, sigma, 1.2, 1.6, 1.7);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    vector<Vec3> positions(6);
    positions[0] = Vec3(0, 0, 0);
    positions[1] = Vec3(1, 0, 0);
    positions[2] = Vec3(0, 1, 0);
    positions[3] = Vec3(1, 0, 0);
    positions[4] = Vec3(2, 0, 0);
    positions[5] = Vec3(1, 1, 0);
    VerletIntegrator integ(0.001);
    Context context(system, integ, platform);
    context.setPositions(positions);

    // Depending on their relative orientations, the interaction should be equivalent
    // to LJ with different values of epsilon.

    double expectedEnergy = 4*epsilon*(pow(sigma, 12.0)-pow(sigma, 6.0));
    double expectedForce = 4*epsilon*(12*pow(sigma, 12.0)-6*pow(sigma, 6.0));
    double expectedScale = pow(2.0/(1/sqrt(1.1) + 1/sqrt(1.2)), 2.0);
    State state = context.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(expectedEnergy*expectedScale, state.getPotentialEnergy(), 1e-5);
    ASSERT_EQUAL_VEC(Vec3(expectedForce*expectedScale, 0, 0), state.getForces()[3], 1e-5);
    positions[3] = Vec3(0, 1, 0);
    positions[4] = Vec3(1, 1, 0);
    positions[5] = Vec3(0, 2, 0);
    context.setPositions(positions);
    expectedScale = pow(2.0/(1/sqrt(1.5) + 1/sqrt(1.6)), 2.0);
    state = context.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(expectedEnergy*expectedScale, state.getPotentialEnergy(), 1e-5);
    ASSERT_EQUAL_VEC(Vec3(0, expectedForce*expectedScale, 0), state.getForces()[3], 1e-5);
    positions[3] = Vec3(0, 1, 0);
    positions[4] = Vec3(1, 1, 0);
    positions[5] = Vec3(0, 1, 1);
    context.setPositions(positions);
    expectedScale = pow(2.0/(1/sqrt(1.5) + 1/sqrt(1.7)), 2.0);
    state = context.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(expectedEnergy*expectedScale, state.getPotentialEnergy(), 1e-5);
    ASSERT_EQUAL_VEC(Vec3(0, expectedForce*expectedScale, 0), state.getForces()[3], 1e-5);
    
    // Modify their parameters and see if the result is still correct.
    
    double newSigma = 1.1*sigma;
    gb->setParticleParameters(0, newSigma, 1.5*epsilon, 1, 2, newSigma, newSigma, newSigma, 1.2, 1.6, 1.9);
    gb->setParticleParameters(3, newSigma, epsilon, 4, 5, newSigma, newSigma, newSigma, 1.3, 1.7, 1.8);
    gb->updateParametersInContext(context);
    double combinedEpsilon = sqrt(1.5)*epsilon;
    expectedEnergy = 4*combinedEpsilon*(pow(newSigma, 12.0)-pow(newSigma, 6.0));
    expectedForce = 4*combinedEpsilon*(12*pow(newSigma, 12.0)-6*pow(newSigma, 6.0));
    expectedScale = pow(2.0/(1/sqrt(1.6) + 1/sqrt(1.8)), 2.0);
    state = context.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(expectedEnergy*expectedScale, state.getPotentialEnergy(), 1e-5);
    ASSERT_EQUAL_VEC(Vec3(0, expectedForce*expectedScale, 0), state.getForces()[3], 1e-5);
}

void testEnergyConservation() {
    // Create a box of ellipsoids and make sure a simulation conserves energy.
    // That verifies that forces and energies are consistent.

    const double boxSize = 3.0;
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    GayBerneForce* gb = new GayBerneForce();
    system.addForce(gb);
    gb->setNonbondedMethod(GayBerneForce::CutoffPeriodic);
    gb->setCutoffDistance(1.0);
    gb->setUseSwitchingFunction(true);
    gb->setSwitchingDistance(0.9);
    vector<Vec3> positions;
    for (int x = 0; x < 3; x++) {
        for (int y = 0; y < 3; y++) {
            for (int z = 0; z < 3; z++) {
                int first = system.getNumParticles();
                system.addParticle(10.0);
                system.addParticle(1.0);
                system.addParticle(1.0);
                gb->addParticle(0.2, 10.0, first+1, first+2, 0.2, 0.25, 0.3, 0.9, 1.0, 1.1);
                gb->addParticle(1.0, 0.0, -1, -1, 1, 1, 1, 1, 1, 1);
                gb->addParticle(1.0, 0.0, -1, -1, 1, 1, 1, 1, 1, 1);
                positions.push_back(Vec3(x, y, z));
                positions.push_back(Vec3(x+0.1, y, z));
                positions.push_back(Vec3(x, y+0.1, z));
                system.addConstraint(first, first+1, 0.1);
                system.addConstraint(first, first+2, 0.1);
                system.addConstraint(first+1, first+2, 0.1*sqrt(2.0));
            }
        }
    }
    VerletIntegrator integ(0.0005);
    Context context(system, integ, platform);
    context.setPositions(positions);
    context.setVelocitiesToTemperature(300.0);
    double initialEnergy;
    for (int i = 0; i < 100; i++) {
        integ.step(5);
        State state = context.getState(State::Energy);
        double energy = state.getPotentialEnergy()+state.getKineticEnergy();
        if (i == 0)
            initialEnergy = energy;
        else
            ASSERT_EQUAL_TOL(initialEnergy, energy, 1e-4);
    }
}

void testForcesMatchEnergy() {
    // Two ellipsoids at unrelated orientations, close enough that the torques matter.  Moving every particle a
    // short way along its force must lower the energy by the force norm times the distance, which checks the
    // forces the torques put on the x and y particles too.

    System system;
    GayBerneForce* gb = new GayBerneForce();
    system.addForce(gb);
    vector<Vec3> positions;
    Vec3 xdirs[] = {Vec3(1.0, 2.0, 0.5), Vec3(-0.5, 1.0, 1.5)};
    Vec3 others[] = {Vec3(0, 0, 1), Vec3(1, 0, 0)};
    for (int i = 0; i < 2; i++) {
        int first = system.getNumParticles();
        system.addParticle(10.0);
        system.addParticle(1.0);
        system.addParticle(1.0);
        gb->addParticle(0.2, 10.0, first+1, first+2, 0.2, 0.25, 0.3, 0.9, 1.0, 1.1);
        gb->addParticle(1.0, 0.0, -1, -1, 1, 1, 1, 1, 1, 1);
        gb->addParticle(1.0, 0.0, -1, -1, 1, 1, 1, 1, 1, 1);
        Vec3 center(0.4*i, 0.05*i, 0.0);
        Vec3 xdir = xdirs[i]/sqrt(xdirs[i].dot(xdirs[i]));
        Vec3 ydir = xdir.cross(others[i]);
        ydir /= sqrt(ydir.dot(ydir));
        positions.push_back(center);
        positions.push_back(center+xdir*0.1);
        positions.push_back(center+ydir*0.1);
    }
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    State state = context.getState(State::Forces | State::Energy);
    double norm = 0.0;
    for (Vec3 f : state.getForces())
        norm += f.dot(f);
    norm = sqrt(norm);
    const double stepSize = 1e-3;
    double step = 0.5*stepSize/norm;
    vector<Vec3> positions2(positions.size()), positions3(positions.size());
    for (int i = 0; i < positions.size(); i++) {
        Vec3 f = state.getForces()[i];
        positions2[i] = positions[i]-f*step;
        positions3[i] = positions[i]+f*step;
    }
    context.setPositions(positions2);
    double energy2 = context.getState(State::Energy).getPotentialEnergy();
    context.setPositions(positions3);
    double energy3 = context.getState(State::Energy).getPotentialEnergy();
    ASSERT_EQUAL_TOL(norm, (energy2-energy3)/stepSize, 1e-3);
}

void testExceptions() {
    // Create two Lennard-Jones particles for which the energy scale factors vary,
    // then override their interaction with an exception.

    const double sigma = 0.5;
    const double epsilon = 1.5;
    System system;
    for (int i = 0; i < 6; i++)
        system.addParticle(1.0);
    GayBerneForce* gb = new GayBerneForce();
    system.addForce(gb);
    gb->addParticle(sigma, epsilon, 1, 2, sigma, sigma, sigma, 1.1, 1.5, 1.8);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addParticle(sigma, epsilon, 4, 5, sigma, sigma, sigma, 1.2, 1.6, 1.7);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addParticle(1, 0, -1, -1, 1, 1, 1, 1, 1, 1);
    gb->addException(0, 3, sigma, 3.5*epsilon);
    vector<Vec3> positions(6);
    positions[0] = Vec3(0, 0, 0);
    positions[1] = Vec3(1, 0, 0);
    positions[2] = Vec3(0, 1, 0);
    positions[3] = Vec3(1, 0, 0);
    positions[4] = Vec3(2, 0, 0);
    positions[5] = Vec3(1, 1, 0);
    VerletIntegrator integ(0.001);
    Context context(system, integ, platform);
    context.setPositions(positions);
    double expectedEnergy = 3.5*4*epsilon*(pow(sigma, 12.0)-pow(sigma, 6.0));
    double expectedForce = 3.5*4*epsilon*(12*pow(sigma, 12.0)-6*pow(sigma, 6.0));
    double expectedScale = pow(2.0/(1/sqrt(1.1) + 1/sqrt(1.2)), 2.0);
    State state = context.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(expectedEnergy*expectedScale, state.getPotentialEnergy(), 1e-5);
    ASSERT_EQUAL_VEC(Vec3(expectedForce*expectedScale, 0, 0), state.getForces()[3], 1e-5);
    
    // Modify the exception and see if the results are still correct.

    gb->setExceptionParameters(0, 0, 3, sigma, 3.1*epsilon);
    gb->updateParametersInContext(context);
    expectedEnergy = 3.1*4*epsilon*(pow(sigma, 12.0)-pow(sigma, 6.0));
    expectedForce = 3.1*4*epsilon*(12*pow(sigma, 12.0)-6*pow(sigma, 6.0));
    state = context.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(expectedEnergy*expectedScale, state.getPotentialEnergy(), 1e-5);
    ASSERT_EQUAL_VEC(Vec3(expectedForce*expectedScale, 0, 0), state.getForces()[3], 1e-5);
}

void testManyNeighbors() {
    // Use a cutoff large enough that the initial memory allocated for the neighbor list is too small.

    int gridSize = 10;
    double spacing = 0.3;
    double boxSize = gridSize*spacing;
    int numParticles = gridSize*gridSize*gridSize;
    GayBerneForce* force = new GayBerneForce();
    force->setNonbondedMethod(GayBerneForce::CutoffPeriodic);
    force->setCutoffDistance(1.05);
    vector<Vec3> positions;
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        force->addParticle(0.2, 0.5, -1, -1, 0.2, 0.2, 0.2, 1.0, 1.0, 1.0);
    }
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < gridSize; i++)
        for (int j = 0; j < gridSize; j++)
            for (int k = 0; k < gridSize; k++)
                positions.push_back(Vec3(i+0.4*genrand_real2(sfmt), j+0.4*genrand_real2(sfmt), k+0.4*genrand_real2(sfmt))*spacing);
    system.addForce(force);
    VerletIntegrator integrator1(0.001);
    VerletIntegrator integrator2(0.001);
    Context context1(system, integrator1, Platform::getPlatform("Reference"));
    Context context2(system, integrator2, platform);
    context1.setPositions(positions);
    context2.setPositions(positions);
    State state1 = context1.getState(State::Forces | State::Energy);
    State state2 = context2.getState(State::Forces | State::Energy);
    ASSERT_EQUAL_TOL(state1.getPotentialEnergy(), state2.getPotentialEnergy(), 1e-4);
    for (int i = 0; i < numParticles; i++)
        ASSERT_EQUAL_VEC(state1.getForces()[i], state2.getForces()[i], 1e-3);
}

void testExclusions(GayBerneForce::NonbondedMethod method) {
    // Exclude pairs that are not next to each other in the list of particles, including ones that are
    // beyond the cutoff, and add them in an order that is not sorted.  The particles are isotropic, so
    // the interaction is an ordinary Lennard-Jones potential and we can compute the expected energy directly.

    int gridSize = 4;
    double spacing = 0.5;
    double boxSize = gridSize*spacing;
    double cutoff = 0.7;
    double sigma = 0.2, epsilon = 0.5;
    int numParticles = gridSize*gridSize*gridSize;
    GayBerneForce* force = new GayBerneForce();
    force->setNonbondedMethod(method);
    force->setCutoffDistance(cutoff);
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        force->addParticle(sigma, epsilon, -1, -1, sigma, sigma, sigma, 1.0, 1.0, 1.0);
    }
    set<pair<int, int> > excluded;
    for (int i = 0; i < numParticles; i += 3)
        for (int offset : {40, 2, 17, 7})
            if (i+offset < numParticles) {
                force->addException(i+offset, i, sigma, 0.0);
                excluded.insert(make_pair(min(i, i+offset), max(i, i+offset)));
            }
    vector<Vec3> positions;
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < gridSize; i++)
        for (int j = 0; j < gridSize; j++)
            for (int k = 0; k < gridSize; k++)
                positions.push_back(Vec3(i+0.4*genrand_real2(sfmt), j+0.4*genrand_real2(sfmt), k+0.4*genrand_real2(sfmt))*spacing);
    system.addForce(force);
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    State state = context.getState(State::Energy);

    // Compute the expected energy directly as a sum of Lennard-Jones interactions.

    bool periodic = (method == GayBerneForce::CutoffPeriodic);
    bool useCutoff = (method != GayBerneForce::NoCutoff);
    double expectedEnergy = 0.0;
    for (int i = 0; i < numParticles; i++)
        for (int j = i+1; j < numParticles; j++) {
            if (excluded.find(make_pair(i, j)) != excluded.end())
                continue;
            Vec3 delta = positions[i]-positions[j];
            if (periodic)
                for (int c = 0; c < 3; c++)
                    delta[c] -= floor(delta[c]/boxSize+0.5)*boxSize;
            double r = sqrt(delta.dot(delta));
            if (useCutoff && r >= cutoff)
                continue;
            double sor6 = pow(sigma/r, 6.0);
            expectedEnergy += 4*epsilon*(sor6*sor6 - sor6);
        }
    ASSERT_EQUAL_TOL(expectedEnergy, state.getPotentialEnergy(), 1e-3);
}

void testLargeSystemTriclinic() {
    // Particles are ordered on a grid, so blocks of consecutive particles are long in some directions and
    // short in others.  For a triclinic box, the nearest periodic copy of a block's center is then not
    // always the copy that contains the nearest particles.  The particles are isotropic, so the interaction
    // is an ordinary Lennard-Jones potential and we can compute the expected energy directly.

    int gridSize = 8;
    double spacing = 0.3;
    double boxSize = gridSize*spacing;
    double cutoff = 0.58;
    double sigma = 0.2, epsilon = 0.5;
    int layers = 4;
    int numParticles = layers*gridSize*gridSize;
    Vec3 a(boxSize, 0, 0), b(0.35*boxSize, boxSize, 0), c(0.27*boxSize, -0.42*boxSize, boxSize);
    GayBerneForce* force = new GayBerneForce();
    force->setNonbondedMethod(GayBerneForce::CutoffPeriodic);
    force->setCutoffDistance(cutoff);
    System system;
    system.setDefaultPeriodicBoxVectors(a, b, c);
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        force->addParticle(sigma, epsilon, -1, -1, sigma, sigma, sigma, 1.0, 1.0, 1.0);
    }
    vector<Vec3> positions;
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < layers; i++)
        for (int j = 0; j < gridSize; j++)
            for (int k = 0; k < gridSize; k++)
                positions.push_back(Vec3(i+0.4*genrand_real2(sfmt), j+0.4*genrand_real2(sfmt), k+0.4*genrand_real2(sfmt))*spacing);
    system.addForce(force);
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    State state = context.getState(State::Energy);

    // Compute the expected energy directly as a sum of Lennard-Jones interactions.

    double expectedEnergy = 0.0;
    double cutoff2 = cutoff*cutoff;
    for (int i = 0; i < numParticles; i++)
        for (int j = i+1; j < numParticles; j++) {
            Vec3 d = positions[i]-positions[j];
            d -= c*floor(d[2]/c[2]+0.5);
            d -= b*floor(d[1]/b[1]+0.5);
            d -= a*floor(d[0]/a[0]+0.5);
            double r2 = d.dot(d);
            if (r2 < cutoff2) {
                double sor6 = pow(sigma*sigma/r2, 3.0);
                expectedEnergy += 4*epsilon*(sor6*sor6-sor6);
            }
        }
    ASSERT_EQUAL_TOL(expectedEnergy, state.getPotentialEnergy(), 1e-3);
}

void runPlatformTests();

int main(int argc, char* argv[]) {
    try {
        initializeTests(argc, argv);
        testPointParticles();
        testEnergyScales();
        testEnergyConservation();
        testForcesMatchEnergy();
        testExceptions();
        testManyNeighbors();
        testExclusions(GayBerneForce::NoCutoff);
        testExclusions(GayBerneForce::CutoffNonPeriodic);
        testExclusions(GayBerneForce::CutoffPeriodic);
        testLargeSystemTriclinic();
        runPlatformTests();
    }
    catch(const exception& e) {
        cout << "exception: " << e.what() << endl;
        return 1;
    }
    cout << "Done" << endl;
    return 0;
}
