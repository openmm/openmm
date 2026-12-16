/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit.                   *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2008-2026 Stanford University and the Authors.      *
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

#include "openmm/internal/AssertionUtilities.h"
#include "openmm/MonteCarloBarostat.h"
#include "openmm/Context.h"
#include "openmm/CustomIntegrator.h"
#include "openmm/HarmonicBondForce.h"
#include "openmm/NonbondedForce.h"
#include "openmm/System.h"
#include "openmm/LangevinIntegrator.h"
#include "openmm/VerletIntegrator.h"
#include "sfmt/SFMT.h"
#include "SimTKOpenMMRealType.h"
#include <iostream>
#include <vector>

using namespace OpenMM;
using namespace std;

void testChangingBoxSize() {
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(4, 0, 0), Vec3(0, 5, 0), Vec3(0, 0, 6));
    system.addParticle(1.0);
    NonbondedForce* nb = new NonbondedForce();
    nb->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    nb->setCutoffDistance(2.0);
    nb->addParticle(1, 0.5, 0.5);
    system.addForce(nb);
    LangevinIntegrator integrator(300.0, 1.0, 0.01);
    Context context(system, integrator, platform);
    vector<Vec3> positions;
    positions.push_back(Vec3());
    context.setPositions(positions);
    Vec3 x, y, z;
    context.getState(State::Forces).getPeriodicBoxVectors(x, y, z);
    ASSERT_EQUAL_VEC(Vec3(4, 0, 0), x, 0);
    ASSERT_EQUAL_VEC(Vec3(0, 5, 0), y, 0);
    ASSERT_EQUAL_VEC(Vec3(0, 0, 6), z, 0);
    context.setPeriodicBoxVectors(Vec3(7, 0, 0), Vec3(0, 8, 0), Vec3(0, 0, 9));
    context.getState(State::Forces).getPeriodicBoxVectors(x, y, z);
    ASSERT_EQUAL_VEC(Vec3(7, 0, 0), x, 0);
    ASSERT_EQUAL_VEC(Vec3(0, 8, 0), y, 0);
    ASSERT_EQUAL_VEC(Vec3(0, 0, 9), z, 0);
    
    // Shrinking the box too small should produce an exception.
    
    context.setPeriodicBoxVectors(Vec3(7, 0, 0), Vec3(0, 3.9, 0), Vec3(0, 0, 9));
    bool ok = true;
    try {
        context.getState(State::Forces).getPeriodicBoxVectors(x, y, z);
        ok = false;
    }
    catch (exception& ex) {
    }
    ASSERT(ok);
}

void testPressurePreservesPositions() {
    // Changing the box unwraps the particle, which can change the mixed precision correction.
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(4, 0, 0), Vec3(0, 4, 0), Vec3(0, 0, 4));
    system.addParticle(1.0);
    NonbondedForce* nb = new NonbondedForce();
    nb->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    nb->addParticle(0, 1, 0);
    system.addForce(nb);
    MonteCarloBarostat* barostat = new MonteCarloBarostat(1.0, 300.0);
    system.addForce(barostat);
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions({Vec3(4.1, 0, 0)});
    Vec3 before = context.getState(State::Positions).getPositions()[0];
    barostat->computeCurrentPressure(context);
    Vec3 after = context.getState(State::Positions).getPositions()[0];
    ASSERT(before == after);
}

void testIdealGas() {
    const int numParticles = 64;
    const int frequency = 10;
    const int steps = 1000;
    const double pressure = 1.5;
    const double pressureInMD = pressure*(AVOGADRO*1e-25); // pressure in kJ/mol/nm^3
    const double temp[] = {300.0, 600.0, 1000.0};
    const double initialVolume = numParticles*BOLTZ*temp[1]/pressureInMD;
    const double initialLength = std::pow(initialVolume, 1.0/3.0);

    // Create a gas of noninteracting particles.

    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(initialLength, 0, 0), Vec3(0, 0.5*initialLength, 0), Vec3(0, 0, 2*initialLength));
    vector<Vec3> positions(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numParticles; ++i) {
        system.addParticle(1.0);
        positions[i] = Vec3(initialLength*genrand_real2(sfmt), 0.5*initialLength*genrand_real2(sfmt), 2*initialLength*genrand_real2(sfmt));
    }
    MonteCarloBarostat* barostat = new MonteCarloBarostat(pressure, temp[0], frequency);
    system.addForce(barostat);
    HarmonicBondForce* bonds = new HarmonicBondForce();
    bonds->setUsesPeriodicBoundaryConditions(true);
    system.addForce(bonds); // So it won't complain the system is non-periodic.

    // Test it for three different temperatures.

    for (int i = 0; i < 3; i++) {
        barostat->setDefaultTemperature(temp[i]);
        LangevinIntegrator integrator(temp[i], 0.1, 0.01);
        Context context(system, integrator, platform);
        context.setPositions(positions);

        // Let it equilibrate.

        integrator.step(10000);

        // Now run it for a while and see if the volume is correct.

        double volume = 0.0;
        double avgPressure = 0.0;
        for (int j = 0; j < steps; ++j) {
            Vec3 box[3];
            context.getState(0).getPeriodicBoxVectors(box[0], box[1], box[2]);
            volume += box[0][0]*box[1][1]*box[2][2];
            ASSERT_EQUAL_TOL(0.5*box[0][0], box[1][1], 1e-5);
            ASSERT_EQUAL_TOL(2*box[0][0], box[2][2], 1e-5);
            integrator.step(frequency);
            avgPressure += barostat->computeCurrentPressure(context);
        }
        volume /= steps;
        avgPressure /= steps;
        double expected = (numParticles+1)*BOLTZ*temp[i]/pressureInMD;
        ASSERT_USUALLY_EQUAL_TOL(expected, volume, 3/std::sqrt((double) steps));
        ASSERT_USUALLY_EQUAL_TOL(pressure, avgPressure, 0.1);
    }
}

void checkContinuity(State& state, vector<Vec3>& last, vector<Vec3>& current, double threshold) {
    // Copy the previously current positions before we overwrite them.

    last.assign(current.begin(), current.end());

    // Get the current box vectors.

    Vec3 a, b, c;
    state.getPeriodicBoxVectors(a, b, c);

    // Get the current positions in reduced coordinates accounting for only the
    // box matrix diagonal, corresponding with how MonteCarloFlexibleBarostat
    // works: when the box vectors change, coordinates are rescaled with the
    // diagonal elements but not sheared with the off-diagonal elements.

    const vector<Vec3>& positions = state.getPositions();
    current.resize(positions.size());
    for(int i = 0; i < positions.size(); i++) {
        Vec3 pos = positions[i];
        current[i] = Vec3(pos[0] / a[0], pos[1] / b[1], pos[2] / c[2]);
    }

    // Make sure particles have not moved too far since the last step.  Use
    // last.size() since on the first step last will be empty and current will
    // contain the initial coordinates.

    for (int j = 0; j < last.size(); j++) {
        Vec3 delta = current[j] - last[j];
        ASSERT_USUALLY_TRUE(sqrt(delta.dot(delta)) < threshold);
    }
}

void testContinuity() {
    // Tests that particles do not get swapped or jump across periodic box
    // boundaries due to improper handling of atom reordering in the barostat.

    const int numParticles = 64;
    const double pressure = 1.5;
    const double pressureInMD = pressure*(AVOGADRO*1e-25); // pressure in kJ/mol/nm^3
    const double temp = 300.0;
    const double initialVolume = numParticles*BOLTZ*temp/pressureInMD;
    const double initialLength = std::pow(initialVolume, 1.0/3.0);

    // Create a gas of particles.

    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(initialLength, 0, 0), Vec3(0, 0.8*initialLength, 0), Vec3(0, 0, 1.25*initialLength));
    vector<Vec3> positions(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numParticles; ++i) {
        system.addParticle(1.0);
        positions[i] = Vec3(initialLength*genrand_real2(sfmt), 0.8*initialLength*genrand_real2(sfmt), 1.25*initialLength*genrand_real2(sfmt));
    }
    MonteCarloBarostat* barostat = new MonteCarloBarostat(pressure, temp);
    system.addForce(barostat);

    // Add a nonbonded force (to ensure that atom reordering takes place).

    NonbondedForce* pair = new NonbondedForce();
    pair->setCutoffDistance(2.5);
    pair->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    for (int i = 0; i < numParticles; i++) {
        pair->addParticle(0.0, 1.0, 0.1);
    }
    system.addForce(pair);

    barostat->setDefaultTemperature(temp);
    LangevinIntegrator integrator(temp, 0.1, 0.005);
    Context context(system, integrator, platform);
    context.setPositions(positions);

    vector<Vec3> last, current;

    // Warm up.

    barostat->setFrequency(1);
    integrator.step(2500);

    // Check with rescaling on.

    for (int i = 0; i < 2500; i++) {
        integrator.step(1);
        State state = context.getState(State::Positions);
        checkContinuity(state, last, current, 0.01);
    }

    // Check with rescaling on and pressure computation.

    for (int i = 0; i < 2500; i++) {
        integrator.step(1);
        barostat->computeCurrentPressure(context);
        State state = context.getState(State::Positions);
        checkContinuity(state, last, current, 0.01);
    }

    // Check with rescaling off and pressure computation.

    barostat->setFrequency(0);
    for (int i = 0; i < 2500; i++) {
        integrator.step(1);
        barostat->computeCurrentPressure(context);
        State state = context.getState(State::Positions);
        checkContinuity(state, last, current, 0.01);
    }
}

void testMoleculeScaling(bool rigid) {
    int numMolecules = 10;
    double initialWidth = 3.0;

    // Create a system of diatomic molecules.

    System system;
    Vec3 initialBox[] = {Vec3(initialWidth, 0, 0), Vec3(0, initialWidth, 0), Vec3(0, 0, initialWidth)};
    system.setDefaultPeriodicBoxVectors(initialBox[0], initialBox[1], initialBox[2]);
    HarmonicBondForce* bonds = new HarmonicBondForce();
    system.addForce(bonds);
    NonbondedForce* nonbonded = new NonbondedForce();
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    system.addForce(nonbonded);
    MonteCarloBarostat* barostat = new MonteCarloBarostat(1.0, 300.0, 1, rigid);
    system.addForce(barostat);
    vector<Vec3> positions;
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numMolecules; i++) {
        system.addParticle(1.0);
        system.addParticle(1.0);
        bonds->addBond(2*i, 2*i+1, 0.2, 1000.0);
        nonbonded->addParticle(0.0, 0.1, 1.0);
        nonbonded->addParticle(0.0, 0.1, 1.0);
        Vec3 pos1(initialWidth*genrand_real2(sfmt), initialWidth*genrand_real2(sfmt), initialWidth*genrand_real2(sfmt));
        Vec3 delta(genrand_real2(sfmt)-0.5, genrand_real2(sfmt)-0.5, genrand_real2(sfmt)-0.5);
        delta /= sqrt(delta.dot(delta));
        positions.push_back(pos1);
        positions.push_back(pos1+delta);
    }

    // Use an integrator that applies the barostat but nothing else.

    CustomIntegrator integrator(1.0);
    integrator.addUpdateContextState();

    // Let the barostat make some moves.

    Context context(system, integrator, platform);
    context.setPositions(positions);
    integrator.step(100);
    State state = context.getState(State::Positions);

    // The box size should have changed.

    Vec3 finalBox[3];
    state.getPeriodicBoxVectors(finalBox[0], finalBox[1], finalBox[2]);
    ASSERT(finalBox[0][0] != initialBox[0][0]);

    // See if the molecules were scaled correctly.

    Vec3 boxScale(finalBox[0][0]/initialBox[0][0], finalBox[1][1]/initialBox[1][1], finalBox[2][2]/initialBox[2][2]);
    for (int i = 0; i < numMolecules; i++) {
        Vec3 delta1 = positions[2*i+1]-positions[2*i];
        Vec3 delta2 = state.getPositions()[2*i+1]-state.getPositions()[2*i];
        if (rigid) {
            ASSERT_EQUAL_VEC(delta1, delta2, 1e-5);
        }
        else {
            Vec3 expected(delta1[0]*boxScale[0], delta1[1]*boxScale[1], delta1[2]*boxScale[2]);
            ASSERT_EQUAL_VEC(expected, delta2, 1e-5);
        }
    }
}

void testLargeMoleculeScaling() {
    // Molecules with many atoms are scaled differently from small ones, so check a
    // mixture of sizes: each molecule's center should scale with the box and its
    // internal geometry should not change.

    const vector<int> sizes = {2, 40, 3, 100, 33, 5, 1, 300, 32};
    const int numMolecules = sizes.size();
    double initialWidth = 4.0;
    System system;
    Vec3 initialBox[] = {Vec3(initialWidth, 0, 0), Vec3(0, initialWidth, 0), Vec3(0, 0, initialWidth)};
    system.setDefaultPeriodicBoxVectors(initialBox[0], initialBox[1], initialBox[2]);
    HarmonicBondForce* bonds = new HarmonicBondForce();
    system.addForce(bonds);
    NonbondedForce* nonbonded = new NonbondedForce();
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    system.addForce(nonbonded);
    system.addForce(new MonteCarloBarostat(1.0, 300.0, 1, true));
    vector<Vec3> positions;
    vector<int> firstAtom;
    // Give each molecule a separate region, with some centers outside the primary box.
    for (int i = 0; i < numMolecules; i++) {
        firstAtom.push_back(positions.size());
        Vec3 origin(1.1*(i%3-1), 1.1*(i/3-1), 0.1*(i+1));
        for (int j = 0; j < sizes[i]; j++) {
            int atom = system.addParticle(1.0);
            nonbonded->addParticle(0.0, 0.1, 1.0);
            if (j > 0)
                bonds->addBond(atom-1, atom, 0.1, 1000.0);
            // Fold the chain back and forth in layers, keeping all sites at least one sigma apart.
            int x = (j/10)%2 == 0 ? j%10 : 9-j%10;
            int y = (j/100)%2 == 0 ? (j/10)%10 : 9-(j/10)%10;
            positions.push_back(origin+0.1*Vec3(x, y, j/100));
        }
    }
    firstAtom.push_back(positions.size());
    CustomIntegrator integrator(1.0);
    integrator.addUpdateContextState();
    Context context(system, integrator, platform);
    context.setPositions(positions);
    integrator.step(100);
    State state = context.getState(State::Positions);
    Vec3 finalBox[3];
    state.getPeriodicBoxVectors(finalBox[0], finalBox[1], finalBox[2]);
    ASSERT(finalBox[0][0] != initialBox[0][0]);
    Vec3 boxScale(finalBox[0][0]/initialBox[0][0], finalBox[1][1]/initialBox[1][1], finalBox[2][2]/initialBox[2][2]);
    double tol = 1e-5;
    for (const string& property : platform.getPropertyNames())
        if (property == "Precision" && platform.getPropertyValue(context, property) == "double")
            tol = 1e-10;
    for (int i = 0; i < numMolecules; i++) {
        Vec3 center1, center2;
        for (int atom = firstAtom[i]; atom < firstAtom[i+1]; atom++) {
            center1 += positions[atom];
            center2 += state.getPositions()[atom];
        }
        center1 /= sizes[i];
        center2 /= sizes[i];
        ASSERT_EQUAL_VEC(Vec3(center1[0]*boxScale[0], center1[1]*boxScale[1], center1[2]*boxScale[2]), center2, tol);
        for (int atom = firstAtom[i]+1; atom < firstAtom[i+1]; atom++)
            ASSERT_EQUAL_VEC(positions[atom]-positions[atom-1], state.getPositions()[atom]-state.getPositions()[atom-1], 1e-5);
    }
}

void testMolecularGas(bool rigid) {
    const int numMolecules = 256;
    const int frequency = 5;
    const int steps = 1000;
    const double pressure = 1.5;
    const double pressureInMD = pressure*(AVOGADRO*1e-25); // pressure in kJ/mol/nm^3
    const double temp = 300.0;
    const double initialVolume = numMolecules*BOLTZ*temp/pressureInMD;
    const double initialLength = std::pow(initialVolume, 1.0/3.0);

    // Create a gas of noninteracting molecules.

    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(initialLength, 0, 0), Vec3(0, 0.5*initialLength, 0), Vec3(0, 0, 2*initialLength));
    MonteCarloBarostat* barostat = new MonteCarloBarostat(pressure, temp, frequency, rigid);
    system.addForce(barostat);
    HarmonicBondForce* bonds = new HarmonicBondForce();
    bonds->setUsesPeriodicBoundaryConditions(true);
    system.addForce(bonds);
    vector<Vec3> positions;
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numMolecules; ++i) {
        if (i == 0) {
            // Make one molecule massless to make sure that doesn't cause any problems.

            system.addParticle(0.0);
            system.addParticle(0.0);
            system.addParticle(0.0);
        }
        else {
            system.addParticle(1.0);
            system.addParticle(2.0);
            system.addParticle(3.0);
        }
        Vec3 pos(initialLength*genrand_real2(sfmt), 0.5*initialLength*genrand_real2(sfmt), 2*initialLength*genrand_real2(sfmt));
        bonds->addBond(positions.size(), positions.size()+1, 0.1, 1.0);
        bonds->addBond(positions.size(), positions.size()+2, 0.1, 1.0);
        positions.push_back(pos);
        positions.push_back(pos+Vec3(0.1, 0.0, 0.0));
        positions.push_back(pos+Vec3(0.0, 0.1, 0.0));
    }

    // Simulate it and see if the pressure is correct..

    LangevinIntegrator integrator(temp, 0.1, 0.01);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    integrator.step(10000);
    double avgPressure = 0.0;
    for (int j = 0; j < steps; ++j) {
        integrator.step(frequency);
        avgPressure += barostat->computeCurrentPressure(context);
    }
    avgPressure /= steps;
    ASSERT_USUALLY_EQUAL_TOL(pressure, avgPressure, 0.1);
}

void testRandomSeed() {
    const int numParticles = 8;
    const double temp = 100.0;
    const double pressure = 1.5;
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(8, 0, 0), Vec3(0, 8, 0), Vec3(0, 0, 8));
    VerletIntegrator integrator(0.01);
    NonbondedForce* forceField = new NonbondedForce();
    forceField->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    for (int i = 0; i < numParticles; ++i) {
        system.addParticle(2.0);
        forceField->addParticle((i%2 == 0 ? 1.0 : -1.0), 1.0, 5.0);
    }
    system.addForce(forceField);
    MonteCarloBarostat* barostat = new MonteCarloBarostat(pressure, temp, 1);
    system.addForce(barostat);
    vector<Vec3> positions(numParticles);
    vector<Vec3> velocities(numParticles);
    for (int i = 0; i < numParticles; ++i) {
        positions[i] = Vec3((i%2 == 0 ? 2 : -2), (i%4 < 2 ? 2 : -2), (i < 4 ? 2 : -2));
        velocities[i] = Vec3(0, 0, 0);
    }

    // Try twice with the same random seed.

    barostat->setRandomNumberSeed(5);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    context.setVelocities(velocities);
    integrator.step(10);
    State state1 = context.getState(State::Positions);
    context.reinitialize();
    context.setPositions(positions);
    context.setVelocities(velocities);
    integrator.step(10);
    State state2 = context.getState(State::Positions);

    // Try twice with a different random seed.

    barostat->setRandomNumberSeed(10);
    context.reinitialize();
    context.setPositions(positions);
    context.setVelocities(velocities);
    integrator.step(10);
    State state3 = context.getState(State::Positions);
    context.reinitialize();
    context.setPositions(positions);
    context.setVelocities(velocities);
    integrator.step(10);
    State state4 = context.getState(State::Positions);

    // Compare the results.

    for (int i = 0; i < numParticles; i++) {
        for (int j = 0; j < 3; j++) {
            ASSERT(state1.getPositions()[i][j] == state2.getPositions()[i][j]);
            ASSERT(state3.getPositions()[i][j] == state4.getPositions()[i][j]);
            ASSERT(state1.getPositions()[i][j] != state3.getPositions()[i][j]);
        }
    }
}

void testWater() {
    const int gridSize = 8;
    const int numMolecules = gridSize*gridSize*gridSize;
    const int frequency = 10;
    const int steps = 400;
    const double temp = 273.15;
    const double pressure = 3;
    const double spacing = 0.32;
    const double angle = 109.47*M_PI/180;
    const double dOH = 0.1;
    const double dHH = dOH*2*std::sin(0.5*angle);

    // Create a box of SPC water molecules.

    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(gridSize*spacing, 0, 0), Vec3(0, gridSize*spacing, 0), Vec3(0, 0, gridSize*spacing));
    NonbondedForce* nonbonded = new NonbondedForce();
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    nonbonded->setUseDispersionCorrection(true);
    vector<Vec3> positions;
    Vec3 offset1(dOH, 0, 0);
    Vec3 offset2(dOH*std::cos(angle), dOH*std::sin(angle), 0);
    for (int i = 0; i < gridSize; ++i) {
        for (int j = 0; j < gridSize; ++j) {
            for (int k = 0; k < gridSize; ++k) {
                int firstParticle = system.getNumParticles();
                system.addParticle(16.0);
                system.addParticle(1.0);
                system.addParticle(1.0);
                nonbonded->addParticle(-0.82, 0.316557, 0.650194);
                nonbonded->addParticle(0.41, 1, 0);
                nonbonded->addParticle(0.41, 1, 0);
                Vec3 pos = Vec3(spacing*i, spacing*j, spacing*k);
                positions.push_back(pos);
                positions.push_back(pos+offset1);
                positions.push_back(pos+offset2);
                system.addConstraint(firstParticle, firstParticle+1, dOH);
                system.addConstraint(firstParticle, firstParticle+2, dOH);
                system.addConstraint(firstParticle+1, firstParticle+2, dHH);
                nonbonded->addException(firstParticle, firstParticle+1, 0, 1, 0);
                nonbonded->addException(firstParticle, firstParticle+2, 0, 1, 0);
                nonbonded->addException(firstParticle+1, firstParticle+2, 0, 1, 0);
            }
        }
    }
    system.addForce(nonbonded);
    MonteCarloBarostat* barostat = new MonteCarloBarostat(pressure, temp, frequency);
    system.addForce(barostat);

    // Simulate it and see if the density matches the expected value (1 g/mL).

    LangevinIntegrator integrator(temp, 1.0, 0.002);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    integrator.step(2000);
    double volume = 0.0;
    for (int j = 0; j < steps; ++j) {
        Vec3 box[3];
        context.getState(0).getPeriodicBoxVectors(box[0], box[1], box[2]);
        volume += box[0][0]*box[1][1]*box[2][2];
        integrator.step(frequency);
    }
    volume /= steps;
    double density = numMolecules*18/(AVOGADRO*volume*1e-21);
    ASSERT_USUALLY_EQUAL_TOL(1.0, density, 0.02);
}

void testLJPressure() {
    const int gridSize = 8;
    const int frequency = 10;
    const int steps = 1000;
    const double spacing = 1.2;
    const double temp = 150.0;
    const double pressure = 10.0;

    // Create a gas of LJ particles.  This is much more compressible than water, which means
    // the fluctuations in pressure are much smaller and it's easier to compute the average.

    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(gridSize*spacing, 0, 0), Vec3(0, gridSize*spacing, 0), Vec3(0, 0, gridSize*spacing));
    NonbondedForce* nonbonded = new NonbondedForce();
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    vector<Vec3> positions;
    for (int i = 0; i < gridSize; ++i) {
        for (int j = 0; j < gridSize; ++j) {
            for (int k = 0; k < gridSize; ++k) {
                system.addParticle(1.0);
                nonbonded->addParticle(0.0, 1.0, 1.0);
                positions.push_back(Vec3(spacing*i, spacing*j, spacing*k));
            }
        }
    }
    system.addForce(nonbonded);
    MonteCarloBarostat* barostat = new MonteCarloBarostat(pressure, temp, frequency);
    system.addForce(barostat);

    // Simulate it and see if the average instantaneous pressure matches the heat bath pressure.

    LangevinIntegrator integrator(temp, 1.0, 0.01);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    integrator.step(1000);
    double avgPressure = 0.0;
    for (int j = 0; j < steps; ++j) {
        Vec3 box[3];
        context.getState(0).getPeriodicBoxVectors(box[0], box[1], box[2]);
        avgPressure += barostat->computeCurrentPressure(context);
        integrator.step(frequency);
    }
    avgPressure /= steps;
    ASSERT_USUALLY_EQUAL_TOL(pressure, avgPressure, 0.1);
}

void runPlatformTests();

int main(int argc, char* argv[]) {
    try {
        initializeTests(argc, argv);
        testChangingBoxSize();
        testPressurePreservesPositions();
        testIdealGas();
        testContinuity();
        testMoleculeScaling(true);
        testMoleculeScaling(false);
        testLargeMoleculeScaling();
        testMolecularGas(true);
        testMolecularGas(false);
        testRandomSeed();
        // Don't run testWater() or testLJPressure() here, because they're very slow on
        // Reference platform.  Individual platforms can run them from runPlatformTests().
        runPlatformTests();
    }
    catch(const exception& e) {
        cout << "exception: " << e.what() << endl;
        return 1;
    }
    cout << "Done" << endl;
    return 0;
}
