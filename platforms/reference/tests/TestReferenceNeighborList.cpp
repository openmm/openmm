/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit.                   *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2008 Stanford University and the Authors.           *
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
#include "ReferenceNeighborList.h"
#include "sfmt/SFMT.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <set>
#include <vector>

using namespace std;
using namespace OpenMM;

void testNeighborList()
{
    vector<Vec3> particleList(2);
    particleList[0] = Vec3(13.6, 0, 0);
    particleList[1] = Vec3(0, 0, 0);
    vector<set<int> > exclusions(2);
    
    NeighborList neighborList;

    Vec3 boxVectors[3];
    computeNeighborListNaive(neighborList, 2, particleList, exclusions, boxVectors, false, 13.7, 0.01);
    assert(neighborList.size() == 1);
    
    computeNeighborListNaive(neighborList, 2, particleList, exclusions, boxVectors, false, 13.5, 0.01);
    assert(neighborList.size() == 0);
    
    computeNeighborListVoxelHash(neighborList, 2, particleList, exclusions, boxVectors, false, 13.7, 0.01);
    assert(neighborList.size() == 1);
    
    computeNeighborListVoxelHash(neighborList, 2, particleList, exclusions, boxVectors, false, 13.5, 0.01);
    assert(neighborList.size() == 0);
}

double distance2(Vec3& pos1, Vec3& pos2, const Vec3* periodicBoxVectors) {
    Vec3 diff = pos1-pos2;
    diff -= periodicBoxVectors[2]*floor(diff[2]/periodicBoxVectors[2][2]+0.5);
    diff -= periodicBoxVectors[1]*floor(diff[1]/periodicBoxVectors[1][1]+0.5);
    diff -= periodicBoxVectors[0]*floor(diff[0]/periodicBoxVectors[0][0]+0.5);
    return diff.dot(diff);
}

void verifyNeighborList(NeighborList& list, int numParticles, vector<Vec3>& positions, const Vec3* periodicBoxVectors, double cutoff) {
    for (int i = 0; i < (int) list.size(); i++) {
        int particle1 = list[i].first;
        int particle2 = list[i].second;
        ASSERT(distance2(positions[particle1], positions[particle2], periodicBoxVectors) <= cutoff*cutoff);
    }
    int count = 0;
    for (int i = 0; i < numParticles; i++)
        for (int j = i+1; j < numParticles; j++)
            if (distance2(positions[i], positions[j], periodicBoxVectors) <= cutoff*cutoff)
                count++;
    ASSERT_EQUAL(count, list.size());
}

void testPeriodic() {
    const int numParticles = 100;
    const double cutoff = 3.0;
    Vec3 periodicBoxVectors[3];
    periodicBoxVectors[0] = Vec3(20, 0, 0);
    periodicBoxVectors[1] = Vec3(0, 15, 0);
    periodicBoxVectors[2] = Vec3(0, 0, 22);
    vector<Vec3> particleList(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);

    for (int i = 0; i <numParticles; i++) {
        particleList[i][0] = genrand_real2(sfmt)*periodicBoxVectors[0][0]*3;
        particleList[i][1] = genrand_real2(sfmt)*periodicBoxVectors[1][1]*3;
        particleList[i][2] = genrand_real2(sfmt)*periodicBoxVectors[2][2]*3;
    }
    vector<set<int> > exclusions(numParticles);
    NeighborList neighborList;
    computeNeighborListNaive(neighborList, numParticles, particleList, exclusions, periodicBoxVectors, true, cutoff);
    verifyNeighborList(neighborList, numParticles, particleList, periodicBoxVectors, cutoff);
    computeNeighborListVoxelHash(neighborList, numParticles, particleList, exclusions, periodicBoxVectors, true, cutoff);
    verifyNeighborList(neighborList, numParticles, particleList, periodicBoxVectors, cutoff);
}

void testTriclinic() {
    const int numParticles = 1000;
    const double cutoff = 3.0;
    Vec3 periodicBoxVectors[3];
    periodicBoxVectors[0] = Vec3(20, 0, 0);
    periodicBoxVectors[1] = Vec3(5, 15, 0);
    periodicBoxVectors[2] = Vec3(-3, -7, 22);
    vector<Vec3> particleList(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);

    for (int i = 0; i <numParticles; i++) {
        particleList[i][0] = genrand_real2(sfmt)*periodicBoxVectors[0][0]*3;
        particleList[i][1] = genrand_real2(sfmt)*periodicBoxVectors[1][1]*3;
        particleList[i][2] = genrand_real2(sfmt)*periodicBoxVectors[2][2]*3;
    }
    vector<set<int> > exclusions(numParticles);
    NeighborList neighborList;
    computeNeighborListNaive(neighborList, numParticles, particleList, exclusions, periodicBoxVectors, true, cutoff);
    verifyNeighborList(neighborList, numParticles, particleList, periodicBoxVectors, cutoff);
    computeNeighborListVoxelHash(neighborList, numParticles, particleList, exclusions, periodicBoxVectors, true, cutoff);
    verifyNeighborList(neighborList, numParticles, particleList, periodicBoxVectors, cutoff);
}

void testCoordinateJustBelowZero() {
    // A coordinate a hair below zero wraps to exactly the box size in floating
    // point.  The particle must still be found by its neighbors.
    const double cutoff = 1.0;
    Vec3 orthorhombic[3] = {Vec3(3, 0, 0), Vec3(0, 3, 0), Vec3(0, 0, 3)};
    Vec3 triclinic[3] = {Vec3(3, 0, 0), Vec3(0.5, 3, 0), Vec3(-0.4, -0.7, 3)};
    for (Vec3* periodicBoxVectors : {orthorhombic, triclinic}) {
        for (int axis = 0; axis < 3; axis++) {
            vector<Vec3> particleList(2);
            particleList[0] = Vec3(0.1, 0.1, 0.1);
            particleList[0][axis] = -1e-17;
            particleList[1] = Vec3(0.5, 0.2, 0.3);
            vector<set<int> > exclusions(2);
            NeighborList neighborList;
            computeNeighborListVoxelHash(neighborList, 2, particleList, exclusions, periodicBoxVectors, true, cutoff);
            verifyNeighborList(neighborList, 2, particleList, periodicBoxVectors, cutoff);
        }
    }
}

double minimumImageDistance2(const Vec3& pos1, const Vec3& pos2, const Vec3* periodicBoxVectors) {
    // Find the nearest periodic image by brute force.

    Vec3 diff = pos1-pos2;
    diff -= periodicBoxVectors[2]*floor(diff[2]/periodicBoxVectors[2][2]+0.5);
    diff -= periodicBoxVectors[1]*floor(diff[1]/periodicBoxVectors[1][1]+0.5);
    diff -= periodicBoxVectors[0]*floor(diff[0]/periodicBoxVectors[0][0]+0.5);
    double minDist2 = diff.dot(diff);
    for (int i = -2; i <= 2; i++)
        for (int j = -2; j <= 2; j++)
            for (int k = -2; k <= 2; k++) {
                Vec3 d = diff + periodicBoxVectors[0]*i + periodicBoxVectors[1]*j + periodicBoxVectors[2]*k;
                minDist2 = min(minDist2, d.dot(d));
            }
    return minDist2;
}

void verifyNeighborListBruteForce(NeighborList& list, int numParticles, vector<Vec3>& positions, const Vec3* periodicBoxVectors, double cutoff) {
    // Every pair within the cutoff should be listed exactly once.

    set<pair<int, int> > listedPairs;
    for (auto& p : list) {
        pair<int, int> key(min(p.first, p.second), max(p.first, p.second));
        ASSERT(listedPairs.insert(key).second);
    }
    for (int i = 0; i < numParticles; i++)
        for (int j = i+1; j < numParticles; j++) {
            bool inRange = (minimumImageDistance2(positions[i], positions[j], periodicBoxVectors) <= cutoff*cutoff);
            bool listed = (listedPairs.find(make_pair(i, j)) != listedPairs.end());
            ASSERT_EQUAL(inRange, listed);
        }
}

void testSmallTriclinicBoxes() {
    // In a box only a few times larger than the cutoff, the search window along an axis can be wider than the
    // box, and in a skewed box it can be shifted by more than the box width.  First check two cases that used
    // to miss a pair (one with each problem), then many random boxes.

    vector<set<int> > exclusions(2);
    NeighborList neighborList;
    Vec3 hexagonalBox[3] = {Vec3(2.952, 0, 0), Vec3(-1.476, 2.556506992, 0), Vec3(0, 0, 2.06084)};
    vector<Vec3> particleList = {Vec3(-0.1904, 2.0156, 0.6248), Vec3(-0.2014, 1.2404, 0.7755)};
    computeNeighborListVoxelHash(neighborList, 2, particleList, exclusions, hexagonalBox, true, 0.927);
    verifyNeighborListBruteForce(neighborList, 2, particleList, hexagonalBox, 0.927);
    Vec3 skewedBox[3] = {Vec3(2.72445536, 0, 0), Vec3(-1.36222768, 2.35944756, 0), Vec3(-0.12154964, 0.94100963, 3.0862448)};
    particleList = {Vec3(-0.0162, 2.0677, 3.0268), Vec3(0.0239, 0.2366, 0.2467)};
    computeNeighborListVoxelHash(neighborList, 2, particleList, exclusions, skewedBox, true, 0.9657);
    verifyNeighborListBruteForce(neighborList, 2, particleList, skewedBox, 0.9657);

    const int numParticles = 150;
    const double cutoff = 1.0;
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    particleList.resize(numParticles);
    exclusions.resize(numParticles);
    for (int trial = 0; trial < 50; trial++) {
        // Create a random box in reduced form, with every width at least twice the cutoff.

        Vec3 periodicBoxVectors[3];
        double minWidth;
        do {
            double ax = cutoff*(2.05+2.45*genrand_real2(sfmt));
            double by = cutoff*(2.05+2.45*genrand_real2(sfmt));
            double cz = cutoff*(2.05+2.45*genrand_real2(sfmt));
            double bx = ax*(genrand_real2(sfmt)-0.5);
            if (trial%4 == 0) {
                // A hexagonal cell
                bx = -0.5*ax;
                by = ax*sqrt(3.0)/2;
            }
            periodicBoxVectors[0] = Vec3(ax, 0, 0);
            periodicBoxVectors[1] = Vec3(bx, by, 0);
            periodicBoxVectors[2] = Vec3(ax*(genrand_real2(sfmt)-0.5), by*(genrand_real2(sfmt)-0.5), cz);
            double volume = ax*by*cz;
            Vec3 bc = periodicBoxVectors[1].cross(periodicBoxVectors[2]);
            Vec3 ca = periodicBoxVectors[2].cross(periodicBoxVectors[0]);
            minWidth = min(cz, volume/sqrt(max(bc.dot(bc), ca.dot(ca))));
        } while (minWidth < 2*cutoff);
        for (int i = 0; i < numParticles; i++)
            particleList[i] = periodicBoxVectors[0]*(3*genrand_real2(sfmt)-1) + periodicBoxVectors[1]*(3*genrand_real2(sfmt)-1) + periodicBoxVectors[2]*(3*genrand_real2(sfmt)-1);
        computeNeighborListVoxelHash(neighborList, numParticles, particleList, exclusions, periodicBoxVectors, true, cutoff);
        verifyNeighborListBruteForce(neighborList, numParticles, particleList, periodicBoxVectors, cutoff);
    }
}

int main() 
{
    try {
        testNeighborList();
        testPeriodic();
        testTriclinic();
        testCoordinateJustBelowZero();
        testSmallTriclinicBoxes();
    }
    catch(const exception& e) {
        cout << "exception: " << e.what() << endl;
        return 1;
    }
    cout << "Done" << endl;
    return 0;
}

