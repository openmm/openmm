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
#include <cassert>
#include <iostream>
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

void testTriclinicSkew() {
    // Strongly skewed reduced triclinic boxes: the wrapped-voxel window can
    // need several lattice images along a skewed axis, and shifted windows can
    // start below -n where the old (x+nx)%nx went negative (issue #5612).
    const double cutoffs[] = {0.927, 0.9657};
    Vec3 boxes[2][3] = {
        // case A: hexagonal cell (b_y < 3*cutoff)
        {Vec3(2.952, 0, 0), Vec3(-1.476, 2.5565, 0), Vec3(0, 0, 2.0608)},
        // case B: b_x, c_x, c_y all nonzero (negative modulo territory)
        {Vec3(2.7245, 0, 0), Vec3(-1.3622, 2.3594, 0), Vec3(-0.1215, 0.9410, 3.0862)},
    };
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(20261202, sfmt);
    for (int b = 0; b < 2; b++) {
        // the two issue placements
        vector<Vec3> particleList;
        if (b == 0) {
            particleList.push_back(Vec3(-0.1904, 2.0156, 0.6248));
            particleList.push_back(Vec3(-0.2014, 1.2404, 0.7755));
        } else {
            particleList.push_back(Vec3(-0.0162, 2.0677, 3.0268));
            particleList.push_back(Vec3(0.0239, 0.2366, 0.2467));
        }
        vector<set<int> > exclusions(2);
        NeighborList neighborList;
        computeNeighborListVoxelHash(neighborList, 2, particleList, exclusions, boxes[b], true, cutoffs[b]);
        verifyNeighborList(neighborList, 2, particleList, boxes[b], cutoffs[b]);
        // randomized in-box points, denser occupancy (missing pairs need voxel
        // neighbors to exist; 2-point placements alone under-detect)
        const int numParticles = 150;
        vector<Vec3> many(numParticles);
        for (int i = 0; i < numParticles; i++) {
            many[i][0] = genrand_real2(sfmt)*boxes[b][0][0]
                + genrand_real2(sfmt)*boxes[b][1][0] + genrand_real2(sfmt)*boxes[b][2][0];
            many[i][1] = genrand_real2(sfmt)*boxes[b][1][1]
                + genrand_real2(sfmt)*boxes[b][2][1];
            many[i][2] = genrand_real2(sfmt)*boxes[b][2][2];
        }
        vector<set<int> > manyExclusions(numParticles);
        computeNeighborListVoxelHash(neighborList, numParticles, many, manyExclusions, boxes[b], true, cutoffs[b]);
        verifyNeighborList(neighborList, numParticles, many, boxes[b], cutoffs[b]);
    }
}

int main() 
{
    try {
        testNeighborList();
        testPeriodic();
        testTriclinic();
        testCoordinateJustBelowZero();
        testTriclinicSkew();
    }
    catch(const exception& e) {
        cout << "exception: " << e.what() << endl;
        return 1;
    }
    cout << "Done" << endl;
    return 0;
}

