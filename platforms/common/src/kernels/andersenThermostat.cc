/**
 * Apply the Andersen thermostat to adjust particle velocities.
 */

KERNEL void applyAndersenThermostat(int numAtoms, float collisionFrequency, float kT, GLOBAL mixed4* velm, real stepSize, GLOBAL const float4* RESTRICT random,
        unsigned int randomIndex, GLOBAL const int* RESTRICT atomGroups) {
    float collisionProbability = (float) (1-EXP(-collisionFrequency*stepSize));
    for (int index = GLOBAL_ID; index < numAtoms; index += GLOBAL_SIZE) {
        mixed4 velocity = velm[index];
        float4 selectRand = random[randomIndex+atomGroups[index]];
        float4 velRand = random[randomIndex+index];
        real uniformRand = 0.5f*(1+ERF(selectRand.w/SQRT(2.0f)));
        if (uniformRand < collisionProbability) {
            real velocityScale = SQRT(kT*velocity.w);
            velocity.x = velocityScale*velRand.x;
            velocity.y = velocityScale*velRand.y;
            velocity.z = velocityScale*velRand.z;
            velm[index] = velocity;
        }
    }
}
