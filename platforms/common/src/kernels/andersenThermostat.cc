/**
 * Apply the Andersen thermostat to adjust particle velocities.
 *
 * randomRange is supplied by the host as sqrt(2)*erfinv(p), where
 * p = 1-exp(-collisionFrequency*stepSize) is the requested collision
 * probability per step. The collision test below is |Z| < randomRange with
 * Z standard normal, so the collision probability is erf(randomRange/sqrt(2))
 * = erf(erfinv(p)) = p, exactly as requested. (Computing erf(p/sqrt(2)) here
 * instead gave erf(erf(p/sqrt(2))/sqrt(2)) ~ 0.64*p for small p, and capped
 * the probability at ~0.505: issue #5620.)
 */

KERNEL void applyAndersenThermostat(int numAtoms, float kT, GLOBAL mixed4* velm, real randomRange, GLOBAL const float4* RESTRICT random,
        unsigned int randomIndex, GLOBAL const int* RESTRICT atomGroups) {
    for (int index = GLOBAL_ID; index < numAtoms; index += GLOBAL_SIZE) {
        mixed4 velocity = velm[index];
        float4 selectRand = random[randomIndex+atomGroups[index]];
        float4 velRand = random[randomIndex+index];
        real scale = (selectRand.w > -randomRange && selectRand.w < randomRange ? 0 : 1);
        real add = (1-scale)*SQRT(kT*velocity.w);
        velocity.x = scale*velocity.x + add*velRand.x;
        velocity.y = scale*velocity.y + add*velRand.y;
        velocity.z = scale*velocity.z + add*velRand.z;
        velm[index] = velocity;
    }
}
