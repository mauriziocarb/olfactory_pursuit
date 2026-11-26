#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define DT 0.01
#define V0 1.
#define D_R 0.1              // Rotational diffusion 0.26 rad^2/s
#define TUMBLE_TIME 3.      // Tumble rate 1/tau_p
#define DECAY_TIME .5       // Exponential decay rate

// Gaussian noise
double boundaries(double x, double L) {
    if(x>=L) x-=L;
    else if(x<0) x+=L;
    return x;
}

double randn() {
    double U = ((double) rand() + 1.0) / ((double) RAND_MAX + 2.0);
    double V = rand() / (double)RAND_MAX;
    return sqrt(-2.0 * log(U)) * cos(2 * M_PI * V);
}

// Exponential random variable
double randexp(double lambda) {
    double u = rand() / (double)RAND_MAX;
    return -log(1.0 - u) / lambda;
}

// Poisson distributed number of emitted tracers per time step
int randpoisson(double lambda) {
    int k = 0;
    double L = exp(-lambda);
    double p = 1.0;
    do {
        k++;
        p *= (double)rand() / RAND_MAX;
    } while (p > L);
    return k - 1;
}



void move_continuous_RT_source(int LX, int LY, double LAM, double EMISSION_RATE, double t0, double TOTAL_TIME) {
//check v0*TOTAL_TIME < DX
//check found
    double TRACER_DIFFUSION = pow(LAM,2)/DECAY_TIME;
    double time;
    int i,j,k,t;
    int num_emit,found,N_tracers_alive;
    int steps = (int)(TOTAL_TIME / DT);
//    printf("check modeling %.6f\n", V0/sqrt(TRACER_DIFFUSION/DECAY_TIME));
//    Particle p = {L/2, L/2, V0, 0.0, 0.0};


    ////
    for(k=0;k<NS;k++) Lag_hits[k] = 0;

    ////add up already alive tracers
    for (i = 0; i < N_TRACERS; i++)
        if (tracers[i].alive) {
            k = NY*floor(tracers[i].x) + floor(tracers[i].y);
            Lag_hits[k] += 1;
        }

    for (t = 0; t < steps; t++) {
    
        // Tumble or rotate diffusively
        if (((double) rand() / RAND_MAX) < DT/TUMBLE_TIME) {
            RT_source.theta += 2*((double) rand()) * M_PI/ RAND_MAX;
        } else {
            RT_source.theta += sqrt(2 * D_R * DT) * randn();
        }

        // Move particle
        RT_source.vx = V0 * cos(RT_source.theta);
        RT_source.vy = V0 * sin(RT_source.theta);
        RT_source.x += RT_source.vx * DT;
        RT_source.y += RT_source.vy * DT;
        RT_source.x  = boundaries(RT_source.x, LX);
        RT_source.y  = boundaries(RT_source.y, LY);

	//check found
	//if so, return 

//    if(t%Nsave==0)     fprintf(fparticle, "%.2f %.5f %.5f \n", time, RT_source.x, RT_source.y);

        // Emit new tracers
        num_emit = randpoisson(EMISSION_RATE * DT); //check
        for (j = 0; j < num_emit; j++) {
            // Find a free (dead) slot
            found = 0;
            for (i = 0; i < N_TRACERS; i++) {
                if (!tracers[i].alive) {
                    tracers[i].x = RT_source.x;
                    tracers[i].y = RT_source.y;
                    tracers[i].lifetime = randexp(1./DECAY_TIME);
                    tracers[i].age = 0;
                    tracers[i].alive = 1;
                    found = 1;
                    break;
                }
            }
            if (!found) {
                // If buffer full, overwrite a random tracer
                printf("WARNING, overwriting tracers!\n");
                k = rand() % N_TRACERS;
                /////////////
                i = NY*floor(tracers[k].x) + floor(tracers[k].y);
                Lag_hits[i] = max(Lag_hits[i]-1,0);
                /////////////
                tracers[k].x = RT_source.x;
                tracers[k].y = RT_source.y;
                tracers[k].lifetime = randexp(1./DECAY_TIME);
                tracers[k].age = 0;
                tracers[k].alive = 1;
                /////////////
                i = NY*floor(tracers[k].x) + floor(tracers[k].y);
                Lag_hits[i] += 1;
            }
        }
  
        // Update tracers an field
        N_tracers_alive=0;
        for (i = 0; i < N_TRACERS; i++) {
            if (!tracers[i].alive) continue;

            tracers[i].age += DT;
            if (tracers[i].age >= tracers[i].lifetime) {
                tracers[i].alive = 0;
                continue;
            }

            tracers[i].x = boundaries(tracers[i].x+sqrt(2 * TRACER_DIFFUSION * DT) * randn(), LX);
            tracers[i].y = boundaries(tracers[i].y+sqrt(2 * TRACER_DIFFUSION * DT) * randn(), LY);
            ////////
            k = NY*floor(tracers[i].x) + floor(tracers[i].y);
	    //hits are integrated in time... check
            Lag_hits[k] += 1;
            ////////
            N_tracers_alive+=1;

/*        if(t%Nsave==0 && t>t0){
                fprintf(ftraj, "%g %.5f %.5f %.2f\n", time, tracers[i].x, tracers[i].y, tracers[i].age);
        }*/
        }
 //       fprintf(ftraj, "\n\n");
//    if(t%Nsave==0) fprintf(Nt, "%.2f %.2f\n", time, N_tracers_alive);
    }

/*    fclose(Nt);
    fclose(ftraj);
    fclose(fparticle);
    printf("Simulation complete. Data saved to 'tracers_traj.txt' and 'particle_traj.txt'\n");*/

    return;
}




/*
 * FILE *fparticle = fopen("particle_traj.txt", "w");
fprintf(fparticle, "%.5f %.5f\n", RT_source.x, RT_source.y);
fclose(fparticle);
*/
