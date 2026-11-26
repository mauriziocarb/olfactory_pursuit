#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <float.h>
#include <math.h>

#define NA 5
#define NMOVE 4
#define NP 9

// Uncomment to enable periodic boundary conditions
// #define periodic_BC 

enum {
    RIGHT = 0,
    LEFT  = 1,
    UP    = 2,
    DOWN  = 3,
    STAY  = 4
};

static const int action[NA][2] = {
    { 1,  0},   /* right */
    {-1,  0},   /* left  */
    { 0,  1},   /* up    */
    { 0, -1},   /* down  */
    { 0,  0}    /* stay  */
};

/* FIX: Safe modulo for negative numbers in C */
int pmod(int x, int N) {
    int r = x % N;
    return r < 0 ? r + N : r;
}

int periodic_dist(int x, int y, int N) {
    int d = x - y;
    int N2 = N / 2;
    if (d > N2)  d -= N;
    if (d < -N2) d += N;
    return d;
}

int forbidden_action(int x, int y, int a, int vel, int NX, int NY) {
    int x_next = x + vel * action[a][0];
    int y_next = y + vel * action[a][1];
    if (x_next < 0 || x_next >= NX || y_next < 0 || y_next >= NY)
        return 1;
    return 0;
}

int boundary_class(int x, int y, int NX, int NY) {
    int left  = (x == 0);
    int right = (x == NX - 1);
    int down  = (y == 0);
    int up    = (y == NY - 1);

    if (left  && down) return 0;
    if (down)          return 1;
    if (right && down) return 2;
    if (left)          return 3;
    if (right)         return 5;
    if (left  && up)   return 6;
    if (up)            return 7;
    if (right && up)   return 8;

    return 4;
}

void compute_transition_matrix(double ***P, double **p_inv, double alpha, double eps) {
    int i, j, k, jp;
    double sum;
    double **M = P[4]; // bulk transition matrix

	//NEVERSTOP
    for(i = 0; i < NA-1; i++){
        for(j = 0; j < NA-1; j++){
            if(i == j) M[i][j] = eps; //(1. - .75 * alpha) * eps;
            else       M[i][j] = (1-eps)/3.; //.25 * alpha * eps;
        }
    }

    j = NA-1;
    for(i = 0; i < NA; i++) M[i][j] = 0; //1. - eps;

    i = NA-1;
    for(j = 0; j < NA-1; j++) M[i][j] = 1/(NA-1.); //eps / (NA-1);

    for(k = 0; k < 9; k++){
        for(i = 0; i < NA; i++)
            for(j = 0; j < NA; j++)
                P[k][i][j] = M[i][j];

	//NEVERSTOP
        for(i = 0; i < NA-1; i++)
            p_inv[k][i] = 1/(NA-1.); //eps / (NA-1);

        p_inv[k][NA-1] = 0; //1. - eps;
    }

#ifndef periodic_BC
    for(k = 0; k < 3; k++){
        // no right
        j = 0; jp = 1;
        p_inv[2+3*k][jp] += p_inv[2+3*k][j];
        p_inv[2+3*k][j] = 0.;
        for(i = 0; i < NA; i++){
            P[2 + 3*k][i][jp] += P[2 + 3*k][i][j];
            P[2 + 3*k][i][j] = 0.;
        }

        // no left
        j = 1; jp = 0;
        p_inv[0+3*k][jp] += p_inv[0+3*k][j];
        p_inv[0+3*k][j] = 0.;
        for(i = 0; i < NA; i++){
            P[0 + 3*k][i][jp] += P[0 + 3*k][i][j];
            P[0 + 3*k][i][j] = 0.;
        }

        // no up
        j = 2; jp = 3;
        p_inv[6+k][jp] += p_inv[6+k][j];
        p_inv[6+k][j] = 0.;
        for(i = 0; i < NA; i++){
            P[6 + k][i][jp] += P[6 + k][i][j];
            P[6 + k][i][j] = 0.;
        }

        // no down
        j = 3; jp = 2;
        p_inv[k][jp] += p_inv[k][j];
        p_inv[k][j] = 0.;
        for(i = 0; i < NA; i++){
            P[k][i][jp] += P[k][i][j];
            P[k][i][j] = 0.;
        }
    }
#endif

    for(k = 0; k < 9; k++){
        for(i = 0; i < NA; i++){
            sum = 0.;
            for(j = 0; j < NA; j++) sum += P[k][i][j];
            assert(fabs(sum - 1.) < 1e-5);
        }
        for(i = 0; i < NA; i++){
            sum = 0.;
            for(j = 0; j < NA; j++) sum += P[k][j][i] * p_inv[k][j];
            assert(fabs(sum - p_inv[k][i]) < 1e-5);
        }
    }
}

int state_index_dense(int xa, int ya, int xs, int ys, int ao_s, int NX, int NY) {
    return ((((xa * NY + ya) * NX + xs) * NY + ys) * NA + ao_s);
}

#ifdef periodic_BC
int state_index_periodic(int dx, int dy, int a_old, int NX, int NY) {
    dx = pmod(dx, NX);
    dy = pmod(dy, NY);
    return NA * (dx * NY + dy) + a_old;
}
#endif

int main(int argc, char *argv[]) {
    int NX, NY, vel, Nepochs;
    double sight_sq = 2.01;
    double eps, alpha, gamma;

    int i, j, k, a, a_s, ao_s;
    int s, sp;
    int epoch, best_act;

    double action_value, max_val;
    double ***P, **p_inv;
    double *values, *values_new, *Qvalues;
    int *policy;
    
    int NS_train, NS_dense;

    double delta, max_delta = 0.;

    assert(argc == 8);

    sscanf(argv[1], "%d",  &NX);
    sscanf(argv[2], "%d",  &NY);
    sscanf(argv[3], "%d",  &vel);
    sscanf(argv[4], "%lf", &eps);
    sscanf(argv[5], "%lf", &alpha);
    sscanf(argv[6], "%lf", &gamma);
    sscanf(argv[7], "%d",  &Nepochs);

    NS_dense = NX * NY * NX * NY * NA;

#ifdef periodic_BC
    NS_train = NX * NY * NA;
#else
    NS_train = NS_dense;
#endif

    printf("NX=%d NY=%d vel=%d eps=%g alpha=%g gamma=%g epochs=%d\n",
           NX, NY, vel, eps, alpha, gamma, Nepochs);

    values     = calloc(NS_train, sizeof(double));
    values_new = calloc(NS_train, sizeof(double)); /* FIX: Added for synchronous Bellman update */
    Qvalues    = calloc((size_t)NS_train * NA, sizeof(double));
    policy     = malloc(NS_train * sizeof(int));

    P = malloc(NP * sizeof(double **));
    for (i = 0; i < NP; i++) {
        P[i] = malloc(NA * sizeof(double *));
        for (j = 0; j < NA; j++) P[i][j] = malloc(NA * sizeof(double));
    }

    p_inv = (double **) malloc(NP * sizeof(double *));
    for (k = 0; k < NP; k++) p_inv[k] = (double *) malloc(NA * sizeof(double));

    compute_transition_matrix(P, p_inv, alpha, eps);

    /* ================= PRECOMPUTE LOOKUP TABLES ================= */
#ifndef periodic_BC
    int **k_map = malloc(NX * sizeof(int*));
    int ***forbidden_map = malloc(NX * sizeof(int**));
    int ***next_xap = malloc(NX * sizeof(int**));
    int ***next_yap = malloc(NX * sizeof(int**));
    for (int x = 0; x < NX; x++) {
        k_map[x] = malloc(NY * sizeof(int));
        forbidden_map[x] = malloc(NY * sizeof(int*));
        next_xap[x] = malloc(NY * sizeof(int*));
        next_yap[x] = malloc(NY * sizeof(int*));
        for (int y = 0; y < NY; y++) {
            k_map[x][y] = boundary_class(x, y, NX, NY);
            forbidden_map[x][y] = malloc(NA * sizeof(int));
            next_xap[x][y] = malloc(NA * sizeof(int));
            next_yap[x][y] = malloc(NA * sizeof(int));
            for (a = 0; a < NA; a++) {
                forbidden_map[x][y][a] = forbidden_action(x, y, a, vel, NX, NY);
                next_xap[x][y][a] = x + vel * action[a][0];
                next_yap[x][y][a] = y + vel * action[a][1];
            }
        }
    }
#endif

    /* ================= VALUE ITERATION ================= */
    for (epoch = 0; epoch < Nepochs; epoch++) {
        max_delta = 0.;

//check Qmatrix codice vecchio nuovo

#ifdef periodic_BC
        int dx, dy;
        for (dx = 0; dx < NX; dx++) {
            for (dy = 0; dy < NY; dy++) {
                for (ao_s = 0; ao_s < NA; ao_s++) {
                    s = state_index_periodic(dx, dy, ao_s, NX, NY);
                    max_val = -DBL_MAX;
                    best_act = STAY;

                    /* FIX: dx, dy are already relative. Origin (0,0) is when they coincide. */
                    int px = periodic_dist(dx, 0, NX);
                    int py = periodic_dist(dy, 0, NY);
                    if (px * px + py * py <= sight_sq) {
                        values_new[s] = 0.0;
                        for (a = 0; a < NA; a++) Qvalues[NA * s + a] = 0.0;
                        policy[s] = STAY;
                        continue;
                    }

                    for (a = 0; a < NA; a++) {
                        action_value = 0.0;
                        for (a_s = 0; a_s < NA; a_s++) {
                            /* FIX: Incorporate both agent and source actions into the relative transition */
                            int dxp = pmod(dx + vel * action[a][0] - action[a_s][0], NX);
                            int dyp = pmod(dy + vel * action[a][1] - action[a_s][1], NY);

                            int pxp = periodic_dist(dxp, 0, NX);
                            int pyp = periodic_dist(dyp, 0, NY);
                            
                            double r = (pxp * pxp + pyp * pyp <= sight_sq) ? 1.0 : 0.0;
                            sp = state_index_periodic(dxp, dyp, a_s, NX, NY);
                            
                            /* FIX: Synchronous update utilizing values (V_t) instead of in-place modified values */
                            action_value += P[4][ao_s][a_s] * (r + gamma * values[sp]);
                        }

                        Qvalues[NA * s + a] = action_value;
                        if (action_value > max_val) {
                            max_val = action_value;
                            best_act = a;
                        }
                    }
                    values_new[s] = max_val;
                    policy[s] = best_act;
                }
            }
        }
#else
        int xa, ya, xs, ys;
        for (xa = 0; xa < NX; xa++) {
            for (ya = 0; ya < NY; ya++) {
                for (xs = 0; xs < NX; xs++) {
                    for (ys = 0; ys < NY; ys++) {
                        k = k_map[xs][ys];

                        for (ao_s = 0; ao_s < NA; ao_s++) {
                            s = state_index_dense(xa, ya, xs, ys, ao_s, NX, NY);
                            max_val = -DBL_MAX;
                            best_act = STAY;

                            /* FIX: Match terminal state condition properly against sight_sq */
                            int dist_sq = (xa - xs) * (xa - xs) + (ya - ys) * (ya - ys);
                            if (dist_sq <= sight_sq) {
                                values_new[s] = 0.0;
                                for (a = 0; a < NA; a++) Qvalues[NA * s + a] = 0.0;
                                policy[s] = STAY;
                                continue;
                            }

                            for (a = 0; a < NA; a++) {
                                if (forbidden_map[xa][ya][a]) {
                                    Qvalues[NA * s + a] = -DBL_MAX;
                                    continue;
                                }

                                action_value = 0.0;
                                int xap = next_xap[xa][ya][a];
                                int yap = next_yap[xa][ya][a];

                                for (a_s = 0; a_s < NA; a_s++) {
                                    int xsp = xs + action[a_s][0];
                                    int ysp = ys + action[a_s][1];

                                    if (xsp < 0 || xsp >= NX || ysp < 0 || ysp >= NY)
                                        continue;

                                    int dxp = xap - xsp;
                                    int dyp = yap - ysp;

                                    sp = state_index_dense(xap, yap, xsp, ysp, a_s, NX, NY);
                                    double r = (dxp * dxp + dyp * dyp <= sight_sq) ? 1.0 : 0.0;

                                    /* FIX: Synchronous update */
                                    action_value += P[k][ao_s][a_s] * (r + gamma * values[sp]);
                                }

                                Qvalues[NA * s + a] = action_value;
                                if (action_value > max_val) {
                                    max_val = action_value;
                                    best_act = a;
                                }
                            }
                            values_new[s] = max_val;
                            policy[s] = best_act;
                        }
                    }
                }
            }
        }
#endif
        /* FIX: Apply synchronous updates to values and calculate proper Bellman residual */
        for (s = 0; s < NS_train; s++) {
            delta = fabs(values_new[s] - values[s]);
            if (delta > max_delta) max_delta = delta;
            values[s] = values_new[s];
        }

        printf("epoch %d - Bellman residual: %e\n", epoch, max_delta);
    }

    char fname[192];
#ifdef periodic_BC
    sprintf(fname, "output/Qvalues_periodic_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, vel, eps, alpha, gamma);
#else
    sprintf(fname, "output/Qvalues_reflective_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, vel, eps, alpha, gamma);
#endif
    FILE *f = fopen(fname, "wb");
    assert(f != NULL);
    fwrite(Qvalues, sizeof(double), (size_t)NS_train * NA, f);
    fclose(f);

    /* Cleanup */
    for (i = 0; i < NP; i++) {
        for (j = 0; j < NA; j++) free(P[i][j]);
        free(P[i]);
    }
    free(P); 
    for (k = 0; k < NP; k++) free(p_inv[k]);
    free(p_inv);

#ifndef periodic_BC
    for (int x = 0; x < NX; x++) {
        for (int y = 0; y < NY; y++) {
            free(forbidden_map[x][y]); free(next_xap[x][y]); free(next_yap[x][y]);
        }
        free(k_map[x]); free(forbidden_map[x]); free(next_xap[x]); free(next_yap[x]);
    }
    free(k_map); free(forbidden_map); free(next_xap); free(next_yap);
#endif

    free(values); free(values_new); free(Qvalues); free(policy);
    return 0;
}

