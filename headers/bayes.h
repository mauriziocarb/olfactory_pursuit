#ifndef max
#define max(a,b) \
   ({ __typeof__ (a) _a = (a); \
       __typeof__ (b) _b = (b); \
     _a > _b ? _a : _b; })
#endif

#ifndef min
#define min(a,b) \
   ({ __typeof__ (a) _a = (a); \
       __typeof__ (b) _b = (b); \
     _a < _b ? _a : _b; })
#endif

// Renormalize belief with hole in ix,iy
double renormalize_belief(double *p, int ix, int iy, int actionA, int vel) {
    int i, j, ii, jj, k, u, ax, ay;
    double norm, pfound;
    double *a;

    ax = (vel - 1) * step[actionA].x;
    ay = (vel - 1) * step[actionA].y;
    // condition used when found criterion = Euclidean distance^2 < 2.1
    pfound = 0.;
    
    for (ii = -ag_sz - max(ax, 0); ii < 1 + ag_sz - min(ax, 0); ii++) {
        for (jj = -ag_sz - max(ay, 0); jj < 1 + ag_sz - min(ay, 0); jj++) {
            for (u = 0; u < Nactions + 1; u++) {
#ifdef periodic_BC
                k = (Nactions + 1) * (((ix + ii + NX) % NX) * NY + (iy + jj + NY) % NY) + u; // state = x and u
#else
                i = ix + ii;
                j = iy + jj;
                if (i < 0 || i >= NX || j < 0 || j >= NY) continue; 
                k = (Nactions + 1) * (i * NY + j) + u;
#endif
                pfound += p[k];
                p[k] = 0.;
            }
        }
    }

    if (pfound >= 1.) {
        printf("warning, agent nullified the entire belief %e\n", pfound);
        // exit(17);
    } else {
        norm = 1.0 / (1.0 - pfound);
        for (a = p; a < p + NS * (Nactions + 1); ++a) *a *= norm;
    }

    return pfound;
}

void propagate_belief(double *p, double *pp) {
    int i, j, ii, jj, newpos, oldpos, s, u, ubc;
    int Itm, Jtm;
    double *a, **TM, sum;

#ifdef b_xonly
    marginalize_u(p); // b(x) p_inv(u) see Setion 2 of the paper or Supplementary Material.
#endif

    for (a = pp; a < pp + (Nactions + 1) * NS; ++a) *a = 0.;

    for (i = 0; i < NX; i++) {
        for (j = 0; j < NY; j++) {
            for (ubc = 0; ubc < Nactions + 1; ubc++) {  // ii, jj, u: target's old state
	    
	        u = ubc;
#ifdef periodic_BC
	        ii = (i - step[u].x + NX) % NX;
            jj = (j - step[u].y + NY) % NY;
#else
	        ii = i - step[u].x;
            jj = j - step[u].y;
		    if(ii<0 || jj<0 || ii>=NX || jj>=NY) continue;
#endif
                // Motion boundary class mapping consistent with MDP
                Itm = (i == 0) ? 0 : (i == NX - 1) ? 2 : 1;
                Jtm = (j == 0) ? 0 : (j == NY - 1) ? 2 : 1;
                TM = transition_matrix[Itm + 3 * Jtm];

                newpos = i * NY + j;
                oldpos = ii * NY + jj;
                for (s = 0; s < Nactions + 1; s++) {
                    pp[(Nactions + 1) * newpos + s] += TM[u][s] * p[(Nactions + 1) * oldpos + u];
                }
            }
        }
    }

#ifdef b_xonly
    marginalize_u(pp);
#endif

}

double BayesUpdate_measure(int ax, int ay, double *p, double **lk, int nh, double *entropy, double *dist) {
    double norm, appo, pp_val;
    int i, j, s, newpos, dist_x, dist_y;
    double *p_copy;

    p_copy = (double *) calloc(NS * (Nactions + 1), sizeof(double));
    norm = 0.;

#ifdef b_xonly
    marginalize_u(p);
#endif

    // b'(x,s) = L(h|x,x_a') b(x,s)
    for (i = 0; i < NX; i++) {
        dist_x = ax - i;
#ifdef periodic_BC
        if (dist_x > NX / 2) dist_x -= NX;
        else if (dist_x < -NX / 2) dist_x += NX;
#endif
        for (j = 0; j < NY; j++) {
            dist_y = ay - j;
#ifdef periodic_BC
            if (dist_y > NY / 2) dist_y -= NY;
            else if (dist_y < -NY / 2) dist_y += NY;
#endif
            newpos = i * NY + j;
            for (s = 0; s < Nactions + 1; s++) {
                appo = lk[nh][(NX + dist_x) * NTY + (NY + dist_y)] * p[(Nactions + 1) * newpos + s];
                p_copy[(Nactions + 1) * newpos + s] = appo;
                norm += appo;
            }
        }
    }

#ifdef b_xonly
    marginalize_u(p_copy);
#endif

    // Normalize belief and compute its entropy (for infotaxis) and Manhattan distance (for greedy policy)
    appo = 1. / norm;
    *entropy = 0.0;
    for (i = 0; i < NX; i++) {
        for (j = 0; j < NY; j++) {
            newpos = i * NY + j;
            for (s = 0; s < Nactions + 1; s++) {
                p[(Nactions + 1) * newpos + s] = p_copy[(Nactions + 1) * newpos + s] * appo;
                pp_val = p[(Nactions + 1) * newpos + s];
                // Entropy of the joint belief
                if (pp_val > 0) *entropy -= pp_val * log(pp_val);
            }
        }
    }
    *entropy /= log(2);

    free(p_copy);

    return norm;
}
