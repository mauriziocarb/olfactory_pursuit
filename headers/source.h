#define RT_dt 0.01
#define V0 1.         //WARNING

//Initialize source position reading it from input file
void place_source(){
    source.x=NX/2;
    source.y=NY/2;
    source.theta = drand48()*2*M_PI;
}

double boundaries(double x, int iL) {
    double L = (double) iL;
    if(x>=L-.5) x-=L;
    else if(x<-.5) x+=L;
    return x;
}

//Mean hit rate given by stochastic model of the environment
double MeanHitRate(model_type M,int sx,int sy,int ax,int ay){
  double ss;
  double fac,dx,dy,d,dt=1.0;

  ss=M.Wind/(2*M.Diff);
  //fac=1./log(M.Lambda/M.Radius);   //for rate
  fac=1./(2*M_PI*M.Diff);  //for concentration
 
  dx=abs(ax-sx)*DX;
  dy=abs(ay-sy)*DX;
#ifdef periodic_BC
  dx = min(dx,NX-dx);
  dy = min(dy,NY-dy);
#endif
  d=sqrt(dx*dx+dy*dy);

  if(d>0)
    return dt*M.Rate*fac*gsl_sf_bessel_K0(d/M.Lambda); //*exp(-ss*dx); //Wind in negative x direction
  else{
	return 1e8;
    //fprintf(stderr, "Hit rate not defined on the source!\n");
    //exit(1);
  }
  
  return 0;
}

//Gaussian
double randn() {
    double U = ((double) rand() + 1.0) / ((double) RAND_MAX + 2.0);
    double V = rand() / (double)RAND_MAX;
    return sqrt(-2.0 * log(U)) * cos(2 * M_PI * V);
}

// Exponential random variable
double randexp(double lambda) {
    double u = drand48();
    return -log(1.0 - u) / lambda;
}

// Poisson distributed number of emitted tracers per time step
int randpoisson(double lambda) {
    int k = 0;
    double L = exp(-lambda);
    double p = 1.0;
    do {
        k++;
        p *= drand48();
    } while (p > L);
    return k - 1;
}

int move_continuous_source(double TOTAL_TIME, bool check_alive) {

    double LAM = source.para.Lambda;
    double TRACER_DIFFUSION = source.para.Diff;
    double DECAY_TIME = pow(LAM,2)/TRACER_DIFFUSION;
    double EMISSION_RATE = source.para.Rate;
    double TUMBLE_TIME = source.para.Taup;
    double D_R = source.para.Dr;

    int i,j,k,t,iag=0;
    int src_found,found;
    double dx,dy;
    int num_emit,N_tracers_alive;
    int steps = (int)(TOTAL_TIME / RT_dt);
    bool stop;

    //printf("Wrong model coeff: %.3f\n", V0/sqrt(TRACER_DIFFUSION/DECAY_TIME));
    //2,5,10,25
    
    int x0 = round(source.x);
    int y0 = round(source.y);

    src_found = 0;
    stop=false;
    t=0;
    //for (t = 0; t < steps; t++) {
    while(!stop){
    
        // Tumble or rotate diffusively
        if (drand48() < RT_dt/TUMBLE_TIME) {
            source.theta += 2*drand48()*M_PI;
        } else {
            source.theta += sqrt(2 * D_R * RT_dt) * randn();
        }

        // Move particle
        source.vx = V0 * cos(source.theta);
        source.vy = V0 * sin(source.theta);
        source.x += source.vx * RT_dt;
        source.y += source.vy * RT_dt;
        source.x  = boundaries(source.x, NX);
        source.y  = boundaries(source.y, NY);

//check found
	dx = fabs(agent[iag].rA.x-source.x); dx = min(dx,NX-dx);
	dy = fabs(agent[iag].rA.y-source.y); dy = min(dy,NY-dy);
	if(dx*dx+dy*dy<=2) src_found=1;

        // Emit new tracers
        num_emit = randpoisson(EMISSION_RATE * RT_dt); //check
        for (j = 0; j < num_emit; j++) {
            // Find a free (dead) slot
            found = 0;
            for (i = 0; i < N_TRACERS; i++) {
                if (!tracers[i].alive) {
                    tracers[i].x = source.x;
                    tracers[i].y = source.y;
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
                tracers[k].x = source.x;
                tracers[k].y = source.y;
                tracers[k].lifetime = randexp(1./DECAY_TIME);
                tracers[k].age = 0;
                tracers[k].alive = 1;
            }
        }
  
        // Update tracers an field
        N_tracers_alive=0;
        for (i = 0; i < N_TRACERS; i++) {
            if (!tracers[i].alive) continue;

            tracers[i].age += RT_dt;
            if (tracers[i].age >= tracers[i].lifetime) {
                tracers[i].alive = 0;
                continue;
            }

            tracers[i].x = boundaries(tracers[i].x+sqrt(2 * TRACER_DIFFUSION * RT_dt) * randn(), NX);
            tracers[i].y = boundaries(tracers[i].y+sqrt(2 * TRACER_DIFFUSION * RT_dt) * randn(), NY);
            N_tracers_alive+=1;

        }

	t++;
	stop = (t>=steps);
	if(check_alive) stop = (stop && (N_tracers_alive>1));

    }

    if(check_alive){
            printf("tracers alive %d\n", N_tracers_alive);
	    src_found = 0;
    }

    //source_act = 3*(((int) round(source.x)-x0+NX/2)%NX-NX/2+1) + ((int) round(source.y)-y0+NY/2)%NY-NY/2+1;
    //printf("source move %d\n", source_act);

    return src_found;
}


