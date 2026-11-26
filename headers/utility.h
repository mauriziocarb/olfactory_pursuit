/* --------------------------- Poisson routines --------------------------- */

//Extract random number from Poisson distribution
int rndPoisson(double mean){
  double X,Y;
  int k;
  if(mean<=1.e-15)return 0;
  X=exp(-mean);
  
  if(Nhits>2){
    Y=1.0;
    k=0;
    while(Y>X){
      k++;
      Y=Y*drand48();
    }
    return k-1;
  }
  else{
    k=0;
    if(drand48()>X)k=1;
    return k;    
  }
}

// Poisson distribution 
double Poisson(double mean, int k){
  if(Nhits>2)
    return (k==0) ? exp(-mean) : Poisson(mean,k-1)*mean/k;
  else
    return (k==0) ? exp(-mean) : 1.- exp(-mean);
}

/* ------------------------------------------------------------------------- */

/* ------------- Distance and belief moments routines ---------------------- */

int manhattan(int ix1,int iy1,int ix2,int iy2){

  int dist_x=abs(ix1-ix2), dist_y=abs(iy1-iy2);
    
#ifdef periodic_BC
    dist_x = min(dist_x,NX-dist_x);
    dist_y = min(dist_y,NY-dist_y);
#endif

  return dist_x+dist_y;
}

void compute_iMD(){
	int iag;
	for(iag=0;iag<Nagents;iag++)
        	agent[iag].MD0 = manhattan(agent[iag].rA.x,agent[iag].rA.y,source.rS.x,source.rS.y);
}

double dist(double x1,double y1,double x2,double y2){
  double dx,dy;
  dx=(x1-x2)*DX;
  dy=(y1-y2)*DX;
  return sqrt(dx*dx+dy*dy);
}  


void belief_moments(double* p, double* S, double* moments){

	int i,j,k,n,s,u,dist_x,dist_y,relpos,iag=0;
	double *p_x, *p_u;
	
        p_x = (double *) calloc(NS, sizeof(double));
        p_u = (double *) calloc(Nactions+1, sizeof(double));

	for(n=0;n<6;n++)
        	S[n] = 0.;
	
	for(n=0;n<4;n++)
        	moments[n] = 0.;

	for(i=0;i<NX;i++){
		for(j=0;j<NY;j++){
			for(s=0;s<Nactions+1;s++){
			    k = (Nactions+1)*(NY*i+j) + s;
			    /////////
			    p_x[NY*i+j] += p[k];
			    p_u[s] += p[k];
			    /////////
			    if(p[k]>0.)
				S[0] -= p[k]*log(p[k]);
			    for(n=0;n<2;n++){
				moments[2*n]  +=p[k]*pow(i,n+1);
				moments[2*n+1]+=p[k]*pow(j,n+1);
			    }
			}
		}
	}

	for(i=0;i<NX;i++){
		for(j=0;j<NY;j++){
			k = NY*i+j;
			if(p_x[k]>0.) S[1] -= p_x[k]*log(p_x[k]);
		}
	}

	for(s=0;s<Nactions+1;s++){
		if(p_u[s]>0) S[2] -= p_u[s]*log(p_u[s]);
	}

	S[0]/=log(2.);
	S[1]/=log(2.);
	S[2]/=log(2.);

	////belief
	k = NY*source.rS.x + source.rS.y;
	S[3] = p_x[k];
	S[4] = p_u[source.actionS];
	k = (Nactions+1)*k + source.actionS;
	S[5] = p[k];	

	free(p_x);
	free(p_u);

}





/* ------------------------------------------------------------------------- */

/* ---------------------- Routines to store data --------------------------- */

void Store_agent_info(vectint& agent_info, const int t, const int iag, const int nh, const int iep){
  agent_info.push_back(iep);
  agent_info.push_back(t);
  agent_info.push_back(iag);
  agent_info.push_back(agent[iag].rA.x);
  agent_info.push_back(agent[iag].rA.y);
  agent_info.push_back(nh);
  agent_info.push_back(manhattan(agent[iag].rA.x,agent[iag].rA.y,source.rS.x,source.rS.y));
}

void Store_source_info(vectint& source_info, const int t, const int iep){
  source_info.push_back(iep);
  source_info.push_back(t);
  source_info.push_back(source.rS.x);
  source_info.push_back(source.rS.y);
  source_info.push_back(source.actionS);
}

void Store_belief_info(vect& belief_info, double* m, const double *S, const int t, const int iep, const double *Qval){
	int i;
  belief_info.push_back((double) iep);
  belief_info.push_back((double) t);
  //mean X Y
  belief_info.push_back(m[0]);
  belief_info.push_back(m[1]);
  //second moment X Y
  belief_info.push_back(m[2]);
  belief_info.push_back(m[3]);
  //entropy
  belief_info.push_back(S[0]);
  belief_info.push_back(S[1]);
  belief_info.push_back(S[2]);
  //belief
  belief_info.push_back(S[3]);
  belief_info.push_back(S[4]);
  belief_info.push_back(S[5]);
  //values
  for(i=0; i<Nactions*2; i++) belief_info.push_back(Qval[i]);
}

/* ------------------------------------------------------------------------- */

/* ------------------------ Routines for output ---------------------------- */

static inline string int_to_string(const int a){
  ostringstream str;
  str << a;
  return str.str();
}

static inline string double_to_string(const double a, const int precision){
  ostringstream str;
  str << fixed << setprecision(precision) << a;
  return str.str();
}

string get_name_params_general(const int n, const int iep){
    string a;
    
    if(dns_data)
        a = "dnsData_cThr" + int_to_string(c_thr);
    else
        a = "rate" + double_to_string(source.para.Rate,2) + "_lambda" + double_to_string(source.para.Lambda,2) + "_wind" + double_to_string(source.para.Wind,2);
    
    a += "_eps" + double_to_string(source.para.eps,2) + "_alpha" + double_to_string(source.para.alpha,2) + "_agV" + int_to_string(agent[0].vel) + "_iep" + int_to_string(iep) + "_n" + int_to_string(n);
    
    return a;
}

string get_name_params_specific(const int Nepis, const int n){
    string a;
    
    if(dns_data)
        a = "dnsData_cThr" + int_to_string(c_thr);
    else
        a = "rate" + double_to_string(source.para.Rate,2) + "_lambda" + double_to_string(source.para.Lambda,2) + "_wind" + double_to_string(source.para.Wind,2);
    
    a += "_eps" + double_to_string(source.para.eps,2)  + "_alpha" + double_to_string(source.para.alpha,2) + "_agV" + int_to_string(agent[0].vel) + "_Nag" + int_to_string(Nagents) + "_NEpis" + int_to_string(Nepis) + "_weights";

    for(int iag=0;iag<Nagents;iag++)
        a += double_to_string(agent[iag].weight,2) + "_";
        
    if(Nhits==2)
        a += "binary_"; 
    
    if(given_rS.x>0.)
        a += "source" + int_to_string(given_rS.x) + "," + int_to_string(given_rS.y) + "_";     
        
    if(given_rA.x>0.)
        a += "agent" + int_to_string(given_rA.x) + "," + int_to_string(given_rA.y) + "_";  
        
    a += "n" + int_to_string(n); 
    
    return a;
}

string get_name_params_specific_epis(const int Nepis, const int n, const int iep){
    string a;
    
    
    if(dns_data)
        a = "dnsData_cThr" + int_to_string(c_thr);
    else
        a = "rate" + double_to_string(source.para.Rate,2) + "_lambda" + double_to_string(source.para.Lambda,2) + "_wind" + double_to_string(source.para.Wind,2);
    
    a += "_eps" + double_to_string(source.para.eps,2) + "_alpha" + double_to_string(source.para.alpha,2) + "_agV" + int_to_string(agent[0].vel) + "_Nag" + int_to_string(Nagents) + "_NEpis" + int_to_string(Nepis) + "_Episode" + int_to_string(iep) + "_weights";
    
    for(int iag=0;iag<Nagents;iag++)
        a += double_to_string(agent[iag].weight,2) + "_";
    
    if(Nhits==2)
        a += "binary_";
        
    if(given_rS.x>0.)
        a += "source" + int_to_string(given_rS.x) + "," + int_to_string(given_rS.y) + "_";     
        
    if(given_rA.x>0.)
        a += "agent" + int_to_string(given_rA.x) + "," + int_to_string(given_rA.y) + "_";  
               
    a += "n" + int_to_string(n); 
    return a;
}

string get_name_params_specific_time(const int Nepis, const int n, const int iep, const int t){
    string a;
    
    if(dns_data)
        a = "dnsData_cThr" + int_to_string(c_thr);
    else
        a = "rate" + double_to_string(source.para.Rate,2) + "_lambda" + double_to_string(source.para.Lambda,2) + "_wind" + double_to_string(source.para.Wind,2);
    
    a += "_eps" + double_to_string(source.para.eps,2) + "_alpha" + double_to_string(source.para.alpha,2) + "_agV" + int_to_string(agent[0].vel) + "_Nag" + int_to_string(Nagents) + "_NEpis" + int_to_string(Nepis) + "_Episode" + int_to_string(iep) + "_t" + int_to_string(t) + "_weights";
    
    for(int iag=0;iag<Nagents;iag++)
        a += double_to_string(agent[iag].weight,2) + "_";
    
    if(Nhits==2)
        a += "binary_";
               
    if(given_rS.x>0.)
        a += "source" + int_to_string(given_rS.x) + "," + int_to_string(given_rS.y) + "_";     
        
    if(given_rA.x>0.)
        a += "agent" + int_to_string(given_rA.x) + "," + int_to_string(given_rA.y) + "_";  
          
    a += "n" + int_to_string(n);

    return a;
}

/* ------------------------------------------------------------------------- */


void print_time(const clock_t start_time, const clock_t end_time)
{
  double length = (double)(end_time - start_time)/CLOCKS_PER_SEC;
  
  printf("Total running time = ");
  
  int Nhours = floor(length)/3600;
  
  if(Nhours > 0)
    {
      int Nmin = floor(length - 3600*Nhours)/60;
      printf("%dh%dm%ds\n",Nhours,Nmin,(int)(length - 3600*Nhours - 60*Nmin));
    }
  else
    {
      int Nmin = floor(length)/60;
      if(Nmin > 0)
	printf("%dm%ds\n",Nmin,(int)(length - 60*Nmin));
      else
        {
	  if(length >= 1)
	    printf("%1.2lfs\n",length);
	  else
	    printf("%1.2es\n",length);
        }
    }
}



void compute_transition_matrix(double ***P, double **p_inv,
                               double alpha, double eps)
{
    int i, j, k, jp;
    double sum;

    double **M = P[4]; // bulk transition matrix

    // i = old state
    // j = new state

    for(i = 0; i < Nactions; i++){
        for(j = 0; j < Nactions; j++){

            if(i == j)
                M[i][j] = (1. - .75 * alpha) * eps;  //eps
            else
                M[i][j] =.25 * alpha * eps;   //(1-eps)/3.; 
        }
    }

    // Transition to the "stay/source" state
    j = Nactions;

    for(i = 0; i < Nactions + 1; i++)
        M[i][j] = 1. - eps;  //0

    // From the "stay/source" state to one of the four directions
    i = Nactions;
    for(j = 0; j < Nactions; j++)
        M[i][j] = eps / Nactions;   //1./Nactions; //


    // Copy bulk matrix to the 9 spatial boundary configurations
    for(k = 0; k < 9; k++){

        for(i = 0; i < Nactions + 1; i++)
            for(j = 0; j < Nactions + 1; j++)
                P[k][i][j] = M[i][j];

        for(i = 0; i < Nactions; i++)
            p_inv[k][i] = eps / Nactions;   //1./Nactions; //

        p_inv[k][Nactions] = 1. - eps; //0

    }


#ifndef periodic_BC
    for(k = 0; k < 3; k++){

        // no right
        j = 0;
        jp = 1;

        p_inv[2+3*k][jp] += p_inv[2+3*k][j];
        p_inv[2+3*k][j] = 0.;

        for(i = 0; i < Nactions + 1; i++){
            P[2 + 3*k][i][jp] += P[2 + 3*k][i][j];
            P[2 + 3*k][i][j] = 0.;
        }


        // no left
        j = 1;
        jp = 0;

        p_inv[0+3*k][jp] += p_inv[0+3*k][j];
        p_inv[0+3*k][j] = 0.;

       for(i = 0; i < Nactions + 1; i++){
            P[0 + 3*k][i][jp] += P[0 + 3*k][i][j];
            P[0 + 3*k][i][j] = 0.;
        }


        // no up
        j = 2;
        jp = 3;

        p_inv[6+k][jp] += p_inv[6+k][j];
        p_inv[6+k][j] = 0.;

        for(i = 0; i < Nactions + 1; i++){
            P[6 + k][i][jp] += P[6 + k][i][j];
            P[6 + k][i][j] = 0.;
        }


        // no down
        j = 3;
        jp = 2;

        p_inv[k][jp] += p_inv[k][j];
        p_inv[k][j] = 0.;

        for(i = 0; i < Nactions + 1; i++){
            P[k][i][jp] += P[k][i][j];
            P[k][i][j] = 0.;
        }

    }

#endif

        for(i = 0; i < Nactions + 1; i++){
        for(j = 0; j < Nactions + 1; j++)
	       	printf("%f ", P[3][i][j]);
	printf("\n");
	}

    // Check that every row of every transition matrix sums to 1
    for(k = 0; k < 9; k++){

        for(i = 0; i < Nactions + 1; i++){

            sum = 0.;
            for(j = 0; j < Nactions + 1; j++)
                sum += P[k][i][j];

            assert(fabs(sum - 1.) < 1e-5);
        }

        // Check that p_inv is stationary:
        //
        // p_inv[j] P[j][i] = p_inv[i]
        //
        for(i = 0; i < Nactions + 1; i++){

            sum = 0.;
            for(j = 0; j < Nactions + 1; j++)
                sum += P[k][j][i] * p_inv[k][j];

            assert(fabs(sum - p_inv[k][i]) < 1e-5);
        }
    }
}
/*
  step=(vec2d *) malloc((Nactions+1)*sizeof(vec2d));
  step[0].x= DX;step[0].y=0; //right
  step[1].x= -DX;step[1].y=0; //left
  step[2].x= 0;step[2].y= DX; //up
  step[3].x= 0;step[3].y= -DX; //down
  step[4].x= 0;step[4].y=0; //stay (only for the source)
 */

void marginalize_u(double *p){
  int i,j,k,u,Itm,Jtm;
  double b;

  for(i=0;i<NX;i++){
    for(j=0;j<NY;j++){
      k = i*NY+j;
      Itm = (i == 0) ? 0 : (i == NX-1) ? 2 : 1;
      Jtm = (j == 0) ? 0 : (j == NY-1) ? 2 : 1;
      b = 0.;
      for(u=0;u<Nactions+1;u++) b += p[(Nactions+1)*k+u];
      for(u=0;u<Nactions+1;u++) p[(Nactions+1)*k+u] = b*p_inv[3*Jtm+Itm][u];
    }
  }
}

int pmod(int x, int N) {
    return (x+N)%N;
}

long state_index_dense(int xa, int ya, int xs, int ys, int ao_s) {
    return ((((xa * NY + ya) * NX + xs) * NY + ys) * (Nactions+1) + ao_s);
}

int state_index_periodic(int dx, int dy, int a_old) {
    dx = pmod(dx, NX);
    dy = pmod(dy, NY);
    return (Nactions+1) * (dx * NY + dy) + a_old;
}
