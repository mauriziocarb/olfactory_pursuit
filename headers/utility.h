void read_transition_matrix(double *prob, double **M){
   FILE *fpara;
   char fname[128];

   sprintf(fname, "../cont_RT/Tau%.3f-Dr%.3f.sym", source.para.Taup, source.para.Dr);
  ///// //sprintf(fname, "../cont_RT/Tau0-Dr0.sym", tau, source.para.Dr); // test for infotaxis
   fpara=fopen(fname,"r");

   for (int i = 0; i < Nactions_src; i++){
	   fscanf(fpara, "%lf", &prob[i]);
   }

   for (int i = 0; i < Nactions_src; i++) {
      for (int j = 0; j < Nactions_src; j++) {
          fscanf(fpara, "%lf", &M[i][j]);
//	printf("%lf", M[i][j]);
	
      }
  }
  fclose(fpara);

  for(int i=0;i<Nactions_src;i++){
	  double sum = 0.;
	  for(int j=0;j<Nactions_src;j++)
		  sum+=M[i][j];
	  assert(fabs(sum-1.)<1e-5);
  }

}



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
        	agent[iag].MD0 = manhattan(agent[iag].rA.x,agent[iag].rA.y,round(source.x),round(source.y));
	//printf("initial Manhattan %d\n", agent[0].MD0);
}

double dist(double x1,double y1,double x2,double y2){
  double dx,dy;
  dx=(x1-x2)*DX;
  dy=(y1-y2)*DX;
  return sqrt(dx*dx+dy*dy);
}  

void belief_moments(double* p, double* S, double* moments, double *value, int a){

	int i,j,k,n,s,u,dist_x,dist_y,relpos,iag=0;

	*S=0.;
	for(n=0;n<4;n++)
        	moments[n] = 0.;

	for(i=0;i<NX;i++){
		for(j=0;j<NY;j++){
			for(s=0;s<Nactions_src;s++){
			    k = Nactions_src*(NY*i+j) + s;
			    if(p[k]>0.)
				*S -= p[k]*log(p[k]);
			    for(n=0;n<2;n++){
				moments[2*n]  +=p[k]*pow(i,n+1);
				moments[2*n+1]+=p[k]*pow(j,n+1);
			    }
			}
		}
	}

	*S/=log(2.);

    *value = 0.;
#ifdef MDP
    for(i=0;i<NX;i++){
       for(j=0;j<NY;j++){
	  dist_x = agent[iag].rA.x - i;
	  dist_y = agent[iag].rA.y - j;
#ifdef periodic_BC
	  relpos = ((dist_x+NX)%NX)*NY + (dist_y+NY)%NY;
#else
//reflective or stand: Q defined on 0....2*NX-1
	  relpos = (dist_x+NX)*NY + dist_y+NY;
#endif
          for(u=0;u<Nactions_src;u++){
  	      s = Nactions_src*relpos + u;
              *value += Qvalues[Nactions_agt*s+a]*belief[Nactions_src*(i*NY+j)+u];
	      }
          }
      }
#endif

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
  agent_info.push_back(manhattan(agent[iag].rA.x,agent[iag].rA.y,round(source.x),round(source.y)));
}

void Store_source_info(vect& source_info, const int t, const int iep){
  source_info.push_back(1.*iep);
  source_info.push_back(1.*t);
  source_info.push_back(1.*source.x);
  source_info.push_back(1.*source.y);
}

void Store_belief_info(vect& belief_info, double* m, const double S, const int t, const int iep, const double Qval){
  belief_info.push_back((double) iep);
  belief_info.push_back((double) t);
  //mean X Y
  belief_info.push_back(m[0]);
  belief_info.push_back(m[1]);
  //second moment X Y
  belief_info.push_back(m[2]);
  belief_info.push_back(m[3]);
  //entropy
  belief_info.push_back(S);
  belief_info.push_back(Qval);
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
    
    a += "_taup" + double_to_string(source.para.Taup,2) + "_Dr" + double_to_string(source.para.Dr,2) + "_agV" + int_to_string(agent[0].vel) + "_iep" + int_to_string(iep) + "_n" + int_to_string(n);
    
    return a;
}

string get_name_params_specific(const int Nepis, const int n){
    string a;
    
    if(dns_data)
        a = "dnsData_cThr" + int_to_string(c_thr);
    else
        a = "rate" + double_to_string(source.para.Rate,2) + "_lambda" + double_to_string(source.para.Lambda,2) + "_wind" + double_to_string(source.para.Wind,2);
    
    a += "_taup" + double_to_string(source.para.Taup,2) + "_Dr" + double_to_string(source.para.Dr,2) + "_agV" + int_to_string(agent[0].vel) + "_Nag" + int_to_string(Nagents) + "_NEpis" + int_to_string(Nepis) + "_weights";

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
    
    a += "_taup" + double_to_string(source.para.Taup,2) + "_Dr" + double_to_string(source.para.Dr,2) + "_agV" + int_to_string(agent[0].vel) + "_Nag" + int_to_string(Nagents) + "_NEpis" + int_to_string(Nepis) + "_Episode" + int_to_string(iep) + "_weights";
    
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
    
    a += "_taup" + double_to_string(source.para.Taup,2) + "_Dr" + double_to_string(source.para.Dr,2) + "_agV" + int_to_string(agent[0].vel) + "_Nag" + int_to_string(Nagents) + "_NEpis" + int_to_string(Nepis) + "_Episode" + int_to_string(iep) + "_t" + int_to_string(t) + "_weights";
    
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



