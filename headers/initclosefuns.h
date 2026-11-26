//Initialize Belief field
void init_belief(double *p){
  double fac;
  int i,j,s,iag=0;
  int Itm, Jtm, k;
  double *a,appo; //pert=0.;

    appo = 0.;
    for(i=0;i<NX;i++){
      for(j=0;j<NY;j++){
	  Itm = (i == 0) ? 0 : (i == NX-1) ? 2 : 1;
	  Jtm = (j == 0) ? 0 : (j == NY-1) ? 2 : 1;
	  k = Itm + 3*Jtm;
        for(s=0;s<Nactions+1;s++){
            p[(Nactions+1)*(NY*i+j)+s] = p_inv[k][s]/NS;
            appo+=p[(Nactions+1)*(NY*i+j)+s];
          }
    }
  }

  appo = 1./appo;
  for(a=p;a<p+NS*(Nactions+1);++a) *a *= appo;

}

//Initialize Likelihood from stochastic model of the environment
void init_likelihood(int iag){
  int i,j,ih;
  double mean,sum;
  
  //Allocate likelihood
  Likelihood = (double **) malloc(Nhits*sizeof(double *));
  for(ih=0;ih<Nhits;ih++)
      Likelihood[ih] = (double *) malloc(NTS*sizeof(double));
  
  for(i=-NX;i<=NX;i++){
    for(j=-NY;j<=NY;j++){
      if(abs(i)+abs(j)!=0){	
    	 mean=MeanHitRate(agent[iag].para,0,0, i, j);
    	 sum=0.;
         for(ih=0;ih<Nhits-1;ih++){
        	 sum+=Likelihood[ih][NTY*(NX+i)+(NY+j)]=Poisson(mean,ih);
        }
        Likelihood[Nhits-1][NTY*(NX+i)+(NY+j)]=1.-sum;
	}
    }
  }
  i=0;
  j=0;
  for(ih=0;ih<Nhits;ih++){
    Likelihood[ih][NTY*(NX+i)+(NY+j)]=0.0;
  }

//Check with Massimo!!!
#ifdef PRINTLK
  char fname[128];
  FILE *fout;
  
  fname = "../output/Likelihood/" + get_name_params_general() + ".dat";
  
  fout=fopen(fname,"w");
  for(i=-NX;i<=NX;i++){
    for(j=-NY;j<=NY;j++){
      if((NX+i)*NTX+NY+j>NTS)fprintf(stderr,"Check lk bounds\n");
      fprintf(fout,"%d %d %d %e %e\n",(NX+i)*NTY+NY+j,i,j,Likelihood[0][(NX+i)*NTY+NY+j],Likelihood[1][(NX+i)*NTY+NY+j]);
    }
    fprintf(fout,"\n");
  }
  //  fprintf(fout,"DONE LK\n");
  fclose(fout);
#endif  
}

//Initialize problem
void init_problem(){
  int iag,temp0,temp1,temp2,temp3,temp4,iread,V_agent;
  double Rate,Diff,Tau,Wind,Lambda,Epsilon,Alpha;
  double M_Rate,M_Diff,M_Tau,M_Wind,M_Lambda,M_Epsilon,M_Alpha;
  FILE *fpara;
  string fname; 

  //Parameters file
  fname="../input/settings.para.n"+to_string(run_index);
  fpara=fopen(fname.c_str(),"r"); 
  
  //Read and initialize grid parameters, max time and max number of hits
  if(NX>NY){
    fprintf(stderr, "NX>NY is WRONG!!! NX=%d NY=%d \n",NX,NY);
    exit(0);
  }
  NS=NX*NY;
  NTX=2*NX+1;
  NTY=2*NY+1;
  NTS=NTX*NTY;
  
  iread=fscanf(fpara,"%d",&DX);
  iread=fscanf(fpara,"%d",&tMax);
  iread=fscanf(fpara,"%d",&Nhits);
  
  fprintf(stdout, "###################################################\n");
  fprintf(stdout, "# Grid NXxNY=%d x %d\n",NX,NY);
  fprintf(stdout, "# Grid spacing %d\n",DX);
  fprintf(stdout, "# Max time %d\n",tMax);
  if(Nhits==2)
      fprintf(stdout, "# Using BINARY DETECTION\n");
  else if(Nhits > 2)
      fprintf(stdout, "# Using NON-BINARY DETECTION\n");
  else{
      fprintf(stdout, "# Nhits must be > 1 \n");
      exit(2);
  }

  //Read and initialize source physical properties
  iread=fscanf(fpara,"%lf %lf %lf %lf %lf %lf",&Rate,&Tau,&Diff,&Wind,&Epsilon,&Alpha);
  Lambda=sqrt(Diff*Tau/(1+Wind*Wind*Tau/(4.*Diff)));
  source.para.Diff=Diff;
  source.para.Rate=Rate;
  source.para.Wind=Wind;
  source.para.Lambda=Lambda;
  source.para.Radius=0.5*DX;
  source.para.eps   = Epsilon; 
  source.para.alpha = Alpha;
  
  //Read source and first agent positions --- it is needed ONLY if HITS_FROM_FILE
  iread=fscanf(fpara,"%d %d %d %d",&given_rS.x,&given_rS.y,&given_rA.x,&given_rA.y);
  
  //Read if using DNS data or not and the corresponding particle threshold
  iread=fscanf(fpara,"%d %d %d",&temp0,&c_thr,&tOverlap);  
  dns_data=temp0;
  if(dns_data)
      fprintf(stdout, "# Using DNS data with particle threshold c_thr=%d\n",c_thr);
  else{
      //Write source info
      fprintf(stdout, "###################################################\n");
      fprintf(stdout, "# Source and Environmental Parameters\n");
      fprintf(stdout, "# Wind is along -y\n");
      fprintf(stdout, "# Rate=%g    Tau=%g     Lambda=%g\n",Rate,Tau,Lambda);
      fprintf(stdout, "# Diff=%g   Wind=%g     Epsilon=%g    Alpha=%g\n",Diff,Wind,Epsilon,Alpha);
      fprintf(stdout, "###################################################\n");
  }
  
  //Read which quantities you want to save
  iread=fscanf(fpara,"%d %d %d %d",&temp1,&temp2,&temp3,&temp4);
  save_params = temp1;
  save_trajs = temp2;
  save_end = temp3;
  save_belief_info = temp4;
  
  //Read agents
  iread=fscanf(fpara,"%d",&Nagents);  
  fprintf(stdout, "# Num of Agents= %d\n",Nagents);
  fprintf(stdout, "# All agents have the same model\n");
  
  //Allocate agents
  agent=(agent_type *) malloc(Nagents*sizeof(agent_type));

  //mau
avg_r  = (double *) malloc(2*sizeof(double));
avg_r2 = (double *) malloc(2*sizeof(double));
avg_r4 = (double *) malloc(2*sizeof(double));

  //Read and initialize parameters of agents' model of the environment
  iread=fscanf(fpara,"%lf %lf %lf %lf %lf %lf",&M_Rate,&M_Tau,&M_Diff,&M_Wind,&M_Epsilon,&M_Alpha);
  iread=fscanf(fpara,"%d",&V_agent);
  M_Lambda=sqrt(M_Diff*M_Tau/(1+M_Wind*M_Wind*M_Tau/(4.*M_Diff)));
  for(iag=0;iag<Nagents;iag++){
    agent[iag].para.Rate=M_Rate;
    agent[iag].para.Wind=M_Wind;
    agent[iag].para.Diff=M_Diff;
    agent[iag].para.eps=M_Epsilon;
    agent[iag].para.alpha=M_Alpha;
    agent[iag].para.Lambda=M_Lambda;
    agent[iag].para.Radius=0.5*DX;
    agent[iag].vel=V_agent;
  }

  //Write agents' model parameters
  fprintf(stdout, "###################################################\n");
  fprintf(stdout, "# Agents' Model Parameters\n");
  fprintf(stdout, "# Wind is along -x\n");
  fprintf(stdout, "# Rate=%g    Tau=%g     Lambda=%g\n",M_Rate,M_Tau,M_Lambda);
  fprintf(stdout, "# Diff=%g   Wind=%g     Epsilon=%g    Alpha=%g\n",M_Diff,M_Wind,M_Epsilon,M_Alpha);
  fprintf(stdout, "###################################################\n");
  
  //Initialize agents weigths
  different_weights=-1;
  int j=0,n;
  double weight;
  while(j < Nagents){
      //Read agents' weights
      iread=fscanf(fpara,"%d %lf",&n,&weight);
      fprintf(stdout, "# %d agents have weight w= %g\n",n,weight);
          
      if(j+n>Nagents){
          fprintf(stderr, "Number of agents does not match Nag_true=%d Nag_false=%d \n",Nagents,j+n);
          exit(0);
      }
              
      for(iag=j;iag<j+n;iag++)
          agent[iag].weight = weight;
          
      j+=n;
      different_weights++;
  }
      
  if(j!=Nagents){
      fprintf(stderr, "Number of agents does not match Nag_true=%d Nag_false=%d \n",Nagents,j);
      exit(1);
  }

  //Set possible moves
  step=(vec2d *) malloc((Nactions+1)*sizeof(vec2d));
  step[0].x= DX;step[0].y=0; //right
  step[1].x= -DX;step[1].y=0; //left
  step[2].x= 0;step[2].y= DX; //up
  step[3].x= 0;step[3].y= -DX; //down
  step[4].x= 0;step[4].y=0; //stay (only for the source)

  //Initialize likelihood
  init_likelihood(0); //0 indicates the first agent -- possible because all agents have the same model
  
  //Allocate shared belief
  belief     =(double *) malloc(sizeof(double)*NS*(Nactions+1));
  prop_belief=(double *) malloc(sizeof(double)*NS*(Nactions+1));
  
  
#ifdef IC_FROM_FILE
  source_IC =(double *) malloc(sizeof(double)*50000*3);
  Read_pointer_bin("../../test_init_previous.bin",source_IC,50000*3);
  printf("%f %f %f\n",source_IC[0],source_IC[1],source_IC[2]);
#endif

  //Allocate history of hits in time and space and init to zero empirical likelihood
  #if defined(HITS_FROM_FILE) || defined(GEN_HITS)
  //hits in time and space
   hits = (int **) malloc(tMax*sizeof(int *));
   for(int it=0;it<tMax;it++)
       hits[it] = (int *) calloc(NS, sizeof(int));

   emp_lk = (double *) calloc(NS, sizeof(double));
  #endif

   //transition probability of source, actual and model
   // P[u,u']^{a,b} a,b=-1,0,1
   transition_matrix = (double ***) malloc(9*sizeof(double **));
   for(int k=0;k<9;k++){
       transition_matrix[k] = (double **) malloc((Nactions+1)*sizeof(double *));
       for(int it=0;it<Nactions+1;it++)
           transition_matrix[k][it] = (double *) malloc((Nactions+1)*sizeof(double));
   }
   ///////////////////////////////////////////////////
   p_inv = (double **) malloc(9*sizeof(double *));
   for(int k=0;k<9;k++) p_inv[k] = (double *) malloc((Nactions+1)*sizeof(double));
   ///////////////////////////////////////////////////
   compute_transition_matrix(transition_matrix,p_inv,agent[0].para.alpha,agent[0].para.eps);

 #ifdef MDP
	double discount;
	char Cfname[192];

        iread=fscanf(fpara,"%lf",&discount);
#ifdef periodic_BC
	int epoch = 500;
	long state = NX*NY*(Nactions+1);
	sprintf(Cfname, "../MDP/output/Qvalues_periodic_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, agent[0].vel, agent[0].para.eps, agent[0].para.alpha, discount);
#elif defined(reflective_BC)
	int epoch = 500;
	long state = NX*NY*NX*NY*(Nactions+1);
	sprintf(Cfname, "../MDP/output/Qvalues_reflective_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, agent[0].vel, agent[0].para.eps, agent[0].para.alpha, discount);
#endif
	Qvalues = (double *) malloc(sizeof(double)*state*(Nactions+1));
	printf("reading %s \n", Cfname);
	FILE *file = fopen(Cfname, "rb");
	iread=fread(Qvalues, sizeof(double), state*(Nactions+1), file);
	fclose(file);
#endif

  fclose(fpara);

  //Prepare folders
  fname="../output/Parameters/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../output/Agents_info/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../output/Source_info/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../output/Belief_info/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../output/Time_statistics/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../output/Concentration/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../output/Likelihood/";
  iread=system(("mkdir -p "+fname).c_str());
  fname="../data_hits/";
  iread=system(("mkdir -p "+fname).c_str());

}

//Deallocate all arrays
void close_problem(){
  int i;
  for(i=0;i<Nhits;i++)
    free(Likelihood[i]);
  
  free(belief);
  free(Likelihood);
  free(agent);
  free(step);
}

//Compute empirical likelihood from time-averaged hits history
void compute_empirical_lk(){
	int it,k;
	double norm,appo;

	norm=0.;
	for(it=0;it<tMax;it++){
	    for(k=0;k<NS;k++){
    	    appo = ((double) hits[it][k]);//k=NY*i+j
    	   	emp_lk[k]+=appo;
    		norm+=appo;
	    }
    }
    
    norm=1./norm;
    for(k=0;k<NS;k++)
        emp_lk[k]*=norm;

    return;
}
