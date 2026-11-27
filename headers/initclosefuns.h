//Initialize Belief field
void init_belief(double *p){
  int i,j,s;
  double *a,appo; //pert=0.;

    appo = 0.;
    for(i=0;i<NX;i++){
      for(j=0;j<NY;j++){
        for(s=0;s<Nactions_src;s++){
            p[Nactions_src*(NY*i+j)+s] = inv_prob[s]/(1.*NS);
            appo+=p[Nactions_src*(NY*i+j)+s];
          }
       }
    }

  appo = 1./appo;
  for(a=p;a<p+NS*Nactions_src;++a) *a *= appo;

}

//Initialize Likelihood from stochastic model of the environment
void init_likelihood(){
  int i,j,ih;
  double mean,sum;
  
  //Allocate likelihood
  Likelihood = (double **) malloc(Nhits*sizeof(double *));
  for(ih=0;ih<Nhits;ih++)
      Likelihood[ih] = (double *) malloc(NTS*sizeof(double));
  
  for(i=-NX;i<=NX;i++){
    for(j=-NY;j<=NY;j++){
      if(abs(i)+abs(j)!=0){	
    	 mean=MeanHitRate(agent.para,0,0, i, j);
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

}

//Initialize problem
void init_problem(){
  int temp0,temp1,temp2,temp3,temp4,iread,V_agent;
  double Rate,Diff,Tau,Wind,Lambda;
  double M_Rate,M_Diff,M_Tau,M_Wind,M_Lambda,weight;
  double S_Taup, S_Dr;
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
  iread=fscanf(fpara,"%lf %lf %lf %lf %lf %lf",&Rate,&Tau,&Diff,&Wind,&S_Taup,&S_Dr);
  Lambda=sqrt(Diff*Tau/(1+Wind*Wind*Tau/(4.*Diff)));
  source.para.Diff=Diff;
  source.para.Rate=Rate;
  source.para.Wind=Wind;
  source.para.Lambda=Lambda;
  source.para.Radius=0.5*DX;
  source.para.Taup = S_Taup;
  source.para.Dr   = S_Dr;
  
  //Read source and first agent positions --- it is needed ONLY if HITS_FROM_FILE
  iread=fscanf(fpara,"%d %d %d %d",&given_rS.x,&given_rS.y,&given_rA.x,&given_rA.y);
  
  //Write source info
  fprintf(stdout, "###################################################\n");
  fprintf(stdout, "# Source and Environmental Parameters\n");
  fprintf(stdout, "# Wind is along -y\n");
  fprintf(stdout, "# Rate=%g    Tau=%g     Lambda=%g\n",Rate,Tau,Lambda);
  fprintf(stdout, "# Diff=%g   Wind=%g       Taup=%g  Dr=%g\n",Diff,Wind,S_Taup,S_Dr);
  fprintf(stdout, "###################################################\n");
  
  //Read which quantities you want to save
  iread=fscanf(fpara,"%d %d %d %d",&temp1,&temp2,&temp3,&temp4);
  save_params = temp1;
  save_trajs = temp2;
  save_end = temp3;
  save_belief_info = temp4;
  
  //Read and initialize parameters of agents' model of the environment
  iread=fscanf(fpara,"%lf %lf %lf %lf %lf %lf",&M_Rate,&M_Tau,&M_Diff,&M_Wind,&S_Taup,&S_Dr);
  iread=fscanf(fpara,"%d",&V_agent);
  M_Lambda=sqrt(M_Diff*M_Tau/(1+M_Wind*M_Wind*M_Tau/(4.*M_Diff)));
  agent.para.Rate=M_Rate;
  agent.para.Wind=M_Wind;
  agent.para.Diff=M_Diff;
  agent.para.Lambda=M_Lambda;
  agent.para.Radius=0.5*DX;
  agent.vel=V_agent;
  agent.para.Taup = S_Taup;
  agent.para.Dr   = S_Dr;


  //Write agents' model parameters
  fprintf(stdout, "###################################################\n");
  fprintf(stdout, "# Agents' Model Parameters\n");
  fprintf(stdout, "# Wind is along -x\n");
  fprintf(stdout, "# Rate=%g    Tau=%g     Lambda=%g\n",M_Rate,M_Tau,M_Lambda);
  fprintf(stdout, "# Diff=%g   Wind=%g       Taup=%g  Dr=%g\n",M_Diff,M_Wind,S_Taup,S_Dr);
  fprintf(stdout, "###################################################\n");
  
  //Initialize agents weigths
  iread=fscanf(fpara,"%lf", &weight);
  fprintf(stdout, "agent has weight w= %g\n", weight);    
  agent.weight = weight;
 
  //Set possible moves
  //source
  step_src = (vec2d *) malloc(Nactions_src*sizeof(vec2d));
  int k=0;
  for(int i=-1;i<2;i++){
   for(int j=-1;j<2;j++){
    step_src[k].x= DX*i;
    step_src[k].y= DX*j;
    k+=1;
   }
  }
//agent
  step = (vec2d *) malloc(Nactions_agt*sizeof(vec2d));
#ifndef DIAG
  step[0].x= DX;step[0].y=0; //right
  step[1].x= -DX;step[1].y=0; //left
  step[2].x= 0;step[2].y= DX; //up
  step[3].x= 0;step[3].y= -DX; //down
#else
  step = step_src;
#endif

  //Initialize likelihood
  init_likelihood();
  




  //Allocate shared belief
  belief      = (double *) malloc(sizeof(double)*NS*Nactions_src);
  prop_belief = (double *) malloc(sizeof(double)*NS*Nactions_src);
  belief_marginal_rS=(double *) malloc(sizeof(double)*NS*1);
  belief_marginal_uS=(double *) malloc(sizeof(double)*Nactions_src);
  
  //Allocate moments of the belief
  bmoments = (double*) malloc(sizeof(double)*4);
  
  //Allocate history of hits in time and space and init to zero empirical likelihood
  #ifdef HITS_FROM_FILE
  //hits in time and space
   hits = (int **) malloc(tMax*sizeof(int *));
   for(int it=0;it<tMax;it++)
       hits[it] = (int *) malloc(NS*sizeof(int));

   emp_lk = (double *) calloc(NS, sizeof(double));
  #endif
   

   //transition probability of source, actual and model
   inv_prob = (double *) malloc(Nactions_src*sizeof(double));
   transition_matrix = (double **) malloc(Nactions_src*sizeof(double *));
   for(int it=0;it<Nactions_src;it++)
       transition_matrix[it] = (double *) malloc(Nactions_src*sizeof(double));
  

 #ifdef MDP
	double discount;
	int epoch = 500;
	char Cfname[128];
#ifdef DIAG		
	char which[] = "diag_move";
#else
	char which[] = "diag";
#endif

        iread=fscanf(fpara,"%lf",&discount);
	Qvalues = (double *) malloc(sizeof(double)*NX*NY*Nactions_src*Nactions_agt);
	
	sprintf(Cfname, "../MDP/output/%s_Qvalues_epoch_%d_vel_%d_tau_%.3f_Dr_%.3f_disc_%.3f.bin", which, epoch, agent.vel, agent.para.Taup, agent.para.Dr, discount);
	printf("reading %s \n", Cfname);

	FILE *file = fopen(Cfname, "rb");
	iread=fread(Qvalues, sizeof(double), NX*NY*Nactions_src*Nactions_agt, file);
	fclose(file);

#endif

  fclose(fpara);

  read_transition_matrix(inv_prob, transition_matrix);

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
  free(bmoments);  
  free(Likelihood);
  free(step_src);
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
