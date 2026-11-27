#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <float.h>
#include <math.h>

int dist(int a, int b, int N){

	int d,N2;
	N2 = N/2;

	d = a-b;
	if(d>N2) d-=N;
	if(d<-N2) d+=N;

	return d;
}



void init_test_transition_matrix(double eps, double **M){
        int i,j;

        for(i=0;i<9;i+=1)
        for(j=0;j<9;j+=1) M[i][j] = 0;

        for(i=0;i<9;i+=2)
        for(j=1;j<9;j+=2) M[i][j] = .25;

        for(j=1;j<9;j+=2) M[j][j] = eps;

        j=4;
        for(i=1;i<9;i+=2) M[i][j] = 1-eps;

        i=4;
        for(j=1;j<9;j+=2) M[i][j] = eps*.25;

        i=j=4;
        M[i][j] = 1-eps;

  for(i=0;i<9;i++){
          double sum = 0.;
          for(j=0;j<9;j++)
                  sum+=M[i][j];
          assert(fabs(sum-1.)<1e-5);
  }

}


void diag_transition_matrix(double **M, double Tau, double Dr, int Nactions){

   double *prob;
   FILE *fpara;
   char fname[128];

   sprintf(fname, "../cont_RT/Tau%.3f-Dr%.3f.sym", Tau, Dr); //TM_
   fpara=fopen(fname,"r");

   prob = (double *) calloc(Nactions, sizeof(double));
   for (int i = 0; i < Nactions; i++){
	   fscanf(fpara, "%lf", &prob[i]);
   }

   for (int i = 0; i < Nactions; i++) {
      for (int j = 0; j < Nactions; j++) {
          fscanf(fpara, "%lf", &M[i][j]);
	printf("%lf", M[i][j]);
	


      }
  }
  fclose(fpara);

  for(int i=0;i<Nactions;i++){
	  double sum = 0.;
	  for(int j=0;j<Nactions;j++)
		  sum+=M[i][j];
	  assert(fabs(sum-1.)<1e-5);
  }
}



int main(int argc, char *argv[]){ //pass NX,NY,vel,epsilon,alpha

	int NX, NY, NS, Nactions_src=9, vel=1;
	int i,j,ao_s,s;
	int ip,jp,a_s,a;
	int ii,jj;
	int dist_x, dist_y;
	int epoch, Nepochs = 1;

	int best_act;
	double action_value,max_val;

	double **P;
	double *values, *new_values;
	double **rew, *Qvalues;

	int **sp, *policy;

	double res, max_res, rms_res;
	double gamma, tau, Dr;

	char fname[128];
	FILE *file;
//warning <=1	
	int radius=1;


//input arguments
	assert(argc==8);
	sscanf(argv[1], "%d", &NX);
	sscanf(argv[2], "%d", &NY);
	sscanf(argv[3], "%d", &vel);
	sscanf(argv[4], "%lf", &tau);
	sscanf(argv[5], "%lf", &Dr);
	sscanf(argv[6], "%lf", &gamma);
	sscanf(argv[7], "%d", &Nepochs);
	NS = NX*NY*Nactions_src;
	printf("%d %d grid, %d vel, %f tau_p %f Dr %f gamma, %d epochs\n", NX, NY, vel, tau, Dr, gamma, Nepochs);

//define actions
	int **action_src;
        action_src = (int **) malloc(Nactions_src*sizeof(int *));
	for(i=0;i<Nactions_src;i++)
		action_src[i] = (int *) malloc(2*sizeof(int));
	int k = 0;
	for(i=-1;i<=1;i++){
	for(j=-1;j<=1;j++){
	  action_src[k][0] = i;
	  action_src[k][1] = j;
	  k+=1;
	}
	}

#ifndef DIAG
	int Nactions_agn = 4;
        int action_agn[Nactions_agn][2];
        action_agn[0][0]= 1; action_agn[0][1]=0; //right
        action_agn[1][0]=-1; action_agn[1][1]=0; //left
        action_agn[2][0]= 0; action_agn[2][1]= 1; //up
        action_agn[3][0]= 0; action_agn[3][1]=-1; //down
//        action_agn[4][0]= 0; action_agn[4][1]=0; //stay
#else
	int Nactions_agn = 9;
        int **action_agn;
        action_agn = action_src;
#endif

//allocate
	values = (double *) calloc(NS, sizeof(double));
	new_values = (double *) calloc(NS, sizeof(double));
	policy = (int *) calloc(NS, sizeof(int));

//transition matrix
	P = (double **) malloc(Nactions_src*sizeof(double *));
	for(i=0;i<Nactions_src;i++)
		P[i] = (double *) malloc(Nactions_src*sizeof(double));

//reward
	rew = (double **) malloc(NS*sizeof(double*));
	for(i=0;i<NS;i++)
		rew[i] = (double *) malloc(Nactions_agn*Nactions_src*sizeof(double));

//value of action a starting from old state s
	Qvalues = (double *) malloc(NS*Nactions_agn*sizeof(double));

//new state
	sp = (int **) malloc(NS*sizeof(int *));
	for(i=0;i<NS;i++)
		sp[i] = (int *) malloc(Nactions_src*Nactions_agn*sizeof(int));
        


//define transition matrix
	//compute_transition_matrix(P, alpha, eps, Nactions-1); //exclude stand
	double eps = 1-1/tau;
	//init_test_transition_matrix(eps, P);
	diag_transition_matrix(P, tau, Dr, Nactions_src);




//init states values and reward
	for(i=0;i<NX;i++){
	for(j=0;j<NY;j++){
	for(ao_s=0;ao_s<Nactions_src;ao_s++){
		//state index
		s = Nactions_src*(i*NY+j)+ao_s;
		//init arrays
		values[s] = 0.;
		for(a=0;a<Nactions_agn;a++) Qvalues[Nactions_agn*s+a] = 0.;
		for(a=0;a<Nactions_agn*Nactions_src;a++) rew[s][a] = 0.;
		//
		for(a_s=0;a_s<Nactions_src;a_s++){ // action of the source
			for(a=0;a<Nactions_agn;a++){ // agent's action
				ip = i + vel*action_agn[a][0] - action_src[a_s][0];
				ip = (ip+NX)%NX;
				jp = j + vel*action_agn[a][1] - action_src[a_s][1];
				jp = (jp+NY)%NY;
				// new state index
				sp[s][Nactions_src*a + a_s] = Nactions_src*(NY*ip + jp) + a_s;
				//
				dist_x = dist(ip,0,NX);
				dist_y = dist(jp,0,NY);
				//
				if (pow(dist_x,2) + pow(dist_y,2) < .1+2*radius){
				       printf("reward at %d %d\n", ip, jp);
			       	       rew[s][Nactions_src*a + a_s] = 1.;
				}else{
			       	       rew[s][Nactions_src*a + a_s] = 0.;
				}
			}
		}
	}
	}
	}

	for(epoch=0;epoch<=Nepochs;epoch++){

		for(i=0;i<NX;i++){
		for(j=0;j<NY;j++){
		for(ao_s=0;ao_s<Nactions_src;ao_s++){
			//
			s = Nactions_src*(i*NY+j)+ao_s; //old state index
			//
			max_val = -DBL_MAX;
			for(a=0;a<Nactions_agn;a++){ // agent's action
				action_value = 0.;
				for(a_s=0;a_s<Nactions_src;a_s++){
					action_value += P[ao_s][a_s]*(rew[s][Nactions_src*a + a_s] + gamma*values[ sp[s][Nactions_src*a + a_s] ]);
				}
				if (action_value>max_val){
					max_val = action_value;
					best_act = a;
					//if(max_val>0) printf("%d %d %lf\n", s, best_act, max_val);
				}
				//store Qs of old state and action taken
				Qvalues[Nactions_agn*s+a] = action_value;
			}
			new_values[s] = max_val;
			policy[s] = best_act;
		}
		}
		}

		//attracting points around 0
//	        printf("before %lf %lf %lf\n", new_values[0],new_values[5],new_values[10]);
		i=0; j=0;
		for(jj=-radius;jj<radius+1;jj++){
			for(ii=-radius;ii<radius+1;ii++){
				ip = (i+ii+NX)%NX;
				jp = (j+jj+NY)%NY;
				for(a=0;a<Nactions_src;a++) new_values[ Nactions_src*(NY*ip + jp) + a ] = 0.;
			}
		}
//	        printf("%lf %lf %lf\n", new_values[0],new_values[5],new_values[10]);

		//check
		max_res = -1;
		rms_res = 0.;
		for(s=0;s<NS;s++){
			res = fabs(new_values[s] - values[s]);
			rms_res += res*res;
			if (res>max_res) max_res = res;
		}
		rms_res/=NS;
		printf("epoch %d L_inf residual %f rms %f\n", epoch, max_res, rms_res);

		//update
		for(s=0;s<NS;s++) values[s] = new_values[s];

		if (epoch%100==0) {
#ifdef DIAG		
			char which[] = "diag_move";
#else
			char which[] = "diag";
#endif
			sprintf(fname, "output/%s_values_epoch_%d_vel_%d_tau_%.3f_Dr_%.3f_disc_%.3f.bin", which, epoch, vel, tau, Dr, gamma);
			file = fopen(fname, "wb"); 
			fwrite(values, sizeof(double), NS, file);
			fclose(file);

			sprintf(fname, "output/%s_Qvalues_epoch_%d_vel_%d_tau_%.3f_Dr_%.3f_disc_%.3f.bin", which, epoch, vel, tau, Dr, gamma);
			file = fopen(fname, "wb"); 
			fwrite(Qvalues, sizeof(double), NS*Nactions_agn, file);
			fclose(file);

			sprintf(fname, "output/%s_policy_epoch_%d_vel_%d_tau_%.3f_Dr_%.3f_disc_%.3f.bin", which, epoch, vel, tau, Dr, gamma);
			file = fopen(fname, "wb"); 
			fwrite(policy, sizeof(int), NS, file);
			fclose(file);
		}

	}

	return 0;

}
