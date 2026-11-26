#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <float.h>
#include <math.h>
#include <gsl/gsl_sf_bessel.h>

double MeanHitRate(int dx,int dy){
  double ss;
  double fac,d,dt=1.0,Lambda=3.,Rate=1.;

  //ss=M.Wind/(2*M.Diff);
  //fac=1./log(M.Lambda/M.Radius);
  
  d=sqrt(dx*dx+dy*dy);

  if(d>0)
    return Rate/log(2*Lambda)*gsl_sf_bessel_K0(d/Lambda); //*exp(-ss*dx); //No Wind
  else{
    return 1e8;
  //  fprintf(stderr, "Hit rate not defined on the source!\n");
   // exit(1);
  }
  
}

int dist(int a, int b, int N){

	int d,N2;
	N2 = N/2;

	d = a-b;
	if(d>N2) d-=N;
	if(d<-N2) d+=N;

	return d;
}

void compute_transition_matrix(double **M, double alpha, double eps, int Nactions){
  int i,j;
  double sum;

  //i old | j new
  for(i=0;i<Nactions;i++){
    for(j=0;j<Nactions;j++){
	    if (i==j)
            M[i][j] = (1-.75*alpha)*eps;
	    else
            M[i][j] = .25*alpha*eps;
    }
  }
  j = Nactions;
  for(i=0;i<Nactions+1;i++) M[i][j] = 1-eps;
  i = Nactions;
  for(j=0;j<Nactions;j++) M[i][j] = .25*eps;

  //Check sum of each row is 1
  for(i=0;i<Nactions+1;i++){
	  sum = 0.;
	  for(j=0;j<Nactions+1;j++)
		  sum+=M[i][j];
	  assert(abs(sum-1.)<1e-5);
  }
}

int main(int argc, char *argv[]){ //pass NX,NY,vel,epsilon,alpha

	int NX, NY, NS, Nactions=5, vel;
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

	int **action, **sp, *policy;

	double res, max_res, rms_res;
	double gamma, eps, alpha;

	char fname[128];
	FILE *file;
//warning <=1	
	int radius=1;

//input arguments
	assert(argc==8);
	sscanf(argv[1], "%d", &NX);
	sscanf(argv[2], "%d", &NY);
	sscanf(argv[3], "%d", &vel);
	sscanf(argv[4], "%lf", &eps);
	sscanf(argv[5], "%lf", &alpha);
	sscanf(argv[6], "%lf", &gamma);
	sscanf(argv[7], "%d", &Nepochs);
	NS = NX*NY*Nactions;
	printf("%d %d grid, %d vel, %f epsilon %f alpha %f gamma, %d epochs\n", NX, NY, vel, eps, alpha, gamma, Nepochs);

//allocate
	values = (double *) calloc(NS, sizeof(double));
	new_values = (double *) calloc(NS, sizeof(double));
	policy = (int *) calloc(NS, sizeof(int));

//transition matrix
	P = (double **) malloc(Nactions*sizeof(double *));
	for(i=0;i<Nactions;i++)
		P[i] = (double *) malloc(Nactions*sizeof(double));

//reward
	rew = (double **) malloc(NS*sizeof(double*));
	for(i=0;i<NS;i++)
		rew[i] = (double *) malloc(Nactions*Nactions*sizeof(double));

//value of action a starting from old state s
	Qvalues = (double *) malloc(NS*Nactions*sizeof(double));

//new state
	sp = (int **) malloc(NS*sizeof(int *));
	for(i=0;i<NS;i++)
		sp[i] = (int *) malloc(Nactions*Nactions*sizeof(int));

//define actions
	action = (int **) malloc(Nactions*sizeof(int *));
	for(i=0;i<Nactions;i++)
		action[i] = (int *) malloc(2*sizeof(int));

	action[0][0]= 1; action[0][1]=0; //right
	action[1][0]=-1; action[1][1]=0; //left
	action[2][0]= 0; action[2][1]= 1; //up
	action[3][0]= 0; action[3][1]=-1; //down
	action[4][0]= 0; action[4][1]=0; //stay

//define transition matrix
	compute_transition_matrix(P, alpha, eps, Nactions-1); //exclude stand

//init states values and reward
	for(i=0;i<NX;i++){
	for(j=0;j<NY;j++){
	for(ao_s=0;ao_s<Nactions;ao_s++){
		//state index
		s = Nactions*(i*NY+j)+ao_s;
		//init arrays
		values[s] = 0.;
		for(a=0;a<Nactions;a++) Qvalues[Nactions*s+a] = 0.;
		for(a=0;a<Nactions*Nactions;a++) rew[s][a] = 0.;
		//
		for(a_s=0;a_s<Nactions;a_s++){ // action of the source
			for(a=0;a<Nactions;a++){ // agent's action
				ip = i + vel*action[a][0] - action[a_s][0];
				ip = (ip+NX)%NX;
				jp = j + vel*action[a][1] - action[a_s][1];
				jp = (jp+NY)%NY;
				// new state index
				sp[s][Nactions*a + a_s] = Nactions*(NY*ip + jp) + a_s;
				//
				dist_x = dist(ip,0,NX);
				dist_y = dist(jp,0,NY);
				//
				//WARNING. This is the old reward used for all simulations. We try to change it to prob(h=1)
				  /*if (pow(dist_x,2) + pow(dist_y,2) < .1+2*radius){
				       //printf("reward at %d %d\n", ip, jp);
			       	       rew[s][Nactions*a + a_s] = 1.;
				}else{
			       	       rew[s][Nactions*a + a_s] = 0.;
				}*/
			       	rew[s][Nactions*a + a_s] = 1.-exp(-MeanHitRate(dist_x,dist_y));

			}
		}
	}
	}
	}

	for(epoch=0;epoch<Nepochs;epoch++){

		for(i=0;i<NX;i++){
		for(j=0;j<NY;j++){
		for(ao_s=0;ao_s<Nactions;ao_s++){
			//
			s = Nactions*(i*NY+j)+ao_s; //old state index
			//
			max_val = -DBL_MAX;
			for(a=0;a<Nactions;a++){ // agent's action
				action_value = 0.;
				for(a_s=0;a_s<Nactions;a_s++){
					action_value += P[ao_s][a_s]*(rew[s][Nactions*a + a_s] + gamma*values[ sp[s][Nactions*a + a_s] ]);
				}
				if (action_value>max_val){
					max_val = action_value;
					best_act = a;
					//if(max_val>0) printf("%d %d %lf\n", s, best_act, max_val);
				}
				//store Qs of old state and action taken
				Qvalues[Nactions*s+a] = action_value;
			}
			new_values[s] = max_val;
			policy[s] = best_act;
		}
		}
		}

		//attracting points around 0
//	        printf("before %lf %lf %lf\n", new_values[0],new_values[5],new_values[10]);
		/*i=0; j=0;
		for(jj=-radius;jj<radius+1;jj++){
			for(ii=-radius;ii<radius+1;ii++){
				ip = (i+ii+NX)%NX;
				jp = (j+jj+NY)%NY;
				for(a=0;a<Nactions;a++) new_values[ Nactions*(NY*ip + jp) + a ] = 0.;
			}
		}*/
//	        printf("%lf %lf %lf\n", new_values[0],new_values[5],new_values[10]);

		//check
		max_res = -1;
		rms_res = 0.;
		for(s=0;s<NS;s++){
			res = fabs(new_values[s] - values[s]);
			rms_res += res*res;
			if (res>max_res) max_res = res;
		}
		rms_res = sqrt(rms_res/NS);
		printf("epoch %d L_inf residual %e rms %e\n", epoch, max_res, rms_res);

		//update
		for(s=0;s<NS;s++) values[s] = new_values[s];

		if (epoch%10==0) {
			sprintf(fname, "output/values_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, vel, eps, alpha, gamma);
			file = fopen(fname, "wb"); 
			fwrite(values, sizeof(double), NS, file);
			fclose(file);
			sprintf(fname, "output/Qvalues_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, vel, eps, alpha, gamma);
			file = fopen(fname, "wb"); 
			fwrite(Qvalues, sizeof(double), NS*Nactions, file);
			fclose(file);
			sprintf(fname, "output/policy_epoch_%d_vel_%d_eps_%.3f_alpha_%.3f_disc_%.3f.bin", epoch, vel, eps, alpha, gamma);
			file = fopen(fname, "wb"); 
			fwrite(policy, sizeof(int), NS, file);
			fclose(file);
		}

	}

	return 0;

}
