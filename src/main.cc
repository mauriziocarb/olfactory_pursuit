/* ********************************* *\
       ODOR SEARCH CODE 2D
\* ********************************* */

#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <string.h>
#include <cmath>
#include <ctime>
#include <vector>
#include <cfloat>
#include <set>
#include <algorithm>
#include <random>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <cassert>

using namespace std;

#define vect vector<double>
#define vectint vector<int>
#define NX 51
#define NY 51
#define NTIME 10000

#include "../headers/gvar.h"
#include "../headers/utility.h"
#include "../headers/io.h"
#include "../headers/source.h"
#include "../headers/initclosefuns.h"
#include "../headers/bayes.h"
#include "../headers/agents.h"

int main(int argc,char *argv[]){
  int t,iep;
  int nh,action,found; //Agents' stuff
  int NEpisodes_in, NEpisodes; //Number of episodes
  int seed; //Rand seed
  double S,MD; //Entropy and Manhattan distance of the belief
  vectint agent_info;
  vect end_info, belief_info, source_info;
  string fname; //File names
  clock_t start_time, end_time; //Profiling
  double *swap, Qvalue;
 
  //Start clock for profiling
  start_time = clock();
 
  //Seed rng
  seed = 0;
  srand48(seed);

  //Read number of episodes and run index from command line
  if(argc!=3){
      fprintf(stderr,"usage %s <NEpisodes>\n",argv[0]);
      exit(1);
  }
  
  NEpisodes_in=atoi(argv[1]);
  run_index=atoi(argv[2]);
 
  //Initialize grid, source, agents, moves and likelihood
  init_problem(); 

  //Print rng seed
  cout << "Rand seed: " << seed << endl;
  
  //# Episodes when using overlapping cuts of the DNS time series from the 5 source 
  NEpisodes = NEpisodes_in;
  
#ifdef GEN_IC
      //int i=0;
      //int Nsamples = 10000;
      //double *init_states = (double *) malloc(6*Nsamples*sizeof(double));
      //fname="../output/Parameters/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
      /*while(i<Nsamples){
        place_source();
        move_continuous_source(20., true);
        if(place_agent_from_hits()){
		init_states[6*i+0] = source.x;
		init_states[6*i+1] = source.y;
		init_states[6*i+2] = source.vx;
		init_states[6*i+3] = source.vy;
		init_states[6*i+4] = agent.rA.x;
		init_states[6*i+5] = agent.rA.y;
		i++;
	}
      }*/
//      Save_binary_double(fname,init_states,Nsamples*6);
//      free(init_states);

      double *field_Poisson, *field_Tracers;
      int i,j,k,tm=100;

      field_Poisson = (double *) calloc(NS*tm, sizeof(double));
      field_Tracers = (double *) calloc(NS*tm, sizeof(double));
      double tot_Poisson = 0;
      double tot_Tracers = 0;
      move_continuous_source(20., true)

      for(t=0;t<tm;t++){

	      for(i=0;i<NX;i++){
	      for(j=0;j<NY;j++){
	      double mean=MeanHitRate(source.para,(int) round(source.x),(int) round(source.y), i, j);
		 nh=rndPoisson(mean);
		 field_Poisson[NY*(NX*t+i)+j]+=nh;
		 tot_Poisson+=nh;
	      }
	      }

	      move_continuous_source(1, true);
	      for(k=0;k<N_TRACERS;k++){
		      i = (int) round(tracers[k].x);
		      j = (int) round(tracers[k].y);
		      field_Tracers[NY*(NX*t+i)+j]+=nh;
		      tot_Tracers+=tracers[k].alive;
	      }
      
      }
      printf("%lf %lf %lf \n", tot_Poisson, tot_Tracers, tot_Poisson/tot_Tracers);
      
      fname="../output/Parameters/field_Poisson_" + get_name_params_specific(NEpisodes,run_index) + ".bin";
      Save_binary_double(fname,field_Poisson,NS*tm);
      fname="../output/Parameters/field_Tracers_" + get_name_params_specific(NEpisodes,run_index) + ".bin";
      Save_binary_double(fname,field_Tracers,NS*tm);

      exit(0);

#endif



  //Start loop over episodes
  iep = 0;
  while(iep<NEpisodes){

      //Print source position
      place_source();
      move_continuous_source(100., true);
      cout << "Source " << round(source.x) << " " << round(source.y) << endl;
 
      if(!place_agent_from_hits()) continue;

      //Print agents initial positions
      cout << "Agent:" << endl; 
      cout << agent.rA.x << "   " << agent.rA.y << endl;

      //Initialize and renormalize belief
      init_belief(belief); //uniforme + prop invariante
      renormalize_belief(belief,agent.rA.x,agent.rA.y,0,agent.vel); //a=4 stands, zero only on square

      nh = 1;
      BayesUpdate_measure(agent.rA.x, agent.rA.y, belief, Likelihood, nh, &S, &MD);

      //Compute initial Manhattan distance
      compute_iMD();
      
      //Write source and agents parameters on a file
      if(save_params){
          fname="../output/Parameters/" + get_name_params_specific(NEpisodes,run_index) + ".dat";
          Save_params(fname,seed,iep,(iep==0?0:1));
      }
      
      //Reset initial values before time loop
      found=0;
      t=0;
      
      //Store agent information at the beginning
      if(save_trajs) Store_agent_info(agent_info,t,nh,iep);
      
      //Store some stats about current belief
      if(save_belief_info){
          belief_moments(belief,&S,bmoments,&Qvalue,0);
          Store_belief_info(belief_info,bmoments,S,t,iep,Qvalue);
      }
   
      //Save initial belief
      #ifdef PRINTBELIEF
          fname="../output/Belief_info/belief_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin" ;
          Save_binary_double(fname,belief,NS*Nactions_src);

          double *tmp;
	  tmp = (double *) malloc(sizeof(double)*3*N_TRACERS);
	  int k=0;
	  for(int i=0;i<N_TRACERS;i++){
            if(tracers[i].alive){
	      tmp[3*k+0] = tracers[i].x;
	      tmp[3*k+1] = tracers[i].y;
	      tmp[3*k+2] = tracers[i].age;
	      k+=1;
            }
          }
          fname="../output/Source_info/tracers_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin";
          Save_binary_double(fname,tmp,3*k);
	  free(tmp);
      #endif
            
      //Start time loop
      while(found==0 && t<tMax){
 
          //Store source info and then move it
          if(save_trajs)
              Store_source_info(source_info,t,iep);
             
      	  found = move_continuous_source(1., false);
          propagate_belief(belief, prop_belief);

          //Let agent take actions based on belief and check if found
       
	  //Determine action according to policy
	  action = agent.actionA = WSAI(t);

	  //Move agent
	  agent.rA.x += agent.vel*step[action].x;
	  agent.rA.y += agent.vel*step[action].y; 
#ifdef periodic_BC
	  agent.rA.x = (agent.rA.x+NX)%NX;
	  agent.rA.y = (agent.rA.y+NY)%NY;
#endif 

	double dx = fabs(agent.rA.x-source.x); dx = min(dx,NX-dx);
	double dy = fabs(agent.rA.y-source.y); dy = min(dy,NY-dy);
	if(dx*dx+dy*dy<=2.) found=1;

        if (found==1){
           t++;
           //Store agent information at the end
           if(save_trajs){
               Store_agent_info(agent_info,t,nh,iep);
               Store_source_info(source_info,t,iep);
           }
       }
          
          //Perform measurement and update common belief
          if(!found){

              t++;     
              renormalize_belief(prop_belief,agent.rA.x,agent.rA.y,agent.actionA,agent.vel); 

                  //Store agent information at each timestep
              if(save_trajs) Store_agent_info(agent_info,t,nh,iep); 
                  
              //Agents' measurement    
	      nh = measure();

              //Update belief   
              BayesUpdate_measure(agent.rA.x, agent.rA.y, prop_belief, Likelihood, nh, &S, &MD);

	      ///////////////////
	      swap = belief;
	      belief = prop_belief;
	      prop_belief = swap;
	      
          }
     
          //Store some stats about current belief
          if(save_belief_info){
              belief_moments(belief,&S,bmoments,&Qvalue,action);
              Store_belief_info(belief_info,bmoments,S,t,iep,Qvalue);
          }
     
          //Save belief at time t
          #ifdef PRINTBELIEF
              fname="../output/Belief_info/belief_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin";
              Save_binary_double(fname,belief,NS*Nactions_src);

          double *tmp;
	  tmp = (double *) malloc(sizeof(double)*3*N_TRACERS);
	  int k=0;
	  for(int i=0;i<N_TRACERS;i++){
            if(tracers[i].alive){
	      tmp[3*k+0] = tracers[i].x;
	      tmp[3*k+1] = tracers[i].y;
	      tmp[3*k+2] = tracers[i].age;
	      k+=1;
            }
          }
          fname="../output/Source_info/tracers_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin";
          Save_binary_double(fname,tmp,3*k);
	  free(tmp);
          #endif
      }
      //End loop over time
       
      //Output messages at the end of each episode
      if(found)
          cout << "In Ep = " << iep << " Agent found the source at t = " << t << " while starting at dist = " << agent.MD0 << endl;
      else if(t==tMax)
          cout << "In Ep = " << iep << " All agents got lost at t = " << t << endl;
   
      //Store and save useful info at the end of each episode
      if(save_end){
          end_info.push_back(iep);
          end_info.push_back(t);
          end_info.push_back(agent.MD0);
          end_info.push_back(agent.weight);
          end_info.push_back(seed);
          end_info.push_back(manhattan(agent.rA.x,agent.rA.y,round(source.x),round(source.y)));

          fname="../output/Time_statistics/" + get_name_params_specific(NEpisodes,run_index) + ".dat";
          Save_vector(fname,end_info,6,(iep==0?0:1));
          end_info.clear();
      }
      
      //Save trajectories
      if(save_trajs){
          fname="../output/Agents_info/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
          Save_vectorint_bin(fname,agent_info,6,(iep==0?0:1));
          agent_info.clear();
       
          fname="../output/Source_info/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
          Save_vector_bin(fname,source_info,4,(iep==0?0:1));
          source_info.clear();
      }
   
      //Save belief moments and entropy at the end of each episode
      if(save_belief_info){
          fname="../output/Belief_info/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
          Save_vector_bin(fname,belief_info,8,(iep==0?0:1));
          belief_info.clear();
      }
  
      iep++;
  }
  //End loop over episodes
 
  //Deallocate arrays
  close_problem();
 
  //Stop clock for profiling
  end_time = clock();
  print_time(start_time,end_time);
 
  exit(0);  

}
