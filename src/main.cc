/* ********************************* *\
       ODOR SEARCH CODE 2D
     Arbitrary number of Agents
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
#include "../headers/dns_data.h"

int main(int argc,char *argv[]){
  int ax,ay,ii,jj;
  int t,iep,iag,iagFound,iag_hit; //Useful indexes
  int nh,action,found; //Agents' stuff
  int NEpisodes_in, NEpisodes; //Number of episodes
  int seed; //Rand seed
  int times,tStart=0,tEnd,DeltaT=100,min_hits; //Useful stuff for DNS
  double S,MD; //Entropy and Manhattan distance of the belief
  vectint agent_info, obs;
  vect end_info, belief_info, source_info;
  string fname,fname_dns; //File names
  clock_t start_time, end_time; //Profiling

  double *swap, Qvalue;
 
  //Start clock for profiling
  start_time = clock();
 
  //Seed rng
  seed = 1;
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
  tEnd = tMax;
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
		init_states[6*i+4] = agent[0].rA.x;
		init_states[6*i+5] = agent[0].rA.y;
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

      place_multi_agents();

      //Print agents initial positions
      cout << "Agents:" << endl; 
      for(iag=0;iag<Nagents;iag++)
          cout << agent[iag].rA.x << "   " << agent[iag].rA.y << endl;

      //Initialize and renormalize belief
      init_belief(belief); //uniforme + prop invariante
      for(iag=0;iag<Nagents;iag++)
          renormalize_belief(belief,agent[iag].rA.x,agent[iag].rA.y,0,agent[iag].vel); //a=4 stands, zero only on square

      iag_hit = floor(drand48()*Nagents);
      iag_hit = min(Nagents-1,iag_hit);
      //Perform measurement and update belief sequentially
      for(iag=0;iag<Nagents;iag++){
          nh = (iag==iag_hit) ? 1 : 0;
          BayesUpdate_measure(iag,agent[iag].rA.x, agent[iag].rA.y, belief, Likelihood, nh, &S, &MD);
          obs.push_back(nh);
      }


      //Compute initial Manhattan distance
      compute_iMD();
      
      //Write source and agents parameters on a file
      if(save_params){
          fname="../output/Parameters/" + get_name_params_specific(NEpisodes,run_index) + ".dat";
          Save_params(fname,seed,iep,(iep==0?0:1));
      }
      
      //Reset initial values before time loop
      found=0;
      iagFound=0;
      encounters=0;
      t=0;
      
      //Store agent information at the beginning
      if(save_trajs){
          for(iag=0;iag<Nagents;iag++)
              Store_agent_info(agent_info,t,iag,obs[iag],iep);
      }
      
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
      while(found==0 && t<tEnd){
 
          //Store source info and then move it
          if(save_trajs)
              Store_source_info(source_info,t,iep);
             
      	  found = move_continuous_source(1., false);
          propagate_belief(belief, prop_belief);

          //Let agents take actions based on common belief and check if found
          for(iag=0;iag<Nagents;iag++){
       
                  //Determine action according to policy
                  action = agent[iag].actionA = WSAI(iag, t);
    
                  //Move agent
                  agent[iag].rA.x += agent[iag].vel*step[action].x;
                  agent[iag].rA.y += agent[iag].vel*step[action].y; 
#ifdef periodic_BC
                  agent[iag].rA.x = (agent[iag].rA.x+NX)%NX;
                  agent[iag].rA.y = (agent[iag].rA.y+NY)%NY;
#endif 
//found?

	double dx = fabs(agent[iag].rA.x-source.x); dx = min(dx,NX-dx);
	double dy = fabs(agent[iag].rA.y-source.y); dy = min(dy,NY-dy);
	if(dx*dx+dy*dy<=2) found=1;
 	/*	  ax = (agent[iag].vel-1)*step[action].x;
                  ay = (agent[iag].vel-1)*step[action].y;
                  for(ii=-ag_sz-max(ax,0);ii<1+ag_sz-min(ax,0);ii++){
		    int ii1=((agent[iag].rA.x+ii)+NX)%NX;
		    for(jj=-ag_sz-max(ay,0);jj<1+ag_sz-min(ay,0);jj++){
		      int jj1=((agent[iag].rA.y+jj)+NY)%NY;
                      if( (abs(ii1-floor(source.x)) + abs(jj1-floor(source.y))) < .1 ){
			found=1;
			iagFound=iag;
		      }
		    }
		  }*/

                  if (found==1){
                      t++;
                      //Store agent information at the end
                      if(save_trajs){
                          Store_agent_info(agent_info,t,iag,obs[iag],iep);
                          Store_source_info(source_info,t,iep);
                      }
                  }
          }
         
          //Empty measurements vector
          obs.clear();
          
          //Perform measurement and update common belief
          if(!found){
              t++; 
 
              for(iag=0;iag<Nagents;iag++){  
                  
                  renormalize_belief(prop_belief,agent[iag].rA.x,agent[iag].rA.y,agent[iag].actionA,agent[iag].vel); 

                  //Store agent information at each timestep
                  if(save_trajs)
                      Store_agent_info(agent_info,t,iag,obs[iag],iep); 
                  
                  //Agents' measurement    
		  nh = measure(iag);
                  //double mean=MeanHitRate(source.para,round(source.x),round(source.y), agent[iag].rA.x, agent[iag].rA.y);
                  //nh=rndPoisson(mean);
                  //nh=min(nh,Nhits-1);

                  //Update belief   
                  BayesUpdate_measure(iag, agent[iag].rA.x, agent[iag].rA.y, prop_belief, Likelihood, nh, &S, &MD);

                  //Store measurements in a temp vector
                  obs.push_back(nh);           
              }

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
          cout << "In Ep = " << iep << " Agent = " << iagFound << " found the source at t = " << t << " while starting at dist = " << agent[iagFound].MD0 << endl;
      else if(t==tEnd)
          cout << "In Ep = " << iep << " All agents got lost at t = " << t << endl;
   
      //Store and save useful info at the end of each episode
      if(save_end){
          end_info.push_back(iep);
          end_info.push_back(t);
          end_info.push_back(agent[iagFound].MD0);
          end_info.push_back(iagFound);
          end_info.push_back(agent[iagFound].weight);
          end_info.push_back(encounters);
          end_info.push_back(seed);
          for(iag=0;iag<Nagents;iag++)
              end_info.push_back(manhattan(agent[iag].rA.x,agent[iag].rA.y,round(source.x),round(source.y)));

          fname="../output/Time_statistics/" + get_name_params_specific(NEpisodes,run_index) + ".dat";
          Save_vector(fname,end_info,7+Nagents,(iep==0?0:1));
          end_info.clear();
      }
      
      //Save trajectories
      if(save_trajs){
          fname="../output/Agents_info/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
          Save_vectorint_bin(fname,agent_info,7,(iep==0?0:1));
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
