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
  int ax,ay,i,j,ii,jj;
  int t,iep;
  int nh,action,found; //Agent's stuff
  int NEpisodes; //Number of episodes
  int seed; //Rand seed
  double mean,SS,MD; //Entropy and Manhattan distance of the belief
  vectint agent_info, source_info;
  vect end_info, belief_info;
  string fname; //File names
  clock_t start_time, end_time; //Profiling

  double *swap, S[6], Qvalue[2*Nactions], bmoments[4];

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
  
  NEpisodes = atoi(argv[1]);
  run_index = atoi(argv[2]);
 
  //Initialize grid, source, agents, moves and likelihood
  init_problem(); 

  //Print rng seed
  cout << "Rand seed: " << seed << endl;
  
  //Start loop over episodes
  for(iep=0;iep<NEpisodes;iep++){
     
      //Place first agent in standard position
      place_first_agent_fixed();
      
      //Print agents initial positions
      cout << "Agent:" << endl; 
      cout << agent.rA.x << "   " << agent.rA.y << endl;

      //Initialize and renormalize belief
      init_belief(belief); //uniform in space * invariant probability for target velocity
      renormalize_belief(belief,agent.rA.x,agent.rA.y,4,agent.vel); //a=4 stands, zero only on square

      //Perform measurement and update belief
      nh = 1;
      BayesUpdate_measure(agent.rA.x, agent.rA.y, belief, Likelihood, nh, &SS, &MD);

      if(given_rS.x<0)
          sample_source(belief);
      else
          place_source(given_rS);

      //Print source position
      cout << "Source " << source.rS.x << " " << source.rS.y << endl;
      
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
          belief_moments(belief,S,bmoments);
          Store_belief_info(belief_info,bmoments,S,t,iep,Qvalue);
      }
   
      //Save initial belief
      #ifdef PRINTBELIEF
          fname="../output/Belief_info/belief_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin" ;
          Save_binary_double(fname,belief,NS*(Nactions+1));
      #endif
            
      //Start time loop
      while(found==0 && t<tMax){

          //Store source info and then move it
          if(save_trajs)
              Store_source_info(source_info,t,iep);
             
          move_source();
          propagate_belief(belief, prop_belief);

          //Let agent take actions based on belief and check if found
       
	  //Determine action according to policy
	  action = agent.actionA = WSAI(t, Qvalue);

	  //Move agent
	  agent.rA.x += agent.vel*step[action].x;
	  agent.rA.y += agent.vel*step[action].y; 
#ifdef periodic_BC
	  agent.rA.x = (agent.rA.x+NX)%NX;
	  agent.rA.y = (agent.rA.y+NY)%NY;
#endif 

	  ax = (agent.vel-1)*step[action].x;
	  ay = (agent.vel-1)*step[action].y;
	  for(ii=-ag_sz-max(ax,0);ii<1+ag_sz-min(ax,0);ii++){
	    int ii1=((agent.rA.x+ii)+NX)%NX;
	    for(jj=-ag_sz-max(ay,0);jj<1+ag_sz-min(ay,0);jj++){
	      int jj1=((agent.rA.y+jj)+NY)%NY;
	      if( (abs(ii1-source.rS.x) + abs(jj1-source.rS.y)) < .1 ){
		found=1;
	      }
	    }
	  }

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
	      if(save_trajs)
	        Store_agent_info(agent_info,t,nh,iep); 
	  
	      //Agent's measurement    
	      mean=MeanHitRate(source.para,source.rS.x,source.rS.y, agent.rA.x, agent.rA.y);
	      nh=rndPoisson(mean);
	      nh=min(nh,Nhits-1);
	  
              //Update belief   
              BayesUpdate_measure(agent.rA.x, agent.rA.y, prop_belief, Likelihood, nh, &SS, &MD);

              swap = belief;
	      belief = prop_belief;
	      prop_belief = swap;

          }
     
          //Store some stats about current belief
          if(save_belief_info){
              belief_moments(belief,S,bmoments);
              Store_belief_info(belief_info,bmoments,S,t,iep,Qvalue);
          }
     
          //Save belief at time t
          #ifdef PRINTBELIEF
              fname="../output/Belief_info/belief_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin";
              Save_binary_double(fname,belief,NS*(Nactions+1));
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
          end_info.push_back(manhattan(agent.rA.x,agent.rA.y,source.rS.x,source.rS.y));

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
          Save_vectorint_bin(fname,source_info,5,(iep==0?0:1));
          source_info.clear();
      }
   
      //Save belief moments and entropy at the end of each episode
      if(save_belief_info){
          fname="../output/Belief_info/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
          Save_vector_bin(fname,belief_info,8,(iep==0?0:1));
          belief_info.clear();
      }
  
  }
  //End loop over episodes
 
  //Deallocate arrays
  close_problem();
 
  //Stop clock for profiling
  end_time = clock();
  print_time(start_time,end_time);
 
  exit(0);  
	
}
