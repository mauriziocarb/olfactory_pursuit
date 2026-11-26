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
  int ax,ay,i,j,ii,jj;
  int t,iep,iag,iagFound,iag_hit; //Useful indexes
  int nh,action,found; //Agents' stuff
  int NEpisodes_in, NEpisodes; //Number of episodes
  int seed; //Rand seed
  int times,tStart=0,tEnd,DeltaT=100,min_hits; //Useful stuff for DNS
  double mean,SS,MD; //Entropy and Manhattan distance of the belief
  vectint agent_info, source_info, obs;
  vect end_info, belief_info;
  string fname,fname_dns; //File names
  clock_t start_time, end_time; //Profiling

  double *swap, S[6], Qvalue[2*Nactions], bmoments[4];

  //Start clock for profiling
  start_time = clock();
 
  //Seed rng
  seed = 10;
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
  
  //Start loop over episodes
  for(iep=0;iep<NEpisodes;iep++){
     
      //Place first agent in standard position
      place_first_agent_fixed();
      //Place the remaining agents in a spiral    
      place_multi_agents();
      
      //Print agents initial positions
      cout << "Agents:" << endl; 
      for(iag=0;iag<Nagents;iag++)
          cout << agent[iag].rA.x << "   " << agent[iag].rA.y << endl;

      //Initialize and renormalize belief
      init_belief(belief); //uniforme + prop invariante
      for(iag=0;iag<Nagents;iag++)
          renormalize_belief(belief,agent[iag].rA.x,agent[iag].rA.y,4,agent[iag].vel); //a=4 stands, zero only on square


      iag_hit = floor(drand48()*Nagents);
      iag_hit = min(Nagents-1,iag_hit);
      //Perform measurement and update belief sequentially
      for(iag=0;iag<Nagents;iag++){
          nh = (iag==iag_hit) ? 1 : 0;
          BayesUpdate_measure(iag,agent[iag].rA.x, agent[iag].rA.y, belief, Likelihood, nh, &SS, &MD);
          obs.push_back(nh);
      }


#ifndef IC_FROM_FILE

      if(given_rS.x<0)
          sample_source(belief);
      else
          place_source(given_rS);
#else
      source.rS.x = (int) source_IC[iep*3+0];
      source.rS.y = (int) source_IC[iep*3+1];
      source.actionS = (int) source_IC[iep*3+2];
#endif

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
      touch_border_count=0;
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
          belief_moments(belief,S,bmoments);
          Store_belief_info(belief_info,bmoments,S,t,iep,Qvalue);
      }
   
      //Save initial belief
      #ifdef PRINTBELIEF
          fname="../output/Belief_info/belief_" + get_name_params_specific_time(NEpisodes,run_index,iep,t) +".bin" ;
          Save_binary_double(fname,belief,NS*(Nactions+1));
      #endif
            
      //Start time loop
      while(found==0 && t<tEnd){

          //Store source info and then move it
          if(save_trajs)
              Store_source_info(source_info,t,iep);
             
          move_source();
          propagate_belief(belief, prop_belief);

          //Let agents take actions based on common belief and check if found
          for(iag=0;iag<Nagents;iag++){
       
                  //Determine action according to policy
                  action = agent[iag].actionA = WSAI(iag, t, Qvalue);
    
                  //Move agent
                  agent[iag].rA.x += agent[iag].vel*step[action].x;
                  agent[iag].rA.y += agent[iag].vel*step[action].y; 
#ifdef periodic_BC
                  agent[iag].rA.x = (agent[iag].rA.x+NX)%NX;
                  agent[iag].rA.y = (agent[iag].rA.y+NY)%NY;
#endif 
//found?

 		  ax = (agent[iag].vel-1)*step[action].x;
                  ay = (agent[iag].vel-1)*step[action].y;
                  for(ii=-ag_sz-max(ax,0);ii<1+ag_sz-min(ax,0);ii++){
		    int ii1=((agent[iag].rA.x+ii)+NX)%NX;
		    for(jj=-ag_sz-max(ay,0);jj<1+ag_sz-min(ay,0);jj++){
		      int jj1=((agent[iag].rA.y+jj)+NY)%NY;
                      if( (abs(ii1-source.rS.x) + abs(jj1-source.rS.y)) < .1 ){
			found=1;
			iagFound=iag;
		      }
		    }
		  }

                  if (found==1){
                      t++;
                      //Store agent information at the end
                      if(save_trajs){
                          Store_agent_info(agent_info,t,iag,obs[iag],iep);
                          Store_source_info(source_info,t,iep);
                      }
                  }
                  
                  //Check if agent touched the border  
                  border_count(iag);
          }
         
          //Empty measurements vector
          obs.clear();
          
              ///new//Put zeros where agents moved and renormalize belief
          //Perform measurement and update common belief
          if(!found){
              t++; 
#ifdef GEN_HITS
              generate_hits(t, source.rS.x, source.rS.y);
#endif
 
              for(iag=0;iag<Nagents;iag++){  
                  
                renormalize_belief(prop_belief,agent[iag].rA.x,agent[iag].rA.y,agent[iag].actionA,agent[iag].vel); 

              
                  //Store agent information at each timestep
                  if(save_trajs)
                      Store_agent_info(agent_info,t,iag,obs[iag],iep); 
                  
                  //Agents' measurement    
#if defined(GEN_HITS) || defined(HITS_FROM_FILE)
                      nh=hits[t][NY*agent[iag].rA.x+agent[iag].rA.y];
#else
                      mean=MeanHitRate(source.para,source.rS.x,source.rS.y, agent[iag].rA.x, agent[iag].rA.y);
                      nh=rndPoisson(mean);
                      nh=min(nh,Nhits-1);
#endif
                  
                  //Update belief   
                  BayesUpdate_measure(iag, agent[iag].rA.x, agent[iag].rA.y, prop_belief, Likelihood, nh, &SS, &MD);

                  //Store measurements in a temp vector
                  obs.push_back(nh);           
              }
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
          end_info.push_back(touch_border_count);
          end_info.push_back(seed);
          for(iag=0;iag<Nagents;iag++)
              end_info.push_back(manhattan(agent[iag].rA.x,agent[iag].rA.y,source.rS.x,source.rS.y));

          fname="../output/Time_statistics/" + get_name_params_specific(NEpisodes,run_index) + ".dat";
          Save_vector(fname,end_info,8+Nagents,(iep==0?0:1));
          end_info.clear();
      }
      
      //Save trajectories
      if(save_trajs){
          fname="../output/Agents_info/" + get_name_params_specific(NEpisodes,run_index) + ".bin";
          Save_vectorint_bin(fname,agent_info,7,(iep==0?0:1));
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
  
#ifdef GEN_HITS
      fname="./" + get_name_params_specific(NEpisodes,run_index) + ".bin";
      Save_doublepointer_bin(fname, hits, tMax, NS);
#endif 

  }
  //End loop over episodes
 
  //Deallocate arrays
  close_problem();
 
  //Stop clock for profiling
  end_time = clock();
  print_time(start_time,end_time);
 
  exit(0);  
}
