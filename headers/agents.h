//Initialize first agent in a standard position
void place_first_agent_fixed(){
	int iag;

	//First agent in the center or shifted if there is mean wind
	iag = 0;
	agent[iag].rA.y = NX/2;
	if(source.para.Wind>0.)
	    agent[iag].rA.x = NX/3;
	else
	    agent[iag].rA.x = NX/2;
}

//Initialize the remaining agents positions in a spiral around the first one
void place_multi_agents(){
  int iag=1;
  int layer=1,leg=0;

  //Place agents in an outward spiral starting from first agent
  while(iag < Nagents){
      if(leg == 0){
            agent[iag].rA.x = agent[iag-1].rA.x ;
            agent[iag].rA.y = agent[iag-1].rA.y + (int) DX;
            if(agent[iag].rA.y-agent[0].rA.y == layer)
                leg += 1;
            iag++;
            continue;
      }
      if(leg == 1){
            agent[iag].rA.x = agent[iag-1].rA.x- (int) DX;
            agent[iag].rA.y = agent[iag-1].rA.y ;
            if(agent[iag].rA.x-agent[0].rA.x == -layer)
                leg += 1;
            iag++;
            continue;
      }
      if(leg == 2){
            agent[iag].rA.x = agent[iag-1].rA.x ;
            agent[iag].rA.y = agent[iag-1].rA.y - (int) DX;
            if(agent[iag].rA.y-agent[0].rA.y == -layer)
                leg += 1;
            iag++;
            continue;
      }
      if(leg == 3){
            agent[iag].rA.x = agent[iag-1].rA.x + (int) DX;
            agent[iag].rA.y = agent[iag-1].rA.y ;
            if(agent[iag].rA.x-agent[0].rA.x == layer){
                leg = 0;
                layer += 1;
            }
            iag++;
            continue;
      }
  }
}

//Weighted Space Aware Infotaxis
#define TH 0.9999
int WSAI(int iag, int time, double *Qv){
int i,j,nh,action,a,xx,yy,ax,ay;
int dist_x,dist_y,relpos,s,u;
long state;
int overlap[Nactions];
vec2d rnew;
double *pp;
double cum,val,tmp,TOLL=2.*DBL_EPSILON;//1./(1.*Nactions*NS);
double JJ[Nactions],minJ,probfound,probnh;
double ES,ES_nh,SS,EMD,MD,EQvalue; 
int memsize = NS*(Nactions+1)*sizeof(double);

int actions[Nactions],k,a_same,ap;

pp=(double *) malloc(memsize);
 
//Loop over possible actions   
for(a=0;a<Nactions;a++){

    rnew.x = agent[iag].rA.x + agent[iag].vel*step[a].x;
    rnew.y = agent[iag].rA.y + agent[iag].vel*step[a].y;

    overlap[a] = 0;
    val = -1.;

   //Check if within arena
#ifdef periodic_BC
    rnew.x = (rnew.x+NX)%NX;
    rnew.y = (rnew.y+NY)%NY;
#else
    if(rnew.x > NX-1 || rnew.y > NY-1 || rnew.x < 0 || rnew.y < 0){
        val = DBL_MAX;
    //    continue;
    }
#endif

    //Check if action makes agents overlap
    for(i=0;i<iag;i++){
        if(rnew.x==agent[i].rA.x && rnew.y==agent[i].rA.y){
           val = DBL_MAX;
           overlap[a]=1;
           //continue;
        }
    }
   
    if (val<0) {

        memcpy(pp,belief,memsize);
#ifdef H_xonly
	marginalize_u(pp);
#endif

    EQvalue = 0.;
#ifdef MDP
    for(i=0;i<NX;i++){
       for(j=0;j<NY;j++){
#ifdef periodic_BC
	  dist_x = agent[iag].rA.x - i;
	  dist_y = agent[iag].rA.y - j;
	  //relpos = ((dist_x+NX)%NX)*NY + (dist_y+NY)%NY;
          for(u=0;u<Nactions+1;u++){
		s = state_index_periodic(dist_x, dist_y, u);
  	      //s = (Nactions+1)*relpos + u;
              EQvalue += Qvalues[(Nactions+1)*s+a]*pp[(Nactions+1)*(i*NY+j)+u];
	  }
#elif defined(reflective_BC)
          for(u=0;u<Nactions+1;u++){
	      state = state_index_dense(agent[iag].rA.x, agent[iag].rA.y, i,j, u);
              EQvalue += Qvalues[(Nactions+1)*state + a]*pp[(Nactions+1)*(i*NY+j)+u];
	  }
#endif
       }
    }
#endif

    ES=ES_nh=EMD=0.0; 
    cum=0.0;
    nh=0;
    while(cum<TH && nh<Nhits-1){      
        memcpy(pp,prop_belief,memsize);
        probfound = renormalize_belief(pp,rnew.x,rnew.y,a,agent[iag].vel);
        if(probfound<1.){
	    probnh = BayesUpdate_measure(iag,rnew.x,rnew.y,pp,Likelihood,nh, &SS, &MD);
            cum+=probnh;
            ES +=(1.-probfound)*probnh*SS;
            if (probnh>0.) ES_nh -= (1.-probfound)*probnh*log(probnh);
            EMD+=(1.-probfound)*probnh*MD;
	}else{
            //printf("suppongo trovata con azione %d al tempo %d\n", a, time+1);
            free(pp);
	    return a;
	}
        nh++;
    }
    probnh=1.-cum;
    memcpy(pp,prop_belief,memsize);
    probfound = renormalize_belief(pp,rnew.x,rnew.y,a,agent[iag].vel);
    if(probfound<1.){
	    probnh = BayesUpdate_measure(iag,rnew.x,rnew.y,pp,Likelihood,nh, &SS, &MD);
            ES +=(1.-probfound)*probnh*SS;
            if (probnh>0.) ES_nh -= (1.-probfound)*probnh*log(probnh);
            EMD+=(1.-probfound)*probnh*MD;
    }else{
            printf("suppongo trovata con azione %d al tempo %d\n", a, time+1);
            free(pp);
	    return a;
    }
#ifdef ENTROT
    val = ES_nh;
#elif defined(MDP)
    val = (1.0-agent[iag].weight)*ES - agent[iag].weight*EQvalue;
    //JJ[a] = (1.0-agent[iag].weight)*(pow(2,ES-1.0)-0.5) - agent[iag].weight*(NX+NY)*0.5*EQvalue;
#else
    val = (1.0-agent[iag].weight)*(pow(2,ES-1.0)-0.5) + agent[iag].weight*EMD;
#endif

    } //check on pathologic conditions (BC/overlap)

    Qv[2*a]   = ES;
    Qv[2*a+1] = EQvalue;

//mau order JJ
    JJ[a] = val;
    actions[a] = a;
    for(k=a-1;k>=0;k--){
        if(val<JJ[k]){
          tmp     = JJ[k];
          JJ[k]   = JJ[k+1];
          JJ[k+1] = tmp;
          ap           = actions[k];
          actions[k]   = actions[k+1];
          actions[k+1] = ap;
        }
    }

  } // actions

  a_same=1;
  k = 0;
  for(k=1;k<Nactions;k++){
      if(fabs(JJ[k] - JJ[0]) < TOLL) a_same+=1;
  }

  ap = (int) (drand48()*a_same);
  action = actions[ap];

 //Count if the selected action makes agents overlap
    if(overlap[action])
        encounters++;
 
    free(pp);
    return action;

}

//Check if agent is at the border of the arena
void border_count(int iag){
  if(agent[iag].rA.x==0 || agent[iag].rA.x==NX-1 || agent[iag].rA.y==0 || agent[iag].rA.y==NY-1)
     touch_border_count+=1;
  
}

