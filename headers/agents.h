//Initialize first agent in a standard position
void place_first_agent_fixed(){

	//First agent in the center or shifted if there is mean wind
	agent.rA.y = NX/2;
	if(source.para.Wind>0.)
	    agent.rA.x = NX/3;
	else
	    agent.rA.x = NX/2;
}


//Weighted Space Aware Infotaxis
#define TH 0.9999
int WSAI(int time, double *Qv){
int i,j,nh,action,a;
int dist_x,dist_y,s,u;
long state;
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

    rnew.x = agent.rA.x + agent.vel*step[a].x;
    rnew.y = agent.rA.y + agent.vel*step[a].y;

    val = -1.;

   //Check if within arena
#ifdef periodic_BC
    rnew.x = (rnew.x+NX)%NX;
    rnew.y = (rnew.y+NY)%NY;
#else
    if(rnew.x > NX-1 || rnew.y > NY-1 || rnew.x < 0 || rnew.y < 0){
        val = DBL_MAX;
    }
#endif
 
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
	  dist_x = agent.rA.x - i;
	  dist_y = agent.rA.y - j;
	  //relpos = ((dist_x+NX)%NX)*NY + (dist_y+NY)%NY;
          for(u=0;u<Nactions+1;u++){
		s = state_index_periodic(dist_x, dist_y, u);
  	      //s = (Nactions+1)*relpos + u;
              EQvalue += Qvalues[(Nactions+1)*s+a]*pp[(Nactions+1)*(i*NY+j)+u];
	  }
#elif defined(reflective_BC)
          for(u=0;u<Nactions+1;u++){
	      state = state_index_dense(agent.rA.x, agent.rA.y, i,j, u);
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
        probfound = renormalize_belief(pp,rnew.x,rnew.y,a,agent.vel);
        if(probfound<1.){
	    probnh = BayesUpdate_measure(rnew.x,rnew.y,pp,Likelihood,nh, &SS, &MD);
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
    probfound = renormalize_belief(pp,rnew.x,rnew.y,a,agent.vel);
    if(probfound<1.){
	    probnh = BayesUpdate_measure(rnew.x,rnew.y,pp,Likelihood,nh, &SS, &MD);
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
    val = (1.0-agent.weight)*ES - agent.weight*EQvalue;
    //JJ[a] = (1.0-agent.weight)*(pow(2,ES-1.0)-0.5) - agent.weight*(NX+NY)*0.5*EQvalue;
#else
    val = (1.0-agent.weight)*(pow(2,ES-1.0)-0.5) + agent.weight*EMD;
#endif

    } //check on pathologic conditions (BC)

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
 
    free(pp);
    return action;

}
