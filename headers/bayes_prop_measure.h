//Renormalize belief with hole in ix,iy
int renormalize_belief(double *p, double *px, int ix,int iy, int actionA, int vel){
  int i,j,ii,jj,k,u,ax,ay;
  double norm,pfound;
  double *a,pp,e;

  ax = (vel-1)*step[actionA].x;
  ay = (vel-1)*step[actionA].y;

//condition used when found criterion = Euclidean distance^2 < 2.1
    pfound = 0.;
    for(ii=-ag_sz-max(ax,0);ii<1+ag_sz-min(ax,0);ii++){
        for(jj=-ag_sz-max(ay,0);jj<1+ag_sz-min(ay,0);jj++){
            for(u=0;u<Nactions+1;u++){
#ifdef periodic_BC
                k = (Nactions+1)*(((ix+ii+NX)%NX)*NY+(iy+jj+NY)%NY)+u;
#elif defined(reflective_BC)
//reflect
                i = ix+ii;
                if(i<0) i=-i; if(i>=NX) i=NX-1-(i-NX+1);
                j = iy+jj;
                if(j<0) j=-j; if(j>=NY) j=NY-1-(j-NY+1);
                k = (Nactions+1)*(i*NY + j) + u;
#else
                k = (Nactions+1)*((min(max(ix+ii, 0),NX-1))*NY + min(max(iy+jj, 0),NY-1))+u;
#endif
                pfound += p[k];
                p[k] = 0.;
            }
        }
   }

  norm = 1.0/(1.0-pfound);
  for(a=p;a<p+NS*(Nactions+1);++a)
      *a *= norm;

  for(i=0;i<NS;i++){
    px[i] = 0.;
    for(u=0;u<Nactions+1;u++)
       px[i] += p[(Nactions+1)*i+u];
  }

  //printf("pfound from renormalize %e\n", pfound);
  return pfound;

}


//Update belief and compute useful quantities
double BayesUpdate_movingSource(int iag, int ax, int ay, double *p, double *mp, double *mu, double **lk,int nh, double *entropy, double *dist){
  double norm,appo,pp;
  int i,j,ii,jj, s,u, newpos, oldpos, dist_x, dist_y;
  double *p_copy, *a;

  p_copy = (double *) calloc(NS*(Nactions+1), sizeof(double));
  norm   = 0.;

// b'(x,u) = L(h|x,x_a') sum_s P(u|s) b(x-s,s)
  for(s=0;s<Nactions+1;s++){
      for(i=0;i<NX;i++){
    	  dist_x = ax-i;
#ifdef periodic_BC
    	  if(dist_x > NX/2) dist_x-= NX;
    	  else if (dist_x <-NX/2) dist_x+= NX;
          ii = (i-step[s].x+NX)%NX;
#elif defined(reflective_BC)
          ii = i-step[s].x;
          if(ii<0) ii=-ii; if(ii>=NX) ii=NX-1-(ii-NX+1);
#else
          ii = min(max(i-step[s].x,0),NX-1);
#endif
          for(j=0;j<NY;j++){
              dist_y = ay-j;
#ifdef periodic_BC
    	      if(dist_y > NY/2) dist_y-= NY;
    	      else if (dist_y <-NY/2) dist_y+= NY;
              jj = (j-step[s].y+NY)%NY;
#elif defined(reflective_BC)
              jj = j-step[s].y;
              if(jj<0) jj=-jj; if(jj>=NY) jj=NY-1-(jj-NY+1);
#else
    	      jj = min(max(j-step[s].y,0),NY-1);
#endif
              newpos=i*NY+j;
              oldpos=ii*NY+jj;
	      //new//////////////////////////////
	      //if(pow(dist_x,2)+pow(dist_y,2)<2.1)
	//	  pp = 0.;
	 //     else
                 pp = lk[nh][(NX+dist_x)*NTY+(NY+dist_y)]*p[(Nactions+1)*oldpos+s];
	      //////////////////////////////
              for(u=0;u<Nactions+1;u++){
                  appo = pp*transition_matrix[s][u];
                  p_copy[(Nactions+1)*newpos+u] += appo;
                  norm+=appo;
    	      }
    	  }
     }
  }

  //Normalize belief and compute its entropy (for infotaxis) and Manhattan distance (for greedy policy)
  appo=1./norm;
  *entropy=0.0;
  for(i=0;i<NX;i++){
    for(j=0;j<NY;j++){
      newpos = i*NY+j;
      for(u=0;u<Nactions+1;u++){
        p[(Nactions+1)*newpos+u] = p_copy[(Nactions+1)*newpos+u]*appo;
        pp=p[(Nactions+1)*newpos+u];
        //Entropy of the joint belief
        if(pp>0) *entropy-=pp*log(pp);
      }
    }
  }

  free(p_copy);

  //action marginal belief
  for(u=0;u<Nactions+1;u++)
      mu[u] = 0.;

  //mp = belief_marginal_rS
  *dist=0.0;
  for(i=0;i<NX;i++){
    for(j=0;j<NY;j++){
      newpos = i*NY+j;
      mp[newpos] = 0.;
      for(u=0;u<Nactions+1;u++){
          mp[newpos] += p[(Nactions+1)*newpos+u];
          mu[u] += p[(Nactions+1)*newpos+u];
      }
          
      dist_x = abs(i-ax);
      dist_y = abs(j-ay);
#ifdef periodic_BC
      dist_x = min(dist_x,NX-dist_x);
      dist_y = min(dist_y,NY-dist_y);
#endif
      *dist+=(dist_x+dist_y)*mp[newpos];
      pp=mp[newpos];
      //Entropy of the marginal belief
//      if(pp>0) *entropy-=pp*log(pp);

    }
  }

  *entropy/=log(2);

  return norm;

}





//Update belief and compute useful quantities
double BayesUpdate_measure(int iag, int ax, int ay, double *p, double *mp, double *mu, double **lk,int nh, double *entropy, double *dist){
  double norm,appo,pp;
  int i,j,s, newpos, dist_x, dist_y;
  double *p_copy, *a;

  p_copy = (double *) calloc(NS*(Nactions+1), sizeof(double));
  norm   = 0.;

// b'(x,s) = L(h|x,x_a') b(x,s)
  for(s=0;s<Nactions+1;s++){
      for(i=0;i<NX;i++){
    	  dist_x = ax-i;
#ifdef periodic_BC
    	  if(dist_x > NX/2) dist_x-= NX;
    	  else if (dist_x <-NX/2) dist_x+= NX;
#endif
          for(j=0;j<NY;j++){
              dist_y = ay-j;
#ifdef periodic_BC
    	      if(dist_y > NY/2) dist_y-= NY;
    	      else if (dist_y <-NY/2) dist_y+= NY;
#endif
              newpos=i*NY+j;
              appo = lk[nh][(NX+dist_x)*NTY+(NY+dist_y)]*p[(Nactions+1)*newpos+s];
              p_copy[(Nactions+1)*newpos+s] = appo;
              norm+=appo;
    	  }
     }
  }

  //Normalize belief and compute its entropy (for infotaxis) and Manhattan distance (for greedy policy)
  appo=1./norm;
  *entropy=0.0;
  for(i=0;i<NX;i++){
    for(j=0;j<NY;j++){
      newpos = i*NY+j;
      for(s=0;s<Nactions+1;s++){
        p[(Nactions+1)*newpos+s] = p_copy[(Nactions+1)*newpos+s]*appo;
        pp=p[(Nactions+1)*newpos+s];
        //Entropy of the joint belief
        if(pp>0) *entropy-=pp*log(pp);
      }
    }
  }

  free(p_copy);

  //action marginal belief
  for(s=0;s<Nactions+1;s++)
      mu[s] = 0.;

  //mp = belief_marginal_rS
  *dist=0.0;
  for(i=0;i<NX;i++){
    for(j=0;j<NY;j++){
      newpos = i*NY+j;
      mp[newpos] = 0.;
      for(s=0;s<Nactions+1;s++){
          mp[newpos] += p[(Nactions+1)*newpos+s];
          mu[s] += p[(Nactions+1)*newpos+s];
      }
          
      dist_x = abs(i-ax);
      dist_y = abs(j-ay);
#ifdef periodic_BC
      dist_x = min(dist_x,NX-dist_x);
      dist_y = min(dist_y,NY-dist_y);
#endif
      *dist+=(dist_x+dist_y)*mp[newpos];
      //Entropy of the marginal belief
      //pp=mp[newpos];
//      if(pp>0) *entropy-=pp*log(pp);
    }
  }

  *entropy/=log(2);

  return norm;

}
