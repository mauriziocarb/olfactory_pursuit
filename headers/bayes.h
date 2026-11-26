//Renormalize belief with hole in ix,iy
double renormalize_belief(double *p, int ix,int iy, int actionA, int vel){
    int ii,jj,k,u,ax,ay;
    double norm,pfound;
    double *a;

    ax = (vel-1)*step[actionA].x;
    ay = (vel-1)*step[actionA].y;
//condition used when found criterion = Euclidean distance^2 < 2.1
    pfound = 0.;
    for(ii=-ag_sz-max(ax,0);ii<1+ag_sz-min(ax,0);ii++){
        for(jj=-ag_sz-max(ay,0);jj<1+ag_sz-min(ay,0);jj++){
            for(u=0;u<Nactions_src;u++){
#ifdef periodic_BC
                k = Nactions_src*(((ix+ii+NX)%NX)*NY+(iy+jj+NY)%NY)+u; //stato = x and u
#elif defined(reflective_BC)
                int i = ix+ii;
                if(i<0) i=-i; if(i>=NX) i=NX-1-(i-NX+1);
                int j = iy+jj;
                if(j<0) j=-j; if(j>=NY) j=NY-1-(j-NY+1);
                k = Nactions_src*(i*NY + j) + u;
#else
                k = Nactions_src*((min(max(ix+ii, 0),NX-1))*NY + min(max(iy+jj, 0),NY-1))+u;
#endif
                pfound += p[k];
                p[k] = 0.;
            }
        }
   }

   if(pfound>=1.){
      printf("warning we nullified the entire belief %e\n", pfound);
      //exit(17);
   } else {
      norm = 1.0/(1.0-pfound);
      for(a=p;a<p+NS*Nactions_src;++a) *a *= norm;
   }

   return pfound;

}

//input belief p, propagate and return pp
void propagate_belief(double *p, double *pp){
    int i,j,ii,jj,newpos,oldpos,s,u;
    double *a;

    for(a=pp;a<pp+Nactions_src*NS;++a) *a = 0.;

    //sum u P(s|u) *b(x-u,u) = b(x,s) // transition(old,new)
    for(u=0;u<Nactions_src;u++){  //ii,jj,u old state
      for(i=0;i<NX;i++){
#ifdef periodic_BC
        ii = (i-step_src[u].x+NX)%NX;
#endif
        for(j=0;j<NY;j++){
#ifdef periodic_BC
          jj = (j-step_src[u].y+NY)%NY;
#endif
          newpos=i*NY+j;
          oldpos=ii*NY+jj;
          for(s=0;s<Nactions_src;s++)
            pp[Nactions_src*newpos + s] += transition_matrix[u][s]*p[Nactions_src*oldpos + u]; 
        }
      }
    }
}

double BayesUpdate_measure(int iag, int ax, int ay, double *p, double **lk,int nh, double *entropy, double *dist){

  double norm,appo,pp;
  int i,j,s, newpos, dist_x, dist_y;
  double *p_copy;

  p_copy = (double *) calloc(NS*Nactions_src, sizeof(double));
  norm   = 0.;

// b'(x,s) = L(h|x,x_a') b(x,s)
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
      newpos = i*NY+j;
      for(s=0;s<Nactions_src;s++){
          appo = lk[nh][(NX+dist_x)*NTY+(NY+dist_y)]*p[Nactions_src*newpos+s];
          p_copy[Nactions_src*newpos+s] = appo;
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
      for(s=0;s<Nactions_src;s++){
        p[Nactions_src*newpos+s] = p_copy[Nactions_src*newpos+s]*appo;
        pp=p[Nactions_src*newpos+s];
        //Entropy of the joint belief
        if(pp>0) *entropy-=pp*log(pp);
      }
    }
  }
  *entropy/=log(2);

  free(p_copy);

  *dist=0.0;
  for(i=0;i<NX;i++){
    for(j=0;j<NY;j++){
      newpos = i*NY+j;
      dist_x = abs(i-ax);
      dist_y = abs(j-ay);
#ifdef periodic_BC
      dist_x = min(dist_x,NX-dist_x);
      dist_y = min(dist_y,NY-dist_y);
#endif
      for(s=0;s<Nactions_src;s++) *dist+=(dist_x+dist_y)*p[Nactions_src*newpos+s];
    }
  }

  return norm;

}
