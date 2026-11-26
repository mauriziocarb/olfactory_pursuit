//Initialize source position reading it from input file
void place_source(vec2d rS){
    double r;
    int i;
    
    source.rS.x=rS.x;// NX/2+10;  //
    source.rS.y=rS.y; //NY/2-20;  //

    r = drand48();
//    if (r<source.para.eps)
	    i = (int) (drand48()*Nactions);
  //  else
//	    i = Nactions;

    source.actionS = min(Nactions-1,i); //0; //

}


void shuffle(probmap *array, size_t n) {    
	probmap t;
        size_t i,j;

    if (n > 1) {
        for (i = n - 1; i > 0; i--) {
            j = (unsigned int) (drand48()*(i+1));
            t = array[j];
            array[j] = array[i];
            array[i] = t;
        }
    }
}

int compare(const void *a, const void *b) {
	probmap *A = (probmap *)a;
	probmap *B = (probmap *)b;
	return (A->p > B->p) - (A->p < B->p);
}

void sample_source(double* p){
    double r,cum, *state_array;
    probmap *ps;
    int k,j,i,Nsize=NS*(Nactions+1),is,Nsamples=20000;
    string fname;

    ps = (probmap *) malloc(sizeof(probmap)*Nsize);
    state_array = (double *) malloc(sizeof(double)*Nsamples*3);

    for(k=0;k<Nsize;k++){
	    ps[k].p = p[k];
	    ps[k].i = k;
    }

    shuffle(ps, Nsize);
    qsort(ps, Nsize, sizeof(probmap), compare);
   
//sort p -> ps
    for(i=0;i<Nsamples;i++){

    cum=0.;
    k = 0;
    r = drand48();
    while(cum<r){
        cum+=ps[k].p;
	k+=1;
    }
    k-=1;
    k = ps[k].i;

    source.rS.x = k/(NY*(Nactions+1));
    source.rS.y = k/(Nactions+1)-source.rS.x*NY;
    source.actionS = k - (Nactions+1)*(source.rS.x*NY + source.rS.y);

    state_array[3*i+0] = source.rS.x;
    state_array[3*i+1] = source.rS.y;
    state_array[3*i+2] = source.actionS;

    }

    fname="test_init_sorted.bin" ;
    Save_binary_double(fname,state_array,Nsamples*3);
    free(state_array);

    //assert(source.actionS==Nactions);

    free(ps);

    //exit(1);

}






//Place source or agent drawing it from likelihood
vec2d place_from_lk(double* p, int ax, int ay, bool check){

    vec2d pos;
    double r,cum;
    int k,dx,dy;

    pos.x = ax;
    pos.y = ay;
    dx = abs(pos.x-ax); dx = min(dx,NX-dx);
    dy = abs(pos.y-ay); dy = min(dy,NY-dy);
    while (check and ((pow(dx,2)+pow(dy,2)) < 2.1)){

	    cum=0.;
	    k=(int) NS*drand48();
	    k = min(k,NS-1);

	    r = drand48();
	    //printf("test 2 %f %d\n", r, NS);
	    while(cum<r){
		cum+=p[k];
		k++;
		k = k%NS;
	    }
	    k--;
	    k = (NS+k)%NS;

	    pos.x = k/NY;
	    pos.y = k - NY*pos.x;
    
	    dx = abs(pos.x-ax); dx = min(dx,NX-dx);
    	    dy = abs(pos.y-ay); dy = min(dy,NY-dy);

    }
    return pos;
}


//Mean hit rate given by stochastic model of the environment
double MeanHitRate(model_type M,int sx,int sy,int ax,int ay){
  double fac,dx,dy,d,dt=1.0;

  //ss=M.Wind/(2*M.Diff);
  fac=1./log(M.Lambda/M.Radius);
  
  dx=abs(ax-sx)*DX;
  dy=abs(ay-sy)*DX;
#ifdef periodic_BC
  dx = min(dx,NX-dx);
  dy = min(dy,NY-dy);
#endif
  d=sqrt(dx*dx+dy*dy);

  if(d>0)
    return dt*M.Rate*fac*gsl_sf_bessel_K0(d/M.Lambda); // * exp(-ss*dx); //Wind in negative x direction. Periodic with wind: broken.
  else{
    //printf("Hit rate not defined on the source!\n");
    return 1e8;//dt*M.Rate*fac*gsl_sf_bessel_K0(d/M.Lambda)*exp(-ss*dx); //Wind in negative x direction. Periodic with wind: broken.
    //exit(1);
  }
  
  return 0;
}


//Function to print the concentration field
void compute_concentration(double *conc){
    int i,j;
    double d,dx,dy;

    for(i=0;i<NX;i++){
        for(j=0;j<NY;j++){
            dx=(i-source.rS.x)*DX;
            dy=(j-source.rS.y)*DX;
            d=sqrt(dx*dx+dy*dy);
        if(d > 0)
    	    conc[i*NY+j] = MeanHitRate(source.para,source.rS.x,source.rS.y, i, j);
        else
    	    conc[i*NY+j]=0.;
        }
    }
}

//Routine to move source in a random walk
void move_source(){
    int a, aa;

    a = source.actionS;

    //Update source position
    source.rS.x += step[a].x;
    source.rS.y += step[a].y;
    
#ifdef periodic_BC
	source.rS.x = (source.rS.x+NX)%NX;
	source.rS.y = (source.rS.y+NY)%NY;
#else
	if (source.rS.x<0 || source.rS.x>NX-1 || source.rS.y>NY-1 || source.rS.y<0){
            a=Nactions;
            source.rS.x = min(max(source.rS.x,0),NX-1);
            source.rS.y = min(max(source.rS.y,0),NY-1);
    }
#endif

    //PRW
    if(a==Nactions){
        if(drand48()<=source.para.eps) a=(int) (drand48()*Nactions);
    } 
    else{
        if(drand48()>source.para.eps) a=Nactions;
        else{
            if(drand48()<=source.para.alpha) a=(int) (drand48()*Nactions);
        }
	
	    //NEVERSTOP
        /*if(drand48()>source.para.eps){
		aa = a;
		while(aa==a)  aa = (int) (drand48()*Nactions);
		a = aa;
	}*/
	
    }

#ifdef reflective_BC
    //Go away from border
	if (source.rS.x==NX-1){
	    if(a==0) a=1;
	} else if (source.rS.x==0){
	    if(a==1) a=0;
	}
	if (source.rS.y==NY-1){
	    if(a==2) a=3;
	} else if (source.rS.y==0){
	    if(a==3) a=2;
	}
#endif	

    //NEVERSTOP
    /*if(a==Nactions){
	    printf("WARNING, target stops\n");
	    a = Nactions-1;
    }*/
	//Store move
    source.actionS = a;

}

//Generate hits using stochastic model of the environment --- used for tests
void generate_hits(int const T, int sx, int sy){
    double mean;
	int i,j,k,t;
	int nh;

	for(i=0;i<NX;i++){
    	for(j=0;j<NY;j++){
			k = i*NY + j;
//			if(k!=sx*NY+sy){
				mean=MeanHitRate(source.para,sx,sy,i,j);
				//for(t=0;t<T;t++){
					nh=rndPoisson(mean);
					nh=min(nh,Nhits-1);
					hits[T][k] = nh;
				//}
//			}
		}
	}
	return;
}
