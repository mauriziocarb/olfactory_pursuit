#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>

#define PI2 6.28318530717959




double gauss(void){
  double x,y,r,fac=0;
  while(fac==0){
    x=2.0*drand48()-1.0;
    y=2.0*drand48()-1.0;
    r=x*x+y*y;
    if(r<1.0 && r!=0.0){
      fac = sqrt(-2.0*log(r)/r);
      return x*fac;
    }
  }
}

int main(int argc, char *argv[]){
  double th,x[2];
  unsigned int h[9],hh[9][9];
  int ixo[2],ixoo[2];
  double t,dt,sdt,fac,tau;
  double D,v0;
  int i,k,is,iso,it;
  FILE *fout,*foutS;
  char fname[128];

  if(argc!=3){
    fprintf(stderr, "usage %s <taup> <Dr>\n",argv[0]);
    exit(1);
  }

  tau=atof(argv[1]);
  D=atof(argv[2]);
  sprintf(fname,"Tau%.3f-Dr%.3f.dat",tau,D);
  fout=fopen(fname,"w");
  sprintf(fname,"Tau%.3f-Dr%.3f.sym",tau,D);
  foutS=fopen(fname,"w");
  
  
  srand48(978123);

  for(i=0;i<9;i++){
    h[i]=0;
    for(k=0;k<9;k++){
      hh[i][k]=0;
    }
  }
  

  t=0;
  dt=0.01;
  v0=1.0;
  
  sdt=sqrt(2*D*dt);
  fac=dt/tau;

  th=x[0]=x[1]=0.0;
  ixo[0]=ixo[1]=0;

  
  for(i=0;i<100;i++){
    t+=dt;
    if(drand48()<fac)
      th=PI2*drand48();
    else
      th+=sdt*gauss();

    x[0]+=dt*v0*cos(th);
    x[1]+=dt*v0*sin(th);
  }
  ixoo[0]=ixo[0];
  ixoo[1]=ixo[1];
  ixo[0]=(int) x[0];
  ixo[1]=(int) x[1];
  
  for(it=0;it<5000000;it++){
  
  
    for(i=0;i<100;i++){
      t+=dt;
      if(drand48()<fac)
	th=PI2*drand48();
      else
	th+=sdt*gauss();
      
      x[0]+=dt*v0*cos(th);
      x[1]+=dt*v0*sin(th);
    }
    is=3*((int) x[0]-ixo[0]+1)+(int) x[1]-ixo[1]+1;
    iso=3*(ixo[0]-ixoo[0]+1)+ixo[1]-ixoo[1]+1;
    h[iso]++;
    hh[is][iso]++;
    

    ixoo[0]=ixo[0];
    ixoo[1]=ixo[1];
    ixo[0]=(int) x[0];
    ixo[1]=(int) x[1];
   
  }  
  

  double norm=0;
  for(k=0;k<9;k++)
    norm+=1.0*h[k];
  norm+=DBL_EPSILON;
  
	
  for(k=0;k<9;k++)
    fprintf(fout,"%g ",h[k]/norm);
  fprintf(fout,"\n\n");
  double s[9][9], m[9][9];

  for(i=0;i<9;i++){
    for(k=0;k<9;k++){
      s[i][k]=(double) hh[k][i]/((double) h[i]+DBL_EPSILON);
      m[i][k]=0.0;
      fprintf(fout,"%g ",(double) hh[k][i]/((double) h[i])+DBL_EPSILON);
    }
    fprintf(fout,"\n");
  }



	//Simmetrizzazione
	double pp[9];
	pp[4]=0.0;
	pp[0]=pp[2]=pp[6]=pp[8]=(h[0]+h[2]+h[6]+h[8])/(4.0*norm);
	pp[1]=pp[3]=pp[5]=pp[7]=(h[1]+h[3]+h[5]+h[7])/(4.0*norm);
	norm=0.0;
	for(k=0;k<9;k++)
	  norm+=pp[k];
	pp[4]=1.-norm;
	
	for(k=0;k<9;k++){
	  fprintf(foutS,"%g ",pp[k]);
	}
	  fprintf(foutS,"\n\n");

	m[0][0]=m[2][2]=m[6][6]=m[8][8]= (s[0][0]+s[2][2]+s[6][6]+s[8][8])/4.0;
	m[0][8]=m[8][0]=m[2][6]=m[6][2]= (s[0][8]+s[8][0]+s[2][6]+s[6][2])/4.0;
	m[0][1]=m[0][3]=m[2][1]=m[2][5]=m[6][3]=m[6][7]=m[8][5]=m[8][7]= (s[0][1]+s[0][3]+s[2][1]+s[2][5]+s[6][3]+s[6][7]+s[8][5]+s[8][7])/8.0;
	m[0][2]=m[0][6]=m[2][0]=m[2][8]=m[6][0]=m[6][8]=m[8][2]=m[8][6]= (s[0][2]+s[0][6]+s[2][0]+s[2][8]+s[6][0]+s[6][8]+s[8][2]+s[8][6])/8.0;
	m[0][5]=m[0][7]=m[2][3]=m[2][7]=m[6][1]=m[6][5]=m[8][1]=m[8][3]= (s[0][5]+s[0][7]+s[2][3]+s[2][7]+s[6][1]+s[6][5]+s[8][1]+s[8][3])/8.0;	  
	

	m[1][1]=m[3][3]=m[5][5]=m[7][7]= (s[1][1]+s[3][3]+s[5][5]+s[7][7])/4.0;
	m[1][0]=m[1][2]=m[3][0]=m[3][6]=m[5][2]=m[5][8]=m[7][6]=m[7][8]= (s[1][0]+s[1][2]+s[3][0]+s[3][6]+s[5][2]+s[5][8]+s[7][6]+s[7][8])/8.0;
	m[1][3]=m[1][5]=m[3][1]=m[3][7]=m[5][1]=m[5][7]=m[7][3]=m[7][5]= (s[1][3]+s[1][5]+s[3][1]+s[3][7]+s[5][1]+s[5][7]+s[7][3]+s[7][5])/8.0;
	m[1][6]=m[1][8]=m[3][2]=m[3][8]=m[5][0]=m[5][6]=m[7][0]=m[7][2]= (s[1][6]+s[1][8]+s[3][2]+s[3][8]+s[5][0]+s[5][6]+s[7][0]+s[7][2])/8.0;
	m[1][7]=m[7][1]=m[3][5]=m[5][3]= (s[1][7]+s[7][1]+s[3][5]+s[5][3])/4.0;

	m[4][0]=m[4][2]=m[4][6]=m[4][8]= (s[4][0]+s[4][2]+s[4][6]+s[4][8])/4.0;
	m[4][1]=m[4][3]=m[4][5]=m[4][7]= (s[4][1]+s[4][3]+s[4][5]+s[4][7])/4.0;
	
		
	for(i=0;i<9;i++){
	  pp[i]=0.0;
	  for(k=0;k<9;k++)
	    pp[i]+=m[i][k];
	}
	for(i=0;i<9;i++)
	  m[i][4]=1-pp[i];
		
	for(i=0;i<9;i++){
	  for(k=0;k<9;k++){
	    fprintf(foutS,"%g ",m[i][k]);
	  }
	  fprintf(foutS,"\n");
	}



  exit(1);
}  
