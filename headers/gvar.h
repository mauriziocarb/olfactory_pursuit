/*  --------- Structures ---------- */

//Environment parameters
struct model_type{
  double Radius;
  double Rate,Wind,Lambda,Diff,eps,alpha;
};

//Position on the grid
struct vec2d{
  int x,y;
};

//Agent
struct agent_type{
  double weight;                   //Policy weight
  int MD0;                         //Initial Manhattan distance
  int vel;                       //Agent velocity
  int actionA;                     //Agent action
  vec2d rA;                        //Pos
  model_type para;                 //Model parameters
};

//Source
struct source_type{
  vec2d rS;                        //Position
  int actionS;                     //Source action
  model_type para;                 //Environment parameters
};

/* -------- Global Variables -------- */

int NS;                     //Lattice size for belief
int NTX,NTY,NTS;                   //Lattice size for likelihood
int DX;                            //Grid spacing
int Nactions=4,Nagents,ag_sz=1;    //Number of actions and of agents, size of the agent
int Nhits,tMax;                    //Max possible hits and max possible time 
int run_index;                     //To avoid overwriting files
int encounters,touch_border_count; //Number of agents encounters and times it touched the border
int different_weights;             //0=homogeneous, otherwise heterogenous policy weights
double **Likelihood;
double *belief;         //Shared belief and its first 2 moments  
double *prop_belief;
vec2d *step;                       //Moves
double ***transition_matrix, **p_inv;        //model transition matrix
source_type source;
agent_type *agent;
bool save_params,save_trajs,save_end,save_belief_info;

//Variables for hits from file part
int **hits;                        //Map of hits from file
double *emp_lk;                    //Empirical likelihood from time-averaged hits (no DNS)
vec2d given_rS,given_rA;           //Source position and agent position read from input file

//DNS simulations variables
bool dns_data;        
int c_thr,tOverlap;                         //Threshold on the number of detectable particles and time shift in dns data         
double dnsHits_snapshot[NX][NY],temp2D[NX][NY]; //Original dns data and temporary array
//double **dnsHits_snapshot,**temp2D; 
////for MDP
double *Qvalues;


//mau
double *avg_r, *avg_r2, *avg_r4;
double *source_IC;

struct probmap {
      double p;
      int i;
};


