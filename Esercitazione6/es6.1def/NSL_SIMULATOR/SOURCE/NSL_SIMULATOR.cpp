/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <iostream>
#include "system.h"

using namespace std;

int main (int argc, char *argv[]){

  int nconf = 1;
  System SYS;
  SYS.initialize();
  //SYS.initialize_properties(); only for the first plot
  //equilibration steps:
  //choose a longer equilibration for RESTART 0
  //and a shorter one for RESTART 1
  int n_eq; //number of equilibration steps
  if(SYS.get_restart()){
    n_eq = 2000; //shorter re-equilibration (every T changement)
  }else{
    n_eq = 10000; //longer initial equilibration
  }
  for(int i = 0;i < n_eq;i++){
    SYS.step();
   // SYS.measure(); //only to monitor magnetization_steps.dat and energy_steps.dat during equilibration the file will contain at first this part (eq + production)
  }
  SYS.initialize_properties();
  SYS.block_reset(0);

  for(int i=0; i < SYS.get_nbl(); i++){ //loop over blocks
    for(int j=0; j < SYS.get_nsteps(); j++){ //loop over steps in a block
      SYS.step();
      SYS.measure();
      //if(j%50 == 0){ //decomment if you want to look the dynamics on Ovito
      //  SYS.write_XYZ(nconf); //Write actual configuration in XYZ format //Commented to avoid "filesystem full"! 
      //  nconf++; //switch to write the next configuration
     // } decomment if you want to look the dynamics on Ovito
    }
    SYS.averages(i+1); //data blocking
    SYS.block_reset(i+1); //clean for re-run
  }
  SYS.finalize();

  return 0;
}

/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/
