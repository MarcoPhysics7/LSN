/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <cmath>
#include <cstdlib>
#include <string>
#include "system.h"

using namespace std;
using namespace arma;

void System :: step(){ // Perform a simulation step
  if(_sim_type == 0) this->Verlet();  // Perform a MD step
  else for(int i=0; i<_npart; i++) this->move(int(_rnd.Rannyu()*_npart)); // Perform a MC step on a randomly choosen particle
  _nattempts += _npart; //update number of attempts performed on the system
  return;
}

void System :: Verlet(){
  double xnew, ynew, znew;
  for(int i=0; i<_npart; i++){ //Force acting on particle i
    _fx(i) = this->Force(i,0);
    _fy(i) = this->Force(i,1);
    _fz(i) = this->Force(i,2);
  }
  for(int i=0; i<_npart; i++){ //Verlet integration scheme
    xnew = this->pbc( 2.0 * _particle(i).getposition(0,true) - _particle(i).getposition(0,false) + _fx(i) * pow(_delta,2), 0);
    ynew = this->pbc( 2.0 * _particle(i).getposition(1,true) - _particle(i).getposition(1,false) + _fy(i) * pow(_delta,2), 1);
    znew = this->pbc( 2.0 * _particle(i).getposition(2,true) - _particle(i).getposition(2,false) + _fz(i) * pow(_delta,2), 2);
    _particle(i).setvelocity(0, this->pbc(xnew - _particle(i).getposition(0,false), 0)/(2.0 * _delta));
    _particle(i).setvelocity(1, this->pbc(ynew - _particle(i).getposition(1,false), 1)/(2.0 * _delta));
    _particle(i).setvelocity(2, this->pbc(znew - _particle(i).getposition(2,false), 2)/(2.0 * _delta));
    _particle(i).acceptmove(); // xold = xnew
    _particle(i).setposition(0, xnew);
    _particle(i).setposition(1, ynew);
    _particle(i).setposition(2, znew);
  }
  _naccepted += _npart;
  return;
}

double System :: Force(int i, int dim){ //computes the force for each particle with a r_cut distance cutoff
  double f=0.0, dr;
  vec distance;
  distance.resize(_ndim);
  for (int j=0; j<_npart; j++){
    if(i != j){
      distance(0) = this->pbc( _particle(i).getposition(0,true) - _particle(j).getposition(0,true), 0);
      distance(1) = this->pbc( _particle(i).getposition(1,true) - _particle(j).getposition(1,true), 1);
      distance(2) = this->pbc( _particle(i).getposition(2,true) - _particle(j).getposition(2,true), 2);
      dr = sqrt( dot(distance,distance) );
      if(dr < _r_cut){
        f += distance(dim) * (48.0/pow(dr,14) - 24.0/pow(dr,8));
      }
    }
  }
  return f;
}

void System :: move(int i){ // Propose a MC move for particle i
  if(_sim_type == 3){ //Gibbs sampler for Ising, FIXED IN EXERCISE 6.1
    int s_left = _particle(this->pbc(i-1)).getspin();
    int s_right = _particle(this->pbc(i+1)).getspin();
    double p_up = 1.0 / (1.0 + exp(-2.0 * _beta * (_J * (s_left+s_right) + _H))); //Gibbs conditional probability
    //deiciding the move
    if(_rnd.Rannyu() < p_up) _particle(i).setspin(+1);
    else                     _particle(i).setspin(-1);

    _naccepted++; //always accepted
  } else {           // M(RT)^2
    if(_sim_type == 1){       // LJ system
      vec shift(_ndim);       // Will store the proposed translation
      for(int j=0; j<_ndim; j++){
        shift(j) = _rnd.Rannyu(-1.0,1.0) * _delta; // uniform distribution in [-_delta;_delta)
      }
      _particle(i).translate(shift, _side);  //Call the function Particle::translate
      if(this->metro(i)){ //Metropolis acceptance evaluation
        _particle(i).acceptmove();
        _naccepted++;
      } else _particle(i).moveback(); //If translation is rejected, restore the old configuration
    } else {                  // Ising 1D
      if(this->metro(i)){     //Metropolis acceptance evaluation for a spin flip involving spin i
        _particle(i).flip();  //If accepted, the spin i is flipped
        _naccepted++;
      }
    }
  }
  return;
}

bool System :: metro(int i){ // Metropolis algorithm implementation
  bool decision = false;
  double delta_E, acceptance;
  if(_sim_type == 1) delta_E = this->Boltzmann(i,true) - this->Boltzmann(i,false);
  else delta_E = 2.0 * _particle(i).getspin() * 
                 ( _J * (_particle(this->pbc(i-1)).getspin() + _particle(this->pbc(i+1)).getspin() ) + _H );
  acceptance = exp(-_beta*delta_E);
  if(_rnd.Rannyu() < acceptance ) decision = true; //Metropolis acceptance step
  return decision;
}

double System :: Boltzmann(int i, bool xnew){ //computes the potential energy of a fixed configuration, needed for metropolis algorithm
  double energy_i=0.0;
  double dx, dy, dz, dr;
  for (int j=0; j<_npart; j++){
    if(j != i){
      dx = this->pbc(_particle(i).getposition(0,xnew) - _particle(j).getposition(0,1), 0);
      dy = this->pbc(_particle(i).getposition(1,xnew) - _particle(j).getposition(1,1), 1);
      dz = this->pbc(_particle(i).getposition(2,xnew) - _particle(j).getposition(2,1), 2);
      dr = dx*dx + dy*dy + dz*dz;
      dr = sqrt(dr);
      if(dr < _r_cut){
        energy_i += 1.0/pow(dr,12) - 1.0/pow(dr,6);
      }
    }
  }
  return 4.0 * energy_i;
}

double System :: pbc(double position, int i){ // Enforce periodic boundary conditions in a cubis box of side _side
  return position - _side(i) * rint(position / _side(i));
}

int System :: pbc(int i){ // Enforce periodic boundary conditions for spins
  if(i >= _npart) i = i - _npart;
  else if(i < 0)  i = i + _npart;
  return i;
} 

void System :: initialize(){ // Initialize the System object according to the content of the input files in the ../INPUT/ directory

  int p1, p2; // Read from ../INPUT/Primes a pair of numbers to be used to initialize the RNG
  ifstream Primes("../INPUT/Primes");
  Primes >> p1 >> p2 ;
  Primes.close();
  int seed[4]; // Read the seed of the RNG
  ifstream Seed("../INPUT/seed.in");
  Seed >> seed[0] >> seed[1] >> seed[2] >> seed[3];
  _rnd.SetRandom(seed,p1,p2);

  ofstream couta("../OUTPUT/acceptance.dat"); // Set the heading line in file ../OUTPUT/acceptance.dat
  couta << "#   N_BLOCK:  ACCEPTANCE:" << endl;
  couta.close();

  ifstream input("../INPUT/input.dat"); // Start reading ../INPUT/input.dat
  ofstream coutf;
  coutf.open("../OUTPUT/output.dat");
  string property;
  double delta;
  while ( !input.eof() ){
    input >> property;
    if( property == "SIMULATION_TYPE" ){
      input >> _sim_type;
      if(_sim_type > 1){
        input >> _J;
        input >> _H;
      }
      if(_sim_type > 3){
        cerr << "PROBLEM: unknown simulation type" << endl;
        exit(EXIT_FAILURE);
      }
      if(_sim_type == 0)      coutf << "LJ MOLECULAR DYNAMICS (NVE) SIMULATION"  << endl;
      else if(_sim_type == 1) coutf << "LJ MONTE CARLO (NVT) SIMULATION"         << endl;
      else if(_sim_type == 2) coutf << "ISING 1D MONTE CARLO (MRT^2) SIMULATION" << endl;
      else if(_sim_type == 3) coutf << "ISING 1D MONTE CARLO (GIBBS) SIMULATION" << endl;
    } else if( property == "RESTART" ){
      input >> _restart;
    } else if( property == "TEMP" ){
      input >> _temp;
      _beta = 1.0/_temp;
      coutf << "TEMPERATURE= " << _temp << endl;
    } else if( property == "NPART" ){
      input >> _npart;
      _fx.resize(_npart);
      _fy.resize(_npart);
      _fz.resize(_npart);
      _particle.set_size(_npart);
      for(int i=0; i<_npart; i++){ 
        _particle(i).initialize();
        if(_rnd.Rannyu() > 0.5) _particle(i).flip(); // to randomize the spin configuration
      }
      coutf << "NPART= " << _npart << endl;
    } else if( property == "RHO" ){
      input >> _rho;
      _volume = _npart/_rho;
      _side.resize(_ndim);
      _halfside.resize(_ndim);
      double side = pow(_volume, 1.0/3.0);
      for(int i=0; i<_ndim; i++) _side(i) = side;
      _halfside=0.5*_side;
      coutf << "SIDE= ";
      for(int i=0; i<_ndim; i++){
        coutf << setw(12) << _side[i];
      }
      coutf << endl;
    } else if( property == "R_CUT" ){ //potential energy distance cutoff
      input >> _r_cut;
      coutf << "R_CUT= " << _r_cut << endl;
    } else if( property == "DELTA" ){ //time step used in Verlet algorithm
      input >> delta;
      coutf << "DELTA= " << delta << endl;
      _delta = delta;
    } else if( property == "NBLOCKS" ){ //number of blocks used for data blocking
      input >> _nblocks;
      coutf << "NBLOCKS= " << _nblocks << endl;
    } else if( property == "NSTEPS" ){ //number of steps in each block
      input >> _nsteps;
      coutf << "NSTEPS= " << _nsteps << endl;
    } else if( property == "ENDINPUT" ){
      coutf << "Reading input completed!" << endl;
      break;
    } else cerr << "PROBLEM: unknown input" << endl;
  }
  input.close();
  //coherence with the 4.2 initialization fcc/2
  //if(_sim_type == 0 && !_restart){
  //  this->read_fcc_half_box();
  //}else{
  
  //}
  if((_sim_type == 0 || _sim_type == 1) && !_restart){ //exercise 7
    this->read_fcc();
  }else{
    this->read_configuration();
  }
  if(_sim_type==0) this->initialize_velocities(); //used only for Molecular Dynamics
  coutf << "System initialized!" << endl;
  coutf.close();
  return;
}

void System :: initialize_velocities(){
  double xold, yold, zold;
  if(_restart){ //only for RESTART 1
    ifstream cinf;
    cinf.open("../INPUT/CONFIG/conf-1.xyz");
    if(cinf.is_open()){
      string comment;
      string particle;
      int ncoord;
      cinf >> ncoord;
      if (ncoord != _npart){
        cerr << "PROBLEM: conflicting number of coordinates in input.dat & config.xyz not match!" << endl;
        exit(EXIT_FAILURE);
      }
      cinf >> comment;
      for(int i=0; i<_npart; i++){
        cinf >> particle >> xold >> yold >> zold; // units of coordinates in conf.xyz is _side
        _particle(i).setpositold(0, this->pbc(_side(0)*xold, 0));
        _particle(i).setpositold(1, this->pbc(_side(1)*yold, 1));
        _particle(i).setpositold(2, this->pbc(_side(2)*zold, 2));
      }
    } else cerr << "PROBLEM: Unable to open INPUT file conf-1.xyz"<< endl;
    cinf.close();
  } else { // TO BE TEMPORARILY CHANGED IN EXERCISE 4.2, occurs only for RESTART 0, gaussian restored for EXERISE 7
    vec vx(_npart), vy(_npart), vz(_npart); 
    vec sumv(_ndim);
    sumv.zeros();
    for (int i=0; i<_npart; i++){
      vx(i) = _rnd.Gauss(0.,sqrt(_temp));
      vy(i) = _rnd.Gauss(0.,sqrt(_temp));
      vz(i) = _rnd.Gauss(0.,sqrt(_temp));
      sumv(0) += vx(i);
      sumv(1) += vy(i);
      sumv(2) += vz(i);
      //vec vx(_npart), vy(_npart), vz(_npart);
      //double v0 = sqrt(3.0*_temp); //velocità delta(v-v0)

      //inizializzo le velocità a zero per poi inizializzarle a delta
     // for(int i = 0;i < _npart;i++){
      //  _particle(i).setvelocity(0,0.0);
      //  _particle(i).setvelocity(1,0.0);
      //  _particle(i).setvelocity(2,0.0);
      }

      //delta(v-v0) initialization (remember that occurs for RESTART 0)
      //for(int i = 0;i<_npart;i += 2){ //iterates on couples
        //choose a random direction on the sphere
       // double theta = acos(1.0 - 2.0*_rnd.Rannyu());
       // double phi = 2.0 * M_PI * _rnd.Rannyu();
        
       // double vx_i = v0*sin(theta)*cos(phi);
       // double vy_i = v0*sin(theta)*sin(phi);
       // double vz_i = v0*cos(theta);
        //assignes the velocities with opposite sign
      //  vx(i) = vx_i;
       // vy(i) = vy_i;
       // vz(i) = vz_i;
       // vx(i+1) = -vx_i;
       // vy(i+1) = -vy_i;
       // vz(i+1) = -vz_i;
     // }
      //initializing deltalike velocities
     // for(int i = 0;i<_npart;i++){
      //  _particle(i).setvelocity(0,vx(i));
      //  _particle(i).setvelocity(1,vy(i));
       // _particle(i).setvelocity(2,vz(i));
     // }
    for (int idim=0; idim<_ndim; idim++) sumv(idim) = sumv(idim)/double(_npart); //decomment all this block for velocties MB initialization
    double sumv2 = 0.0, scalef;
    for (int i=0; i<_npart; i++){
      vx(i) = vx(i) - sumv(0);
      vy(i) = vy(i) - sumv(1);
      vz(i) = vz(i) - sumv(2);
      sumv2 += vx(i) * vx(i) + vy(i) * vy(i) + vz(i) * vz(i);
    }
    sumv2 /= double(_npart);
    scalef = sqrt(3.0 * _temp / sumv2);   // velocity scale factor, due to shifting to zero the mass center velocity
    for (int i=0; i<_npart; i++){
      _particle(i).setvelocity(0, vx(i)*scalef);
      _particle(i).setvelocity(1, vy(i)*scalef);
      _particle(i).setvelocity(2, vz(i)*scalef);
    }
    //build the old position for the Verlet algorithm
    for (int i=0; i<_npart; i++){
      xold = this->pbc( _particle(i).getposition(0,true) - _particle(i).getvelocity(0)*_delta, 0);
      yold = this->pbc( _particle(i).getposition(1,true) - _particle(i).getvelocity(1)*_delta, 1);
      zold = this->pbc( _particle(i).getposition(2,true) - _particle(i).getvelocity(2)*_delta, 2);
      _particle(i).setpositold(0, xold);
      _particle(i).setpositold(1, yold);
      _particle(i).setpositold(2, zold);
    }
  }
  return;
}

void System :: initialize_properties(){ // Initialize data members used for measurement of properties from properties.dat to files in OUTPUT

  string property;
  int index_property = 0;
  _nprop = 0; //number of measured properties, used at the end of the function

  _measure_penergy  = false; //Defining which properties will be measured
  _measure_kenergy  = false;
  _measure_tenergy  = false;
  _measure_pressure = false;
  _measure_gofr     = false;
  _measure_magnet   = false;
  _measure_cv       = false;
  _measure_chi      = false;
  _measure_pofv     = false;
  _instant_step     = 0;

  ifstream input("../INPUT/properties.dat"); //reading properties to be measured in the simulation
  if (input.is_open()){
    while ( !input.eof() ){ //initializing the heading of OUTPUTs file 
      input >> property;
      if( property == "POTENTIAL_ENERGY" ){
        ofstream coutp("../OUTPUT/potential_energy.dat");
        coutp << "#     BLOCK:  ACTUAL_PE:     PE_AVE:      ERROR:" << endl;
        coutp.close();
        ofstream couti("../OUTPUT/instantaneous_potential_energy.dat"); //7.2 instantaneous pot. en.
        couti << " STEP:     U/N:" << endl;
        couti.close();
        _nprop++;
        _index_penergy = index_property;
        _measure_penergy = true;
        index_property++;
        _vtail = 8.0*M_PI*_rho*( 1.0/(9.0*pow(_r_cut,9)) - 1.0/(3.0*pow(_r_cut,3)) ); // FIXED IN EXERCISE 7.1
      } else if( property == "KINETIC_ENERGY" ){
        ofstream coutk("../OUTPUT/kinetic_energy.dat");
        coutk << "#     BLOCK:   ACTUAL_KE:    KE_AVE:      ERROR:" << endl;
        coutk.close();
        _nprop++;
        _measure_kenergy = true;
        _index_kenergy = index_property;
        index_property++;
      } else if( property == "TOTAL_ENERGY" ){
        ofstream coutt("../OUTPUT/total_energy.dat");
        coutt << "#     BLOCK:   ACTUAL_TE:    TE_AVE:      ERROR:" << endl;
        coutt.close();
        _nprop++;
        _measure_tenergy = true;
        _index_tenergy = index_property;
        index_property++;
      } else if( property == "TEMPERATURE" ){
        ofstream coutte("../OUTPUT/temperature.dat");
        coutte << "#     BLOCK:   ACTUAL_T:     T_AVE:       ERROR:" << endl;
        coutte.close();
        _nprop++;
        _measure_temp = true;
        _index_temp = index_property;
        index_property++;
      } else if( property == "PRESSURE" ){
        ofstream coutpr("../OUTPUT/pressure.dat");
        coutpr << "#     BLOCK:   ACTUAL_P:     P_AVE:       ERROR:" << endl;
        coutpr.close();
        _nprop++;
        _measure_pressure = true;
        _index_pressure = index_property;
        index_property++;
        _ptail = 32.0*M_PI*_rho*( 1.0/(9.0*pow(_r_cut,9)) - 1.0/(6.0*pow(_r_cut,3)) ); // FIXED IN EXERCISE 7.1
      } else if( property == "GOFR" ){
        ofstream coutgr("../OUTPUT/gofr.dat");
        coutgr << "# BLOCK:     DISTANCE:     BLOCK_AVE:     PROG_AVE:        ERROR:" << endl;
        coutgr.close();
        ofstream coutgrf("../OUTPUT/gofr_final.dat");
        coutgrf << "#DISTANCE:     GOFR_AVE:     ERROR:" << endl;
        coutgrf.close();
        input>>_n_bins;
        _nprop+=_n_bins;
        _bin_size = (_halfside.min() )/(double)_n_bins;
        _measure_gofr = true;
        _index_gofr = index_property;
        index_property+= _n_bins;
      } else if( property == "POFV" ){
        if(_sim_type > 0){
          cerr << "PROBLEM: DOES NOT MAKE SENSE COMPUTING POFV FOR MC" << endl;
          exit(EXIT_FAILURE);
        }
        ofstream coutpv("../OUTPUT/pofv.dat");
        coutpv << "# BLOCK:     BIN_CENTER:     BLOCK_AVE:     PROG_AVE:       ERROR:" << endl; //modificato in 4.1
        coutpv.close();
        input>>_n_bins_v;
        _nprop += _n_bins_v;
        double vmax = 4.0*sqrt(_temp); // 4.1 cutoff velocity interval on which the pofv histogram is built
        _bin_size_v = vmax/(double)_n_bins_v; // 4.1 define the bin size for pofv histogram
        _measure_pofv = true;
        _index_pofv = index_property;
        index_property += _n_bins_v;
      } else if( property == "MAGNETIZATION" ){
        ofstream coutpr("../OUTPUT/magnetization.dat");
        coutpr << "#     BLOCK:   ACTUAL_M:     M_AVE:       ERROR:" << endl;
        coutpr.close();
        _nprop++;
        _measure_magnet = true;
        _index_magnet = index_property;
        index_property++;
      } else if( property == "SPECIFIC_HEAT" ){ //6.1
        ofstream coutpr("../OUTPUT/specific_heat.dat");
        coutpr << "#     BLOCK:   ACTUAL_CV:    CV_AVE:      ERROR:" << endl;
        coutpr.close();
        _nprop += 2;
        _measure_cv = true;
        _index_cv = index_property;
        index_property++;
        _index_H2 = index_property;
        index_property++;
      } else if( property == "SUSCEPTIBILITY" ){
        ofstream coutpr("../OUTPUT/susceptibility.dat");
        coutpr << "#     BLOCK:   ACTUAL_X:     X_AVE:       ERROR:" << endl;
        coutpr.close();
        _nprop++;
        _measure_chi = true;
        _index_chi = index_property;
        index_property++;
      } else if( property == "ENDPROPERTIES" ){
        ofstream coutf;
        coutf.open("../OUTPUT/output.dat",ios::app);
        coutf << "Reading properties completed!" << endl;
        coutf.close();
        break;
      } else cerr << "PROBLEM: unknown property" << endl;
    }
    input.close();
  } else cerr << "PROBLEM: Unable to open properties.dat" << endl;

  // according to the number of properties, resize the vectors _measurement,_average,_block_av,_global_av,_global_av2
  _measurement.resize(_nprop);
  _average.resize(_nprop);
  _block_av.resize(_nprop);
  _global_av.resize(_nprop);
  _global_av2.resize(_nprop);
  _average.zeros();
  _global_av.zeros();
  _global_av2.zeros();
  _nattempts = 0;
  _naccepted = 0;
  return;
}

void System :: finalize(){ //Writes final spin and position configurations in OUTPUT/CONFIG/ and shoutouts Simulation completed
  this->write_configuration();
  _rnd.SaveSeed();
  ofstream coutf;
  coutf.open("../OUTPUT/output.dat",ios::app);
  coutf << "Simulation completed!" << endl;
  coutf.close();
  return;
}

// Write final configurations as .xyz files in the directory ../OUTPUT/CONFIG/
void System :: write_configuration(){
  ofstream coutf;
  if(_sim_type < 2){
    coutf.open("../OUTPUT/CONFIG/config.xyz");
    if(coutf.is_open()){
      coutf << _npart << endl;
      coutf << "#Comment!" << endl;
      for(int i=0; i<_npart; i++){
        coutf << "LJ" << "  " 
              << setprecision(17) << _particle(i).getposition(0,true)/_side(0) << "   " // x
              << setprecision(17) << _particle(i).getposition(1,true)/_side(1) << "   " // y
              << setprecision(17) << _particle(i).getposition(2,true)/_side(2) << endl; // z
      }
    } else cerr << "PROBLEM: Unable to open config.xyz" << endl;
    coutf.close();
    coutf.open("../OUTPUT/CONFIG/conf-1.xyz");
    if(coutf.is_open()){
      coutf << _npart << endl;
      coutf << "#Comment!" << endl;
      for(int i=0; i<_npart; i++){
        coutf << "LJ" << "  "
              << setprecision(17) << _particle(i).getposition(0,false)/_side(0) << "   " // x
              << setprecision(17) << _particle(i).getposition(1,false)/_side(1) << "   " // y
              << setprecision(17) << _particle(i).getposition(2,false)/_side(2) << endl; // z
      }
    } else cerr << "PROBLEM: Unable to open conf-1.xyz" << endl;
    coutf.close();
  } else {
    coutf.open("../OUTPUT/CONFIG/config.spin");
    for(int i=0; i<_npart; i++) coutf << _particle(i).getspin() << " ";
    coutf.close();
  }
  return;
}

// Write configuration nconf as a .xyz file in directory ../OUTPUT/CONFIG/, those files must be overwritten in INPUT/CONFIG/ for the backward simulation 4.3
void System :: write_XYZ(int nconf){
  ofstream coutf;
  coutf.open("../OUTPUT/CONFIG/config_" + to_string(nconf) + ".xyz");
  if(coutf.is_open()){
    coutf << _npart << endl;
    coutf << "#Comment!" << endl;
    for(int i=0; i<_npart; i++){
      coutf << "LJ" << "  " 
            << setw(16) << _particle(i).getposition(0,true)          // x
            << setw(16) << _particle(i).getposition(1,true)          // y
            << setw(16) << _particle(i).getposition(2,true) << endl; // z
    }
  } else cerr << "PROBLEM: Unable to open config.xyz" << endl;
  coutf.close();
  return;
}

// Read configuration from a .xyz file in directory ../INPUT/CONFIG/
void System :: read_configuration(){
  ifstream cinf;
  cinf.open("../INPUT/CONFIG/config.xyz");
  if(cinf.is_open()){
    string comment;
    string particle;
    double x, y, z;
    int ncoord;
    cinf >> ncoord;
    if (ncoord != _npart){
      cerr << "PROBLEM: conflicting number of coordinates in input.dat & config.xyz not match!" << endl;
      exit(EXIT_FAILURE);
    }
    cinf >> comment;
    for(int i=0; i<_npart; i++){
      cinf >> particle >> x >> y >> z; // units of coordinates in conf.xyz is _side
      _particle(i).setposition(0, this->pbc(_side(0)*x, 0));
      _particle(i).setposition(1, this->pbc(_side(1)*y, 1));
      _particle(i).setposition(2, this->pbc(_side(2)*z, 2));
      _particle(i).acceptmove(); // _x_old = _x_new
    }
  } else cerr << "PROBLEM: Unable to open INPUT file config.xyz"<< endl;
  cinf.close();
  if(_restart and _sim_type > 1){
    int spin;
    cinf.open("../INPUT/CONFIG/config.spin");
    for(int i=0; i<_npart; i++){
      cinf >> spin;
      _particle(i).setspin(spin);
    }
    cinf.close();
  }
  return;
}

void System :: block_reset(int blk){ // Reset block accumulators to zero, enables to the next run
  ofstream coutf;
  if(blk>0){
    coutf.open("../OUTPUT/output.dat",ios::app);
    coutf << "Block completed: " << blk << endl;
    coutf.close();
  }
  _block_av.zeros();
  return;
}

void System :: measure(){ // Measure properties
  _measurement.zeros();
  // POTENTIAL ENERGY, VIRIAL, GOFR ///////////////////////////////////////////
  int bin;
  vec distance;
  distance.resize(_ndim);
  double penergy_temp=0.0, dr; // temporary accumulator for potential energy
  double kenergy_temp=0.0; // temporary accumulator for kinetic energy
  double tenergy_temp=0.0;
  double magnetization=0.0;
  double virial=0.0;
  if (_measure_penergy or _measure_pressure or _measure_gofr) { //computes distances for the properties that need it
    for (int i=0; i<_npart-1; i++){
      for (int j=i+1; j<_npart; j++){
        distance(0) = this->pbc( _particle(i).getposition(0,true) - _particle(j).getposition(0,true), 0);
        distance(1) = this->pbc( _particle(i).getposition(1,true) - _particle(j).getposition(1,true), 1);
        distance(2) = this->pbc( _particle(i).getposition(2,true) - _particle(j).getposition(2,true), 2);
        dr = sqrt( dot(distance,distance) );
        // GOFR FIXED IN EXERCISE 7
        if(_measure_gofr){
          bin = int(dr/_bin_size);
          if(bin<_n_bins){
            _measurement(_index_gofr + bin) += 2.0; //2 because g(r) stands for a couple of particles
          }
        }
        if(dr < _r_cut){
          if(_measure_penergy)  penergy_temp += 1.0/pow(dr,12) - 1.0/pow(dr,6); // POTENTIAL ENERGY
          if(_measure_pressure) virial       += 1.0/pow(dr,12) - 0.5/pow(dr,6); // PRESSURE
        }
      }
    }
  }
  // till the end of the function: fills the _measurement vec with properties that are measured, the indexes defined in initialize_properties are now clear

  // POFV FIXED IN EXERCISE 4.1 -> updates the _measurement vector with normalized values of pofv for each bin
  if(_measure_pofv){
    for(int i = 0;i < _npart; i++){
      double vx = _particle(i).getvelocity(0); //getting each particle velocity
      double vy = _particle(i).getvelocity(1);
      double vz = _particle(i).getvelocity(2);

      double v = sqrt(vx*vx + vy*vy + vz*vz); // getting each particle velocity module
      int bin = int(v / _bin_size_v); // identifies the bin where the i-th particle velocity drops

      if(bin >= 0 && bin < _n_bins_v){ 
        _measurement(_index_pofv + bin) += 1.0 / (double(_npart)*_bin_size_v); // measurement update (each component of _measurement is a bin of pofv)
      }
    }
  }
  // POTENTIAL ENERGY //////////////////////////////////////////////////////////
  if (_measure_penergy){
    penergy_temp = _vtail + 4.0 * penergy_temp / double(_npart);
    _measurement(_index_penergy) = penergy_temp;

    ofstream couti("../OUTPUT/instantaneous_potential_energy.dat", ios::app); //writes inst. p.e. for 7.2
    couti << setw(12) << _instant_step
          << setw(16) << penergy_temp << endl;
    couti.close();
    _instant_step++;
  }
  // KINETIC ENERGY ////////////////////////////////////////////////////////////
  if (_measure_kenergy){
    for (int i=0; i<_npart; i++) kenergy_temp += 0.5 * dot( _particle(i).getvelocity() , _particle(i).getvelocity() ); 
    kenergy_temp /= double(_npart);
    _measurement(_index_kenergy) = kenergy_temp;
  }
  //TOTAL MAGNETIZATION & ENERGY used for properties measured in 6.1
  if(_sim_type > 1 && (_measure_tenergy||_measure_magnet||_measure_chi||_measure_cv)){
    tenergy_temp = 0.0;
    magnetization = 0.0;
    for(int i = 0;i<_npart;i++){
      double s_i = double(_particle(i).getspin());
      double s_j = double(_particle(this->pbc(i+1)).getspin());

      tenergy_temp += - _J*s_i*s_j - 0.5*_H*(s_i + s_j); //Ising 1D energy (Hamiltonian based)
      magnetization += s_i; //magnetization as spin sum
    }
  }
  // TOTAL ENERGY (kinetic+potential) spin-based//////////////////////////////////////////
  if (_measure_tenergy){
    if (_sim_type < 2) _measurement(_index_tenergy) = kenergy_temp + penergy_temp;
    else { _measurement(_index_tenergy) = tenergy_temp / double(_npart);
    }
  }
  // TEMPERATURE /////////////////////////////////////////////////////////////// computes the temperature based on the mean kinetic energy
  if (_measure_temp and _measure_kenergy) _measurement(_index_temp) = (2.0/3.0) * kenergy_temp;
  // PRESSURE ////////////////////////////////////////////////////////////////// computes the pressure based on mean_k_energy, virial and volume
  if (_measure_pressure){ //upgraded in 7.4
    double p_virial = (_ptail*_npart + 48.0*virial/3.0)/_volume;

    if(_sim_type == 0){
      _measurement(_index_pressure) = _rho*(2.0/3.0)*kenergy_temp + p_virial;
    } else if (_sim_type==1){
      _measurement(_index_pressure) = _rho * _temp + p_virial;
    }
  }
  // MAGNETIZATION /////////////////////////////////////////////////////////////
  //FIXED IN EXERCISE 6.1
  if(_measure_magnet){
    _measurement(_index_magnet) = magnetization / double(_npart);
  }
  // SPECIFIC HEAT /////////////////////////////////////////////////////////////
  //FIXED IN EXERCISE 6
  if(_measure_cv){
    _measurement(_index_H2) = tenergy_temp*tenergy_temp;
  }
  // SUSCEPTIBILITY ////////////////////////////////////////////////////////////
  //FIXED IN EXERCISE 6
  if(_measure_chi){
    _measurement(_index_chi) = _beta*magnetization*magnetization / double(_npart);
  }

  _block_av += _measurement; //Update block accumulators, data blocking logic, all the properties results are in _measurement!!!

  return;
}

void System :: averages(int blk){

  ofstream coutf;
  double average, sum_average, sum_ave2;

  _average     = _block_av / double(_nsteps);
  _global_av += _average;
  _global_av2 += _average % _average; // % --> element-wise arma multiplication
  //now performing data blocking on all measured properties! includes writing it on OUPUT files
  // POTENTIAL ENERGY //////////////////////////////////////////////////////////
  if (_measure_penergy){
    coutf.open("../OUTPUT/potential_energy.dat",ios::app);
    average  = _average(_index_penergy);
    sum_average = _global_av(_index_penergy);
    sum_ave2 = _global_av2(_index_penergy);
    coutf << setw(12) << blk 
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // KINETIC ENERGY ////////////////////////////////////////////////////////////
  if (_measure_kenergy){
    coutf.open("../OUTPUT/kinetic_energy.dat",ios::app);
    average  = _average(_index_kenergy);
    sum_average = _global_av(_index_kenergy);
    sum_ave2 = _global_av2(_index_kenergy);
    coutf << setw(12) << blk
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // TOTAL ENERGY //////////////////////////////////////////////////////////////
  if (_measure_tenergy){
    coutf.open("../OUTPUT/total_energy.dat",ios::app);
    average  = _average(_index_tenergy);
    sum_average = _global_av(_index_tenergy);
    sum_ave2 = _global_av2(_index_tenergy);
    coutf << setw(12) << blk
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // TEMPERATURE ///////////////////////////////////////////////////////////////
  if (_measure_temp){
    coutf.open("../OUTPUT/temperature.dat",ios::app);
    average  = _average(_index_temp);
    sum_average = _global_av(_index_temp);
    sum_ave2 = _global_av2(_index_temp);
    coutf << setw(12) << blk
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // PRESSURE //////////////////////////////////////////////////////////////////
  if (_measure_pressure){
    coutf.open("../OUTPUT/pressure.dat",ios::app);
    average  = _average(_index_pressure);
    sum_average = _global_av(_index_pressure);
    sum_ave2 = _global_av2(_index_pressure);
    coutf << setw(12) << blk
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // GOFR //////////////////////////////////////////////////////////////////////
  // FIXED IN EXERCISE 7.3
  if(_measure_gofr){
    coutf.open("../OUTPUT/gofr.dat", ios::app);
  // I print only last block
    for(int i = 0;i<_n_bins;i++){
      int idx = _index_gofr + i;

      double r_lower = i*_bin_size;
      double r_upper = (i+1)*_bin_size;
      double r_center = (i+0.5)*_bin_size;
      double deltaV = (4.0/3.0)*M_PI*(pow(r_upper,3) - pow(r_lower,3));
      double norm = _rho*double(_npart)*deltaV;
      average = _average(idx);


      sum_average = _global_av(idx);
      sum_ave2 = _global_av2(idx);

      coutf << setw(12) << blk
            << setw(12) << r_center //distance
            << setw(12) << average/norm
            << setw(12) << (sum_average/double(blk))/norm
            << setw(12) << this->error(sum_average, sum_ave2, blk) / norm
            << endl;
    }
    coutf << endl;
    coutf.close();

    //final file of gofr as 7.3 requires
    if(blk == _nblocks){
      ofstream coutff("../OUTPUT/gofr_final.dat");
      coutff << "#DISTANCE:     GOFR_AVE:     ERROR:" << endl;

      for(int i = 0;i < _n_bins;i++){
        int idx = _index_gofr + i;

        double r_lower = i*_bin_size;
        double r_upper = (i+1)*_bin_size;
        double r_center = (i+0.5)*_bin_size;
        double deltaV = (4.0/3.0)*M_PI*(pow(r_upper,3) - pow(r_lower,3));
        double norm = _rho*double(_npart)*deltaV;

        sum_average = _global_av(idx);
        sum_ave2 = _global_av2(idx);

        coutff << setw(12) << r_center
               << setw(12) << (sum_average/double(blk)) / norm
               << setw(12) << this->error(sum_average, sum_ave2, blk) / norm
               << endl;
      }
      coutff.close();
    }
    
  }
  // POFV FIXED IN EXERCISE 4.1//////////////////////////////////////////////////////////////////////
  if(_measure_pofv){ //implements data blocking on each bin
    coutf.open("../OUTPUT/pofv.dat", ios::app);
    for(int i = 0;i < _n_bins_v; i++){
      int idx = _index_pofv + i;
      double bin_center = (i+0.5)*_bin_size_v;
      average = _average(idx);
      sum_average = _global_av(idx);
      sum_ave2 = _global_av2(idx);

      coutf << setw(12) << blk
            << setw(12) << bin_center
            << setw(12) << average
            << setw(12) << sum_average/double(blk)
            << setw(12) << this->error(sum_average, sum_ave2, blk)
            << endl;
    }
    coutf << endl;
    coutf.close();
  }
  // MAGNETIZATION /////////////////////////////////////////////////////////////
  // FIXED IN EXERCISE 6.1
  if(_measure_magnet){
    coutf.open("../OUTPUT/magnetization.dat", ios::app);
    average = _average(_index_magnet);
    sum_average = _global_av(_index_magnet);
    sum_ave2 = _global_av2(_index_magnet);
    coutf << setw(12) << blk
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // SUSCEPTIBILITY /////////////////////////////////////////////////////////////
  // FIXED IN EXERCISE 6.1
  if(_measure_chi){
    coutf.open("../OUTPUT/susceptibility.dat", ios::app);
    average = _average(_index_chi);
    sum_average = _global_av(_index_chi);
    sum_ave2 = _global_av2(_index_chi);
    coutf << setw(12) << blk
          << setw(12) << average
          << setw(12) << sum_average/double(blk)
          << setw(12) << this->error(sum_average, sum_ave2, blk) << endl;
    coutf.close();
  }
  // SPECIFIC HEAT ////////////////////////////////////////////////////////////
  // FIXED IN EXERCISE 6.1
  if(_measure_cv){
    coutf.open("../OUTPUT/specific_heat.dat", ios::app);

    double h2_blk = _average(_index_H2); //<H^2> block
    double h_blk = _average(_index_tenergy)*double(_npart); //<H> block

    double cv_blk = (_beta*_beta / double(_npart))*(h2_blk - h_blk*h_blk);

    static double cv_sum = 0.0;
    static double cv_sum2 = 0.0;

    cv_sum += cv_blk;
    cv_sum2 += cv_blk*cv_blk;

    coutf << setw(12) << blk
          << setw(12) << cv_blk
          << setw(12) << cv_sum/double(blk)
          << setw(12) << this->error(cv_sum, cv_sum2, blk) << endl;
    coutf.close();
  }
  // ACCEPTANCE ////////////////////////////////////////////////////////////////
  double fraction;
  coutf.open("../OUTPUT/acceptance.dat",ios::app); //writes the percentual acceptance of METROPOLIS/GIBBS
  if(_nattempts > 0) fraction = double(_naccepted)/double(_nattempts);
  else fraction = 0.0; 
  coutf << setw(12) << blk << setw(12) << fraction << endl;
  coutf.close();
  
  return;
}

double System :: error(double acc, double acc2, int blk){ //used for computing errors of data blocking
  if(blk <= 1) return 0.0;
  else return sqrt( fabs(acc2/double(blk) - pow( acc/double(blk) ,2) )/double(blk) );
}

int System :: get_nbl(){
  return _nblocks;
}

int System :: get_nsteps(){
  return _nsteps;
}


//added by me for 4.2, ex half box, used in exercise 7
void System :: read_fcc(){
  ifstream cinf;
  cinf.open("../INPUT/CONFIG/config.fcc");

  if(cinf.is_open()){
    string comment;
    string particle;
    double x, y, z;
    int ncoord;

    cinf >> ncoord;
    if(ncoord != _npart){
      cerr << "PROBLEM: conflicting number of coordinates in input.dat & config.fcc do not match!" << endl;
      exit(EXIT_FAILURE);
    }

    cinf >> comment;

    for(int i=0; i<_npart; i++){
      cinf >> particle >> x >> y >> z;

      _particle(i).setposition(0, this->pbc(_side(0)*x, 0));
      _particle(i).setposition(1, this->pbc(_side(1)*y, 1));
      _particle(i).setposition(2, this->pbc(_side(2)*z, 2));
      _particle(i).acceptmove(); // xold = xnew
    }

  } else {
    cerr << "PROBLEM: Unable to open INPUT file config.fcc" << endl;
    exit(EXIT_FAILURE);
  }

  cinf.close();
  return;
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
