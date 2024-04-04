//TOLMAN–OPPENHEIMER-VOLKOFF EQUATION
//Program that solves the Tolman–Oppenheimer–Volkoff equations of stellar structure given an equation of state

//RENAN PEREIRA 2019

//It is convinient to use gravitational units to solve the Tolman–Oppenheimer–Volkoff equations
//and the differential equation for the l=2 love number, k2. In these units G=c=k=1. 
//Using this, several relations can be taken to convert units, the most important is the one 
//to convert g.cm-3 in km-2. When integrating the TOV with these units, the mass comes in km-2. 
//We can use these units to calculate the mass of our sun: Msun = 1.4766 km-2. By dividing the 
//masses by this value we express the result in terms of the mass of the sun.
//The EOS should be in MeV.fm-3. One can easily do the conversion of these units to km-2 by 
//using: 1MeV.fm-3 = 1.3234E-6 km-2. 
//For more information on units, the reader is refered to the book "Compact Stars: 
//Nuclear Physics, Particle Physics, and General Relativity" by Norman K. Glendenning.

//The Equation of State (EOS) file should have three columns (baryonic density, energy density, pressure) 
//in units (fm-3, MeV.fm-3, MeV.fm-3). The code is not ready to give errors if the EOS does not have  
//the proper format.

//The EOS data is saved to a GLOBAL vector of tuples. This way the data is available to all functions very
//easily. A more sophisticated version of the code could pass the EOS data as a struct.

 //E0, R[i], M[i], P[i], yR, k2 

#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include <vector> 
#include <algorithm> 
#include <utility>  
#include<tuple>
#include <omp.h>
#include "parameters.h"
#include "interpolation.h"
#include "tov.h"
#include "eos.h"
#include "max_star.h"

using namespace std;

//normalization factor to convert MeV.fm-3 to km-2
double normalization = 1.3234e-6;

//CHOOSE GLOBAL INTERPOLATION METHOD
int EOS_interpolation_method = 1;


//READ EOS TO GLOBAL FILE DATA 
vector<tuple<double, double, double> > EOS_data = READ_EOS("hybridEOS.dat");

//NUMBER OF CPU'S TO BE USED WHENEVER PARALLELIZATION IS AVAILABLE
int number_CPUs = 12;//omp_get_max_threads();

int main(void)
{   


/*
    //INTEGRATE ONE STAR WITH A CERTAIN CENTRAL ENERGY DENSITY E0
	double E0 = 1.939757e+02*normalization;
    double P0 = eos_interpolation_energ2press(E0);
    vector<tuple<double, double, double> > A = SOLVE_TOV(E0, P0, 1E-2, 1E-10);
    printf ("R=%.4f \t M=%.4f \t P=%.5e \n", get<0>(A[A.size()-1]), get<1>(A[A.size()-1]), get<2>(A[A.size()-1]));
    

    //BUILD SEQUENCE OF STARS
    double E_init = get<1>(EOS_data[1]);
    double E_final = get<1>(EOS_data[EOS_data.size()-2]);
    vector<tuple<double, double, double, double> > MR_relation = build_star_sequence_TOV(E_init, E_final, 200, 1E-2, 1E-10);

    
    //CALCULATE PROPERTIES OF THE MAXIMUM STABLE STAR
    vector<double> max_star_data = max_star_properties_TOV( MR_relation );
*/


/*
    //INTEGRATE ONE STAR WITH A CERTAIN CENTRAL ENERGY DENSITY E0
    double E0 = 1.939757e+02*normalization;
    double P0 = eos_interpolation_energ2press(E0);
    vector<tuple<double, double, double, double, double> > A = SOLVE_TOV_TIDAL(E0, P0, 1E-3, 1E-12);
    printf ("R=%.4f \t M=%.4f \t P=%.5e \t H=%.5e \t F=%.5e \n", get<0>(A[A.size()-1]), get<1>(A[A.size()-1]), get<2>(A[A.size()-1]), get<3>(A[A.size()-1]), get<4>(A[A.size()-1]));
    
    double R = get<0>(A[A.size()-1]);
    double H = get<3>(A[A.size()-1]);
    double F = get<4>(A[A.size()-1]);  

    cout << R*F/H << "\n";
*/


    //BUILD SEQUENCE OF STARS
    double E_init = eos_interpolation_dens2energ(0.1);//get<1>(EOS_data[100]);
    double E_final = eos_interpolation_dens2energ(1.4);//get<1>(EOS_data[EOS_data.size()-5]);//eos_interpolation_dens2energ(20*0.016);

    int Nstars = 100;
    double dr = 1.01E-2;
    double RK_precision = 1E-8;
    //vector<tuple<double, double, double, double, double, double> > MR_relation = build_star_sequence_TOV_TIDAL(E_init, E_final, Nstars, dr, RK_precision);
    vector<tuple<double, double, double, double> > MR_relation = build_star_sequence_TOV(E_init, E_final, Nstars, dr, RK_precision);

    return 0;
}

