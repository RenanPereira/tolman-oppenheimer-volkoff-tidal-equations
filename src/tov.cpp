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
#include <gsl/gsl_errno.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_odeiv2.h>
#include "parameters.h"
#include "root_solver.h"
#include "eos.h"

using namespace std;


//TOLMAN–OPPENHEIMER-VOLKOFF EQUATION
int TOV_EQUATIONS(double r, const double y[], double f[], void *params)
{
	(void)(r); /* avoid unused parameter warning */
	double mu = *(double *)params; //parameters

	double Mass = y[0]; //first differential equation, mass of a sphere of radius r
  	double Press = y[1]; //second differential equation, pressure

    //calculate energy density from pressure using EOS
    double Ene_dens = eos_interpolation_press2energ(Press);

    //right-hand side of the differential equations
	f[0] = 4*M_PI*Ene_dens*pow(r,2);
	f[1] = -( Ene_dens + Press )*( Mass + 4*M_PI*pow(r,3)*Press )/( r*( r - 2*Mass ) );
	
	return GSL_SUCCESS;
}



//SOLVING THE TOV EQUATION 
std::vector<tuple<double, double, double> > SOLVE_TOV(double E0, double P0, double r_step, double precision)
{   
    //start solving from r~0
    double rmin = 1E-8;
    
    //Initial mass to solve equations calculated from energy density at r~0
    double M0 = (4./3.)*M_PI*E0*pow(rmin,3);

    //set initial conditions
    double y[2] = { M0, P0 };

    //read first value of pressure from data
    double zero_pressure = get<2>(EOS_data[0]);
    

    //Set parameters needed in differential equation: TOV does not need extra parameters
    double params;


    //SOLVING THE TOV EQUATION
    //Set system of equations to be solved
    gsl_odeiv2_system sys = {TOV_EQUATIONS, NULL, 2, &params}; //NULL for jacobian

    //Set driver that will integrate the differential equation
    gsl_odeiv2_driver * d = gsl_odeiv2_driver_alloc_y_new (&sys, gsl_odeiv2_step_rkf45, r_step, precision, precision);


    //Integrating differential equation from rmin to rmax
    vector<tuple<double, double, double> > radius_Mass_Press;//Create vector to save data and save initial conditions
    double r =  rmin;
    double ri = rmin;

    while(1)
    {   
        //save values to vector of tuple
        radius_Mass_Press.push_back( make_tuple( r, y[0]/(1.4766), y[1] ) );

        //give step in the radial direction
        ri = ri + r_step;
        int status = gsl_odeiv2_driver_apply (d, &r, ri, y);

        if (y[1]<0 || y[1]<zero_pressure)
        {
            break;
        }
    }

    gsl_odeiv2_driver_free (d);

    return radius_Mass_Press;   
}


//BUILD STABLE SEQUENCE OF STARS RUNNING ON THE CENTRAL ENERGY DENSITY
std::vector<tuple<double, double, double, double > > build_star_sequence_TOV(double E_min, double E_max, int Nstars, double r_step, double RK_step)
{   
    //START COUNTING TIME
    double start_s = omp_get_wtime();

    
    //CREATE POINTERS TO SAVE R, M(R), P(R) FOR EACH ENERGY DENSITY E0
    double* R = new double[Nstars];
    double* M = new double[Nstars];
    double* P = new double[Nstars];

    cout << "Number of CPUs being used: " << number_CPUs << "\n";
    #pragma omp parallel for schedule(dynamic) num_threads( number_CPUs )
    for (int i = 0; i < Nstars; ++i)
    {   
        //calculate pressure for a given energy density
        double E0 = E_min + i*(E_max-E_min)/(Nstars-1);
        double P0 = eos_interpolation_energ2press(E0);

        //SOLVE TOV
        vector<tuple<double, double, double> > TOV_SOLUTION = SOLVE_TOV(E0, P0, r_step, RK_step);

        //SAVE central density (rho_c), star radius (R), mass M(R) and pressure P(R)
        R[i] = get<0>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);
        M[i] = get<1>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);
        P[i] = get<2>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);

        cout << "Star #" << i << " of " << Nstars << " - DONE" << "\n";

    }

    //SAVE TO FILE AND TO RETURN TUPLE
    std::ofstream file_star_seq_data;
    file_star_seq_data.open("star_seq_TOV.dat", std::ofstream::out | std::ios::trunc);
    file_star_seq_data.precision(12);

    //create tuple to store the data to be returned
    vector<tuple<double, double, double, double > > RM_data;

    for (int i = 0; i < Nstars; ++i)
    {   
        double E0 = E_min + i*(E_max-E_min)/(Nstars-1);

        RM_data.push_back( make_tuple( E0, R[i], M[i], P[i] ) );

        file_star_seq_data.width(20); file_star_seq_data << E0 << "\t";
        file_star_seq_data.width(20); file_star_seq_data << R[i] << "\t";
        file_star_seq_data.width(20); file_star_seq_data << M[i] << "\t";
        file_star_seq_data.width(20); file_star_seq_data << P[i] << "\n";
    }

    file_star_seq_data.close();

    //DELETE POINTERS
    delete [] R;
    delete [] M;
    delete [] P;


    //STOP CLOCK AND PRINT RUN TIME
    double stop_s = omp_get_wtime();
    double run_time = (stop_s-start_s);
    std::cout << "Building Star Sequence Run Time: " << run_time << " s" << std::endl;


    return RM_data;
}








//TOLMAN–OPPENHEIMER-VOLKOFF EQUATIONS AND EQUATIONS TO CALCULATE THE TIDAL DEFORMABILITY
int TOV_TIDAL_EQUATIONS(double r, const double y[], double f[], void *params)
{
    (void)(r); /* avoid unused parameter warning */
    double mu = *(double *)params; //parameters

    double Mass = y[0]; //first differential equation, mass of a sphere of radius r
    double Press = y[1]; //second differential equation, pressure

    double H = y[2]; //third differential equation, H
    double F = y[3]; //fourth differential equation, F

    //calculate energy density from pressure using EOS
    double Ene_dens = eos_interpolation_press2energ(Press);

    double dEdP = eos_interpolation_press2dEdp(Press);

    double m = 1./( 1 - 2*Mass/r );

    //right-hand side of the differential equations
    f[0] = 4*M_PI*Ene_dens*pow(r,2);
    f[1] = -( Ene_dens + Press )*( Mass + 4*M_PI*pow(r,3)*Press )/( r*( r - 2*Mass ) );

    f[2] = F;
    f[3] = 2*m*H*( -2*M_PI*( 5*Ene_dens + 9*Press + dEdP*( Ene_dens + Press ) ) + 3.0/pow(r,2) + 2*m*pow( (Mass/pow(r,2) + 4*M_PI*r*Press) ,2) ) 
         + 2*F*m*( -1 + Mass/r + 2*M_PI*pow(r,2)*( Ene_dens - Press ) )/r ;

    return GSL_SUCCESS;
}


//CALCULATE THE l=2 LOVE NUMBER GIVEN THE MASS, RADIUS AND yR OF A GIVEN STAR
double K2_love_number(double M, double R, double yR)
{
    double C = M/R;

    double aux1 = (8./5.)*pow(C,5)*( pow(1-2*C, 2) )*( 2 + 2*C*( yR - 1 ) - yR );

    double aux2 = 2*C*( 6 - 3*yR + 3*C*( 5*yR - 8 ) )
                + 4*pow(C,3)*( 13 - 11*yR + C*( 3*yR - 2 ) + 2*pow(C,2)*( 1 + yR ) )
                + 3*( pow(1-2*C, 2) )*( 2 - yR + 2*C*( yR - 1 ) )*log( 1 - 2*C );

    double k2 = aux1/aux2;

    return k2;
}



//SOLVING THE TOV EQUATION 
std::vector<tuple<double, double, double, double, double> > SOLVE_TOV_TIDAL(double E0, double P0, double r_step, double precision)
{   
    //start solving from r~0
    double rmin = 1E-8;
    
    //Initial mass to solve equations calculated from energy density at r~0
    double M0 = (4./3.)*M_PI*E0*pow(rmin,3);

    //set initial conditions
    double y[4] = { M0, P0, pow(rmin,2), 2*rmin };

    //read first value of pressure from data
    double zero_pressure = get<2>(EOS_data[0]);
    

    //Set parameters needed in differential equation: TOV does not need extra parameters
    double params;


    //SOLVING THE TOV EQUATION
    //Set system of equations to be solved
    gsl_odeiv2_system sys = {TOV_TIDAL_EQUATIONS, NULL, 4, &params}; //NULL for jacobian

    //Set driver that will integrate the differential equation
    gsl_odeiv2_driver * d = gsl_odeiv2_driver_alloc_y_new (&sys, gsl_odeiv2_step_rkf45, r_step, precision, precision);


    //Integrating differential equation from rmin to rmax
    vector<tuple<double, double, double, double, double> > radius_Mass_Press;//Create vector to save data and save initial conditions
    double r =  rmin;
    double ri = rmin;

    while(1)
    {   
        //save values to vector of tuple
        radius_Mass_Press.push_back( make_tuple( r, y[0]/(1.4766), y[1], y[2], y[3] ) );

        //give step in the radial direction
        ri = ri + r_step;
        int status = gsl_odeiv2_driver_apply (d, &r, ri, y);

        //cout << r << "\t" << y[0]/(1.4766) << "\t" << y[1] << "\t" << y[2] << "\t" << y[3] << "\n";

        if (y[1]<0 || y[1]<zero_pressure)
        {
            break;
        }
    }

    gsl_odeiv2_driver_free (d);

    return radius_Mass_Press;   
}


//BUILD STABLE SEQUENCE OF STARS RUNNING ON THE CENTRAL ENERGY DENSITY
std::vector<tuple<double, double, double, double, double, double> > build_star_sequence_TOV_TIDAL(double E_min, double E_max, int Nstars, double r_step, double RK_step)
{   
    //START COUNTING TIME
    double start_s = omp_get_wtime();

    
    //CREATE POINTERS TO SAVE R, M(R), P(R), H(R), F(R) FOR EACH ENERGY DENSITY E0
    double* R = new double[Nstars];
    double* M = new double[Nstars];
    double* P = new double[Nstars];
    double* H = new double[Nstars];
    double* F = new double[Nstars];

    cout << "Number of CPUs being used: " << number_CPUs << "\n";
    #pragma omp parallel for schedule(dynamic) num_threads( number_CPUs )
    for (int i = 0; i < Nstars; ++i)
    {   
        //calculate pressure for a given energy density
        double E0 = E_min + i*(E_max-E_min)/(Nstars-1);
        double P0 = eos_interpolation_energ2press(E0);

        //SOLVE TOV
        vector<tuple<double, double, double, double, double> > TOV_SOLUTION = SOLVE_TOV_TIDAL(E0, P0, r_step, RK_step);

        //SAVE central density (rho_c), star radius (R), mass M(R) and pressure P(R)
        R[i] = get<0>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);
        M[i] = get<1>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);
        P[i] = get<2>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);
        H[i] = get<3>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);
        F[i] = get<4>(TOV_SOLUTION[TOV_SOLUTION.size()-1]);

        cout << "Star #" << i + 1 << " of " << Nstars << " - DONE" << "\n";

    }

    //SAVE TO FILE AND TO RETURN TUPLE
    std::ofstream file_star_seq_data;
    file_star_seq_data.open("star_seq_TOV_TIDAL.dat", std::ofstream::out | std::ios::trunc);
    file_star_seq_data.precision(12);

    file_star_seq_data.width(20); file_star_seq_data << "Ec" << "\t";
    file_star_seq_data.width(20); file_star_seq_data << "rhoc" << "\t";
    file_star_seq_data.width(20); file_star_seq_data << "R" << "\t";
    file_star_seq_data.width(20); file_star_seq_data << "M/Msun" << "\t";
    file_star_seq_data.width(20); file_star_seq_data << "P(R)" << "\t";
    file_star_seq_data.width(20); file_star_seq_data << "yR" << "\t";
    file_star_seq_data.width(20); file_star_seq_data << "k2" << "\n";

    //create tuple to store the data to be returned
    vector<tuple<double, double, double, double, double, double> > RM_data;

    for (int i = 0; i < Nstars; ++i)
    {   
        double E0 = E_min + i*(E_max-E_min)/(Nstars-1);

        double yR = R[i]*F[i]/H[i];

        double k2 = K2_love_number(M[i]*1.4766, R[i], yR);

        RM_data.push_back( make_tuple( E0, R[i], M[i], P[i], yR , k2  ) );

        file_star_seq_data.width(20); file_star_seq_data << E0 << "\t";
        file_star_seq_data.width(20); file_star_seq_data << eos_interpolation_energ2dens(E0) << "\t";
        file_star_seq_data.width(20); file_star_seq_data << R[i] << "\t";
        file_star_seq_data.width(20); file_star_seq_data << M[i] << "\t";
        file_star_seq_data.width(20); file_star_seq_data << P[i] << "\t";
        file_star_seq_data.width(20); file_star_seq_data << yR << "\t";
        file_star_seq_data.width(20); file_star_seq_data << k2 << "\n";
    }

    file_star_seq_data.close();

    //DELETE POINTERS
    delete [] R;
    delete [] M;
    delete [] P;
    delete [] H;
    delete [] F;


    //STOP CLOCK AND PRINT RUN TIME
    double stop_s = omp_get_wtime();
    double run_time = (stop_s-start_s);
    std::cout << "Building Star Sequence Run Time: " << run_time << " s" << std::endl;


    return RM_data;
}