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
#include "interpolation.h"

using namespace std;


//FIND PROPERTIES OF THE MAXIMUM STABLE STAR
std::vector<double> max_star_properties_TOV( std::vector<tuple<double, double, double, double> > MR_relation )
{   
    //Read the data for interpolation
    double* Ec = new double [MR_relation.size()];
    double* R = new double [MR_relation.size()];
    double* M = new double [MR_relation.size()];

    for (int i = 0; i < MR_relation.size(); ++i)
    {
        Ec[i] = get<0>(MR_relation[i]);
        R[i] = get<1>(MR_relation[i]);
        M[i] = get<2>(MR_relation[i]);
    }

    struct interpolation_parameters max_radius;
    max_radius.field = Ec;
    max_radius.function = M;
    max_radius.Npoints = MR_relation.size();
    max_radius.interpolation_method = 4;


    //Number of extrema in the data
    int NR = number_of_minima(Ec, M, MR_relation.size(), 4);

    //Calculate the Ec of each extrema
    double* ROOTS = new double [NR];
    find_interpolation_extrema(Ec, M, MR_relation.size(), NR, ROOTS, 4);

    //Decide which solution corresponds to the maximum mass
    int max_Ec_index = 0;
    double max_mass = function_interpolation(ROOTS[0], &max_radius);
    for (int i = 1; i < NR; ++i)
    {   
        double aux = function_interpolation(ROOTS[i], &max_radius);
        if (aux>=max_mass)
        {
            max_mass = aux;
            max_Ec_index = i;
        }
    }
    
    //Calculate the maximum radius
    max_radius.field = Ec;
    max_radius.function = R;
    max_radius.Npoints = MR_relation.size();
    max_radius.interpolation_method = 4;
    double max_r = function_interpolation(ROOTS[max_Ec_index], &max_radius);

    //Calculate the maximum central density
    double max_rho_c = eos_interpolation_energ2dens(ROOTS[max_Ec_index]);

    //Write to file
    std::ofstream file_max_star;
    file_max_star.open("max_star.dat", std::ofstream::out | std::ios::trunc);
    file_max_star.precision(10);

    file_max_star.width(20); file_max_star << "Max E_c" << "\t";
    file_max_star.width(20); file_max_star << "Max radius" << "\t";
    file_max_star.width(20); file_max_star << "Max mass" << "\t";
    file_max_star.width(20); file_max_star << "Max rho_c" << "\n";

    file_max_star.width(20); file_max_star << ROOTS[max_Ec_index]/1.3234e-6 << "\t";
    file_max_star.width(20); file_max_star << max_r << "\t";
    file_max_star.width(20); file_max_star << max_mass << "\t";
    file_max_star.width(20); file_max_star << max_rho_c << "\n";

    file_max_star.close();

    //Write vector to be returned
    vector<double> max_star_data;

    max_star_data.push_back( ROOTS[max_Ec_index]/1.3234e-6 );
    max_star_data.push_back( max_r );
    max_star_data.push_back( max_mass );
    max_star_data.push_back( max_rho_c );

    delete [] ROOTS;
    delete [] Ec;
    delete [] R;
    delete [] M;


    return max_star_data;
}