#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include <vector>   
#include<tuple>
#include "parameters.h"
#include "interpolation.h"
#include "root_solver.h"

using namespace std;


//The Equation of State (EOS) file should have three columns (baryonic denisty, energy density, pressure) 
//in units (fm-3, MeV.fm-3, MeV.fm-3). The code is not ready to give errors if the EOS does not have  
//the proper format.


//READ EQUATION OF STATE DATA FILE TO VECTOR OF TUPLE
std::vector<tuple<double, double, double> > READ_EOS(std::string file_name)
{   
    double col1, col2, col3;

    vector<tuple<double, double, double> > EOS_data;

    std::ifstream cin(file_name);
    std::string line;
    while (std::getline(cin, line)) 
    {
        std::istringstream ss(line);
        ss >> col1 >> col2 >> col3;//density, energy density, pressure

        EOS_data.push_back( make_tuple( col1, col2*normalization, col3*normalization ) );//density, energy density, pressure
    }

    //Test if pressure always rises
    for (int i = 1; i < EOS_data.size(); ++i)
    {
        double delta = get<2>(EOS_data[i]) - get<2>(EOS_data[i-1]);

        if (delta<=0)
        {
            printf("Pressure decreases for some points!!!\n");
        }
    }

    return EOS_data;   
}


//CALCULATE ENERGY DENSITY GIVEN PRESSURE USING EOS INTERPOLATED DATA
double eos_interpolation_press2energ(double P)
{
    double* press = new double [EOS_data.size()];
    double* energ = new double [EOS_data.size()];

    for (int i = 0; i < EOS_data.size(); ++i)
    {
        press[i] = get<2>(EOS_data[i]);
        energ[i] = get<1>(EOS_data[i]);
    }

    struct interpolation_parameters press2energ;
    press2energ.field = press;
    press2energ.function = energ;
    press2energ.Npoints = EOS_data.size();
    press2energ.interpolation_method = EOS_interpolation_method;

    double E; 

    if (P<=press[0])
    {
        E = energ[0];
    }
    else
    {
        E = function_interpolation(P, &press2energ);
    }

    delete [] press;
    delete [] energ;


    return E;
}


//CALCULATE PRESSURE GIVEN ENERGY DENSITY USING EOS INTERPOLATED DATA
double eos_interpolation_energ2press(double E)
{   
    double* energ = new double [EOS_data.size()];
    double* press = new double [EOS_data.size()];

    for (int i = 0; i < EOS_data.size(); ++i)
    {   
        energ[i] = get<1>(EOS_data[i]);
        press[i] = get<2>(EOS_data[i]);
    }

    struct interpolation_parameters energ2press;
    energ2press.field = energ;
    energ2press.function = press;
    energ2press.Npoints = EOS_data.size();
    energ2press.interpolation_method = EOS_interpolation_method;

    double P; 

    if (E<=energ[0])
    {
        P = press[0];
    }
    else
    {
        P = function_interpolation(E, &energ2press);
    }

    delete [] energ;
    delete [] press;
    
    return P;
}


//CALCULATE DENSITY GIVEN ENERGY DENSITY USING EOS INTERPOLATED DATA
double eos_interpolation_energ2dens(double E)
{   
    double* energ = new double [EOS_data.size()];
    double* dens = new double [EOS_data.size()];

    for (int i = 0; i < EOS_data.size(); ++i)
    {   
        energ[i] = get<1>(EOS_data[i]);
        dens[i] = get<0>(EOS_data[i]);
    }

    struct interpolation_parameters energ2dens;
    energ2dens.field = energ;
    energ2dens.function = dens;
    energ2dens.Npoints = EOS_data.size();
    energ2dens.interpolation_method = EOS_interpolation_method;

    double rho; 

    if (E<=energ[0])
    {
        rho = dens[0];
    }
    else
    {
        rho = function_interpolation(E, &energ2dens);
    }

    delete [] energ;
    delete [] dens;
    
    return rho;
}



double eos_interpolation_press2dEdp(double P)
{
    double* press = new double [EOS_data.size()];
    double* energ = new double [EOS_data.size()];

    for (int i = 0; i < EOS_data.size(); ++i)
    {
        press[i] = get<2>(EOS_data[i]);
        energ[i] = get<1>(EOS_data[i]);
    }

    struct interpolation_parameters press2dEdp;
    press2dEdp.field = press;
    press2dEdp.function = energ;
    press2dEdp.Npoints = EOS_data.size();
    press2dEdp.interpolation_method = EOS_interpolation_method;

    double dEdp; 

    if (P<=press[0])
    {
        dEdp = energ[0];
    }
    else
    {
        dEdp = first_derivative_function_interpolated(P, &press2dEdp);
    }

    delete [] press;
    delete [] energ;


    return dEdp;
}


//CALCULATE ENERGY DENSITY GIVEN DENSITY USING EOS INTERPOLATED DATA
double eos_interpolation_dens2energ(double rho)
{
    double* dens = new double [EOS_data.size()];
    double* energ = new double [EOS_data.size()];

    for (int i = 0; i < EOS_data.size(); ++i)
    {
        dens[i] = get<0>(EOS_data[i]);
        energ[i] = get<1>(EOS_data[i]);
    }

    struct interpolation_parameters dens2energ;
    dens2energ.field = dens;
    dens2energ.function = energ;
    dens2energ.Npoints = EOS_data.size();
    dens2energ.interpolation_method = EOS_interpolation_method;

    double E; 

    if (rho<=dens[0])
    {
        E = energ[0];
    }
    else
    {
        E = function_interpolation(rho, &dens2energ);
    }

    delete [] dens;
    delete [] energ;


    return E;
}