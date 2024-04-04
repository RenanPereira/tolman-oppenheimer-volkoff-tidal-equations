#ifndef PARAMETERS_H
#define PARAMETERS_H

#include <vector> 
#include<tuple>

using namespace std;

//PARAMETERS AND CONSTANTS

extern double normalization;

extern int EOS_interpolation_method;

extern std::vector<tuple<double, double, double> > EOS_data;

extern int number_CPUs;


//STRUCT FOR PARAMETERS NEEDED IN THE INTERPOLATION
struct interpolation_parameters
{
	double* field;
	double* function;
	int Npoints;
	int interpolation_method;
};



#endif