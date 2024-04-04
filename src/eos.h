#ifndef EOS_H
#define EOS_H

#include <gsl/gsl_vector.h>
#include<tuple>

using namespace std;

std::vector<tuple<double, double, double> > READ_EOS(std::string );

double eos_interpolation_press2energ(double );

double eos_interpolation_energ2press(double );

double eos_interpolation_energ2dens(double );

double eos_interpolation_press2dEdp(double );

double eos_interpolation_dens2energ(double );

#endif