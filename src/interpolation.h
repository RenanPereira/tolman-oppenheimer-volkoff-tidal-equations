#ifndef INTERPOLATION_H
#define INTERPOLATION_H

#include <gsl/gsl_vector.h>

double function_interpolation(double , void * );

double first_derivative_function_interpolated(double , void * );

double second_derivative_function_interpolated(double , void * );

int interpolation_root_finding(const gsl_vector *, void *, gsl_vector *);

int number_of_minima(double* , double* , int , int);

int find_interpolation_extrema(double* , double* , int , int , double* , int );

#endif