#include <gsl/gsl_errno.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_min.h>
#include <gsl/gsl_vector.h>
#include <iostream>
#include <fstream>

#include "parameters.h"
#include "root_solver.h"



double function_interpolation(double x, void * params)
{	
	//DEFINE PARAMETERS FOR INTERPOLATION
	double* X = ((struct interpolation_parameters *)(params))->field; //x-value
	double* U = ((struct interpolation_parameters *)(params))->function;  //y-value
	int N_dx = ((struct interpolation_parameters *)(params))->Npoints;  //number of data points
	int method = ((struct interpolation_parameters *)(params))->interpolation_method;//choose interpolation method

	//ALLOCATE MEMORY FOR INTERPOLATION
	gsl_interp_accel *acc = gsl_interp_accel_alloc ();
	gsl_spline *spline;
	if ( method==1 )
	{
		spline = gsl_spline_alloc (gsl_interp_linear, N_dx);
	}
    else if( method==2 )
    {
    	spline = gsl_spline_alloc (gsl_interp_steffen, N_dx);
    }
    else if( method==3 )
	{
		spline = gsl_spline_alloc (gsl_interp_cspline, N_dx);
	}
	else if( method==4 )
	{
		spline = gsl_spline_alloc (gsl_interp_akima, N_dx);
	}	
    

    //INITIATE INTERPOLATION
    gsl_spline_init(spline, X, U, N_dx);
   	
   	//FIND THE VALUE OF THE INTERPOLATED FUNCTION AT SOME SPECIFIC x
	double function = gsl_spline_eval(spline, x, acc);

	//CLEAN MEMORY
    gsl_spline_free(spline);
    gsl_interp_accel_free(acc);

	return function;
}


//INTERPOLATION OF THE FIRST DERIVATIVE OF THE EFFECTIVE POTENTIAL
double first_derivative_function_interpolated(double x, void * params)
{	
	//DEFINE PARAMETERS FOR INTERPOLATION
	double* X = ((struct interpolation_parameters *)(params))->field;
	double* U = ((struct interpolation_parameters *)(params))->function;
	int N_dx = ((struct interpolation_parameters *)(params))->Npoints;
	int method = ((struct interpolation_parameters *)(params))->interpolation_method; 

	//ALLOCATE MEMORY FOR INTERPOLATION
	gsl_interp_accel *acc = gsl_interp_accel_alloc ();
	gsl_spline *spline;
	if ( method==1 )
	{
		spline = gsl_spline_alloc (gsl_interp_linear, N_dx);
	}
    else if( method==2 )
    {
    	spline = gsl_spline_alloc (gsl_interp_steffen, N_dx);
    }
    else if( method==3 )
	{
		spline = gsl_spline_alloc (gsl_interp_cspline, N_dx);
	}
	else if( method==4 )
	{
		spline = gsl_spline_alloc (gsl_interp_akima, N_dx);
	}	

    //INITIATE INTERPOLATION
    gsl_spline_init(spline, X, U, N_dx);
   	
   	//FIND THE VALUE OF THE FIRST DERIVATIVE OF THE INTERPOLATED FUNCTION AT SOME SPECIFIC x
	double function = gsl_spline_eval_deriv(spline, x, acc);

	//CLEAN MEMORY
    gsl_spline_free(spline);
    gsl_interp_accel_free(acc);

	return function;
}


//INTERPOLATION OF THE SECOND DERIVATIVE OF THE EFFECTIVE POTENTIAL
double second_derivative_function_interpolated(double x, void * params)
{	
	//DEFINE PARAMETERS FOR INTERPOLATION
	double* X = ((struct interpolation_parameters *)(params))->field;
	double* U = ((struct interpolation_parameters *)(params))->function;
	int N_dx = ((struct interpolation_parameters *)(params))->Npoints;
	int method = ((struct interpolation_parameters *)(params))->interpolation_method; 

	//ALLOCATE MEMORY FOR INTERPOLATION
	gsl_interp_accel *acc = gsl_interp_accel_alloc ();
	gsl_spline *spline;
	if ( method==1 )
	{
		spline = gsl_spline_alloc (gsl_interp_linear, N_dx);
	}
    else if( method==2 )
    {
    	spline = gsl_spline_alloc (gsl_interp_steffen, N_dx);
    }
    else if( method==3 )
	{
		spline = gsl_spline_alloc (gsl_interp_cspline, N_dx);
	}
	else if( method==4 )
	{
		spline = gsl_spline_alloc (gsl_interp_akima, N_dx);
	}	

    //INITIATE INTERPOLATION
    gsl_spline_init(spline, X, U, N_dx);
   	
   	//FIND THE VALUE OF THE SECOND DERIVATIVE OF THE INTERPOLATED FUNCTION AT SOME SPECIFIC x
	double function = gsl_spline_eval_deriv2(spline, x, acc);

	//CLEAN MEMORY
    gsl_spline_free(spline);
    gsl_interp_accel_free(acc);

	return function;
}


int interpolation_root_finding(const gsl_vector *x, void *parameters, gsl_vector *f)
{
	//DEFINITION OF THE VARIABLES
	double point = gsl_vector_get(x,0);

	//DEFINE PARAMETERS FOR INTERPOLATION
	double* X = ((struct interpolation_parameters *)(parameters))->field;
	double* F = ((struct interpolation_parameters *)(parameters))->function;
	int N_dx = ((struct interpolation_parameters *)(parameters))->Npoints;
	int method = ((struct interpolation_parameters *)(parameters))->interpolation_method; 

	struct interpolation_parameters aux;
    aux.field = X;
	aux.function = F;
	aux.Npoints = N_dx;
	aux.interpolation_method = method;

	//GAP EQUATIONS
	double f0 = function_interpolation(point, &aux);

	gsl_vector_set(f,0,f0);

	return GSL_SUCCESS;
}


//CALCULATE THE NUMBER OF MINIMA OF A GIVEN FUNCTION IN "LIST" FORM BY SEACHING FOR ZEROES OF THE DERIVATIVE
int number_of_minima(double* X, double* F, int N_dx, int inter_method)
{
	double* dFdx = new double [N_dx];

	//CALCULATE DERIVATIVE
	struct interpolation_parameters aux_F;
    aux_F.field = X;
    aux_F.function = F;
    aux_F.Npoints = N_dx;
    aux_F.interpolation_method = inter_method;

	for (int i = 0; i < N_dx; ++i)
	{
		dFdx[i] = first_derivative_function_interpolated(X[i], &aux_F);
	}

	int number_roots = 0;
	for (int i = 0; i < N_dx-1; ++i)
	{
		if ( dFdx[i] < 0 && dFdx[i+1]>0 )
		{
			number_roots += 1;
		}
		else if ( dFdx[i] > 0 && dFdx[i+1]<0 )
		{
			number_roots += 1;
		}
	}

	delete [] dFdx;

	return number_roots;
}


//CALCULATING THE EXTREMA OF A GIVEN FUNCTION IN "LIST" FORM BY SEACHING FOR ZEROES OF THE DERIVATIVE
int find_interpolation_extrema(double* X, double* F, int N_dx, int number_roots, double* roots, int inter_method)
{
	double* dFdx = new double [N_dx];

	//CALCULATE DERIVATIVE
	struct interpolation_parameters aux_F;
    aux_F.field = X;
    aux_F.function = F;
    aux_F.Npoints = N_dx;
    aux_F.interpolation_method = inter_method;

	for (int i = 0; i < N_dx; ++i)
	{
		dFdx[i] = first_derivative_function_interpolated(X[i], &aux_F);
	}
	

	int N = 0;
	for (int i = 0; i < N_dx-1; ++i)
	{
		if ( dFdx[i] < 0 && dFdx[i+1]>0 )
		{	
			roots[N] = (X[i]+X[i+1])/2;
			N += 1;
		}
		else if ( dFdx[i] > 0 && dFdx[i+1]<0 )
		{
			roots[N] = (X[i]+X[i+1])/2;
			N += 1;
		}
	}


	struct interpolation_parameters aux_dFdx;
    aux_dFdx.field = X;
	aux_dFdx.function = dFdx;
	aux_dFdx.Npoints = N_dx;
	aux_dFdx.interpolation_method = inter_method;

	for (int i = 0; i < number_roots; ++i)
	{
		find_root(1,1e-10,&roots[i],&aux_dFdx,&interpolation_root_finding);
	}

	delete [] dFdx;

}

