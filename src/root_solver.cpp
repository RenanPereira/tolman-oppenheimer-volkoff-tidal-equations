#include <gsl/gsl_vector.h>
#include <gsl/gsl_multiroots.h>


//FUNCTION THAT CALCULATE MULTI-ROOTS
void find_root (int n_eqs, double precision, double* x_init, void* params, int placeholder_f(const gsl_vector*, void*, gsl_vector*)){
	//SET NUMBER OF EQUATIONS
	size_t dim = n_eqs;

	const gsl_multiroot_fsolver_type *T;
	gsl_multiroot_fsolver *s;
	

	//CHOOSE ROOT FINDING METHOD
	T = gsl_multiroot_fsolver_hybrids;
	//T = gsl_multiroot_fsolver_hybrid;
	//T = gsl_multiroot_fsolver_dnewton;
	//T = gsl_multiroot_fsolver_broyden;

	//ALLOCATE MEMORY
	s = gsl_multiroot_fsolver_alloc(T,dim);		

	gsl_vector *x = gsl_vector_alloc(dim);

	//SET INITIAL GUESS
	for (int i = 0; i < dim; ++i) gsl_vector_set(x,i,x_init[i]);	
	
	//SET SYSTEM OF EQUATIONS THAT WILL ENTER IN THE METHOD
	gsl_multiroot_function f = {placeholder_f, dim, params};

	//SET UP METHOD
	gsl_multiroot_fsolver_set (s, &f, x);

	//START ITERATION
	int counter = 0;
	int status = GSL_CONTINUE;

	while (status == GSL_CONTINUE && counter < 1000){

		++counter;
		status = gsl_multiroot_fsolver_iterate(s);

		if (status) break;

		status = gsl_multiroot_test_residual (s->f, precision);
	}

	//SET SOLUTIONS TO INITIAL VECTOR
	for (int i = 0; i < dim; ++i) x_init[i] = gsl_vector_get(s->x, i);

	//FREE MEMORY
	gsl_multiroot_fsolver_free(s);
	gsl_vector_free(x);
}


