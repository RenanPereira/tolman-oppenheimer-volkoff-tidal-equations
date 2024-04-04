#ifndef TOV_H
#define TOV_H

#include<tuple>

using namespace std;


int TOV_EQUATIONS(double , const double , double , void *);

std::vector<tuple<double, double, double> > SOLVE_TOV(double , double , double , double );

std::vector<tuple<double, double, double, double > > build_star_sequence_TOV(double , double , int , double , double);



int TOV_TIDAL_EQUATIONS(double , const double , double , void *);

double K2_love_number(double , double , double );

std::vector<tuple<double, double, double, double, double> > SOLVE_TOV_TIDAL(double , double , double , double );

std::vector<tuple<double, double, double, double, double, double> > build_star_sequence_TOV_TIDAL(double , double , int , double , double );


#endif