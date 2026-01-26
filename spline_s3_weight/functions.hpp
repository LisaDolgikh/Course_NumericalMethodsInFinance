#ifndef _FUNCTIONS_HPP_    
#define _FUNCTIONS_HPP_

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <cstring>
#include <cmath>
#include <cerrno>
#include <climits>
#include <iomanip>


#define PI 3.14159265358979323846
#define EPS 1e-14
#define E 2.71828182845904523536

double fun(int number_fun, double x);
void fun_derivative(int number_fun, double x_a, double x_b, double& deriv_a, double& deriv_b);

int sweep_method(double *a, double *b, double *c, double *f, double *y, double *alpha, double *beta, int N);
double loc_cubic_spline(double x1, double x2, double f1, double f2, double m1, double m2, double x);

void compute_weights(int N, double* nodes_x, double* nodes_f, double* massive_w);

void write_to_file(FILE *fout, double *nodes_x, double *nodes_f, double *nodes_m, int N, int k, int number_fun);
void write_from_file_to_file(FILE *fout, double *nodes_x, double *nodes_f, double *nodes_m, int N, int k);
int read_data_from_file(FILE *file, double *nodes_x, double *nodes_f, double *massive_w, int N);


int toInt(const char *str, int *value);
int toDouble(const char *str, double *value);

void manual (const char *str);

#endif
