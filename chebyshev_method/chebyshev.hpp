#ifndef _CHEBYSHEV_HPP_
#define _CHEBYSHEV_HPP_

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <cmath>
#include <cstring>
#include <cerrno>
#include <iomanip>

#define EPS 1e-15
#define MAX_ITER 100

// Метод Чебышева для уравнения x^m - a = 0
int chebyshev_method(int m, double a, double x0, double *x_sol, 
                    double eps, int max_iter, int *iter_count);

// Вспомогательные функции
void print_solution_info(int m, double a, double x, int iter_count, int error_code);
double compute_residual(int m, double a, double x);

#endif
