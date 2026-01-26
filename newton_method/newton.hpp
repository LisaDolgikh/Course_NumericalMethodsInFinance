#ifndef _NEWTON_HPP_
#define _NEWTON_HPP_

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <cmath>
#include <cstring>
#include <cerrno>
#include <iomanip>

#define EPS 1e-15
#define MAX_ITER 100

// Система уравнений
void system_equations(double x, double y, double *F);
void system_jacobian(double x, double y, double *J); // одномерный массив для матрицы 2x2

// Метод Ньютона для системы
int newton_system_method(double x0, double y0, double *x_sol, double *y_sol, 
                        double eps, int max_iter, int *iter_count);

// Решение СЛАУ 2x2
int solve_2x2_system(double *J, double *F, double *dx);

// Вспомогательные функции
void print_solution_info(double x, double y, int iter_count, int error_code);

#endif



