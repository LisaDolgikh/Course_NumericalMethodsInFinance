#ifndef _FEDORENKO_HPP_
#define _FEDORENKO_HPP_

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <cmath>
#include <cstring>
#include <cerrno>
#include <iomanip>

#define EPS 1e-15
#define MAX_ITER 50

// Система уравнений
void system_equations(double x, double y, double *F);
void system_jacobian(double x, double y, double *J); // одномерный массив для матрицы 2x2

// Модификация Федоренко метода Ньютона
int fedorenko_newton_method(double x0, double y0, double *x_sol, double *y_sol, 
                           double eps, int max_iter, int *iter_count, FILE *fout);

// Решение СЛАУ 2x2
int solve_2x2_system(double *J, double *F, double *dx);

// Вычисление коэффициентов нормирования
void compute_alpha_coefficients(double *J, double *alpha);
double norma(double *F, double *alpha);


// Вспомогательные функции
void print_solution_info(double x, double y, int iter_count, int error_code);

#endif
