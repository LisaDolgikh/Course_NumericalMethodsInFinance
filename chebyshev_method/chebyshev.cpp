#include "chebyshev.hpp"
#include "functions.hpp"

int chebyshev_method(int m, double a, double x0, double *x_sol, 
                    double eps, int max_iter, int *iter_count)
{
    double x = x0;
    double x_prev;
    
    // Если a = 0, то корень 0
    if (fabs(a) < eps)
    {
        *x_sol = 0.0;
        *iter_count = 0;
        return 0;
    }
    
    // Если m = 1, то корень a
    if (m == 1)
    {
        *x_sol = a;
        *iter_count = 0;
        return 0;
    }
    
    for (*iter_count = 0; *iter_count < max_iter; (*iter_count)++)
    {
        x_prev = x;
        
        // Вычисляем t = 1 - a/x^m
        double x_power = pow(x, m);
        double t = 1.0 - a / x_power;
        
        // Вычисляем коэффициенты Чебышева
        double c1 = -1.0 / m;
        double c2 = (1.0 - m) / (2.0 * m * m);
        double c3 = -(1.0 - m) * (1.0 - 2.0 * m) / (6.0 * m * m * m);
        double c4 = (1.0 - m) * (1.0 - 2.0 * m) * (1.0 - 3.0 * m) / (24.0 * m * m * m * m);
        double c5 = -(1.0 - m) * (1.0 - 2.0 * m) * (1.0 - 3.0 * m) * (1.0 - 4.0 * m) /  (120.0 * m * m * m * m * m);
        
        // Итерационная формула Чебышева
        double poly = 1.0 + c1 * t + c2 * t * t + c3 * t * t * t + 
                     c4 * t * t * t * t + c5 * t * t * t * t * t;
        x = x * poly;
        
        // Проверка сходимости по изменению x
        if (fabs(x - x_prev) < eps)
        {
            *x_sol = x;
            return 0; // успешное завершение
        }
        
        // Проверка сходимости по невязке
        double residual = compute_residual(m, a, x);
        printf("x = %e\n", x);
        printf("%e\n\n", residual);
        if (fabs(residual) < eps)
        {
            *x_sol = x;
            return 0; // успешное завершение
        }
    }
    
    *x_sol = x;
    return -1; // превышено максимальное число итераций
}

double compute_residual(int m, double a, double x)
{
    return pow(x, m) - a;
}

void print_solution_info(int m, double a, double x, int iter_count, int error_code)
{
    double residual = compute_residual(m, a, x);
    
    std::cout << std::endl << "=== SOLUTION INFO ===" << std::endl;
    std::cout << "Equation: x^" << m << " - " << a << " = 0" << std::endl;
    std::cout << "Solution: x = " << std::setprecision(15) << x << std::endl;
    std::cout << "Residual = x^m - a: " << residual << std::endl;
    std::cout << "Iterations: " << iter_count << std::endl;
    
    switch (error_code)
    {
        case 0:
            std::cout << "Status: SUCCESS - solution found" << std::endl;
            break;
        case -1:
            std::cout << "Status: WARNING - maximum iterations exceeded" << std::endl;
            break;
        default:
            std::cout << "Status: UNKNOWN ERROR" << std::endl;
            break;
    }
}