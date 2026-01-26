#include "newton.hpp"

void system_equations(double x, double y, double *F)
{
    // f1(x,y) = x^5 + y^4 - 2 = 0
    F[0] = x*x*x*x*x + y*y*y*y - 2.0;
    
    // f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0
    F[1] = (x-2.)*(x-2.)*(x-2.) + (y-2.)*(y-2.)*(y-2.) + 16.0;
}

void system_jacobian(double x, double y, double *J)
{
    // J[0] = df1/dx = 5x^4
    J[0] = 5.0 *x*x*x*x;
    
    // J[1] = df1/dy = 4y^3
    J[1] = 4.0 *y*y*y;
    
    // J[2] = df2/dx = 3(x-2)^2
    J[2] = 3.0 * (x-2.)*(x-2.);
    
    // J[3] = df2/dy = 3(y-2)^2
    J[3] = 3.0 * (y-2.)*(y-2.);
}

int solve_2x2_system(double *J, double *F, double *dx)
{
    // Решаем систему J * dx = -F
    // Матрица J хранится как [J00, J01, J10, J11]
    
    double det = J[0] * J[3] - J[1] * J[2];
    
    if (fabs(det) < EPS)
    {
        return -1; // вырожденная матрица
    }
    
    // dx = J^(-1) * (-F)
    dx[0] = (-F[0] * J[3] - J[1] * (-F[1])) / det;
    dx[1] = (J[0] * (-F[1]) - (-F[0]) * J[2]) / det;
    
    return 0;
}

int newton_system_method(double x0, double y0, double *x_sol, double *y_sol, 
                        double eps, int max_iter, int *iter_count)
{
    double x = x0;
    double y = y0;
    
    double F[2];    // вектор функций
    double J[4];    // матрица Якоби 2x2 (хранится как одномерный массив)
    double dx[2];   // вектор поправок
    
    double norm_f, norm_dx;
    
    for (*iter_count = 0; *iter_count < max_iter; (*iter_count)++)
    {
        // Вычисляем вектор функций
        system_equations(x, y, F);
        
        // Проверка сходимости по норме вектора функций
        norm_f = sqrt(F[0]*F[0] + F[1]*F[1]);
        if (norm_f < eps)
        {
            *x_sol = x;
            *y_sol = y;
            return 0; // успешное завершение
        }
        
        // Вычисляем матрицу Якоби
        system_jacobian(x, y, J);
        
        // Решаем систему J * dx = -F
        int solve_result = solve_2x2_system(J, F, dx);
        if (solve_result != 0)
        {
            *x_sol = x;
            *y_sol = y;
            return -2; // вырожденная матрица Якоби
        }
        
        // Обновляем решение
        x += dx[0];
        y += dx[1];
        
        // Проверка сходимости по норме приращения
        norm_dx = sqrt(dx[0]*dx[0] + dx[1]*dx[1]);
        if (norm_dx < eps)
        {
            *x_sol = x;
            *y_sol = y;
            return 0; // успешное завершение
        }
    }
    
    *x_sol = x;
    *y_sol = y;
    return -1; // превышено максимальное число итераций
}

void print_solution_info(double x, double y, int iter_count, int error_code)
{
    double F[2];
    system_equations(x, y, F);
    double residual = sqrt(F[0]*F[0] + F[1]*F[1]);
    
    std::cout << std::endl << "=== SOLUTION INFO ===" << std::endl;
    std::cout << "x = " << std::setprecision(15) << x << std::endl;
    std::cout << "y = " << std::setprecision(15) << y << std::endl;
    //std::cout << "Function values: f1 = " << F[0] << ", f2 = " << F[1] << std::endl;
    std::cout << "Residual norm: " << residual << std::endl;
    std::cout << "Iterations: " << iter_count << std::endl;
    
    switch (error_code)
    {
        case 0:
            std::cout << "Status: SUCCESS - solution found" << std::endl;
            break;
        case -1:
            std::cout << "Status: WARNING - maximum iterations exceeded" << std::endl;
            break;
        case -2:
            std::cout << "Status: ERROR - singular Jacobian matrix" << std::endl;
            break;
        default:
            std::cout << "Status: UNKNOWN ERROR" << std::endl;
            break;
    }
}