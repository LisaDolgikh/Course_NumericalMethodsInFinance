#include "newton_tau.hpp"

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

int newton_tau_method(double x0, double y0, double *x_sol, double *y_sol, 
                     double eps, int max_iter, double tau_min, int *iter_count,
                     FILE *fout)
{
    double x = x0;
    double y = y0;
    
    double F[2];        // вектор функций
    double J[4];        // матрица Якоби
    double dx[2];       // вектор поправок
    
    double norm_f, norm_f_new;
    
    for (*iter_count = 0; *iter_count < max_iter; (*iter_count)++)
    {
        // Вычисляем вектор функций в текущей точке
        system_equations(x, y, F);
        norm_f = sqrt(F[0]*F[0] + F[1]*F[1]);
        
        // Печать начальной информации для итерации
        fprintf(fout, "%-6d %-15.6e %-15.6e %-15.6e %-15.6e\n",
                *iter_count, 0.0, x, y, norm_f);
        
        // Проверка сходимости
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
        
        // Поиск оптимального τ методом дробления шага
        double tau = 1.0; // начинаем с полного шага Ньютона
        double x_new, y_new;
        int tau_found = 0;
        int tau_iter = 0;
        
        while (tau >= tau_min)
        {
            // Пробуем новый шаг
            x_new = x + tau * dx[0];
            y_new = y + tau * dx[1];
            
            // Проверяем улучшение
            system_equations(x_new, y_new, F);
            norm_f_new = sqrt(F[0]*F[0] + F[1]*F[1]);
            
            // Печать информации о текущем tau
            fprintf(fout, "%-6d %-15.6e %-15.6e %-15.6e %-15.6e\n",
                    *iter_count, tau, x_new, y_new, norm_f_new);
            
            if (norm_f_new < norm_f)
            {
                tau_found = 1;
                break; // условие выполнено - шаг улучшает решение
            }
            
            tau *= 0.5; // уменьшаем шаг
            tau_iter++;
            
            if (tau_iter > 50) // защита от бесконечного цикла
            {
                break;
            }
        }
        
        if (!tau_found)
        {
            *x_sol = x;
            *y_sol = y;
            return -3; // не удалось найти подходящий шаг
        }
        
        // Обновляем решение
        x = x_new;
        y = y_new;
        
        // Дополнительная проверка сходимости по изменению решения
        double norm_dx = fabs(tau * dx[0]) + fabs(tau * dx[1]);
        if (norm_dx < eps)
        {
            *x_sol = x;
            *y_sol = y;
            return 0; // успешное завершение
        }
        
        // Разделитель между итерациями для удобства чтения
        fprintf(fout, "------------------------------------------------------------\n");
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
    std::cout << "Residual norm: " << residual << std::endl;
    std::cout << "Iterations: " << iter_count << std::endl;
    std::cout << "Detailed iteration info saved to 'out.txt'" << std::endl;
    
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
        case -3:
            std::cout << "Status: ERROR - cannot find suitable step size" << std::endl;
            break;
        default:
            std::cout << "Status: UNKNOWN ERROR" << std::endl;
            break;
    }
}