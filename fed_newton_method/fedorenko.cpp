#include "fedorenko.hpp"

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


void compute_alpha_coefficients(double *J, double *alpha)
{
    double norm_grad_f1 = sqrt(J[0]*J[0] + J[1]*J[1]);
    double norm_grad_f2 = sqrt(J[2]*J[2] + J[3]*J[3]);
    
    alpha[0] = norm_grad_f1;
    alpha[1] = norm_grad_f2;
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


double norma(double *F, double *alpha)
{
    double norm = sqrt((1./(alpha[0] * alpha[0]))*F[0]*F[0] + (1./(alpha[1] * alpha[1]))*F[1]*F[1]);
    return norm;

}

int fedorenko_newton_method(double x0, double y0, double *x_sol, double *y_sol, 
                           double eps, int max_iter, int *iter_count, FILE *fout)
{
    double x = x0;
    double y = y0;
    double tau_min = 1e-12;
    double norm_F = 0., new_norm_F = 0.;
    
    double F[2];        // вектор функций
    double J[4];        // матрица Якоби
    double dx[2];       // вектор поправок
    double alpha[2];    // коэффициенты нормирования
    
    fprintf(fout, "%-6s %-15s %-15s %-15s %-15s\n", 
            "Iter", "tau", "x", "y", "norm_F");
    fprintf(fout, "--------------------------------------------------------------------\n");
    
    for (*iter_count = 0; *iter_count < max_iter; (*iter_count)++)
    {
        // Вычисляем вектор функций и матрицу Якоби
        system_equations(x, y, F);
        system_jacobian(x, y, J);

        // Вычисляем коэффициенты нормирования
        compute_alpha_coefficients(J, alpha);

        // Вычисляем новую норму невязки для условия сходимости
        //norm_F = sqrt((1./(alpha[0] * alpha[0]))*F[0]*F[0] + (1./(alpha[1] * alpha[1]))*F[1]*F[1]);
        norm_F = norma(F, alpha);

        // Проверка сходимости по норме невязки
        if (norm_F < eps)
        {
            *x_sol = x;
            *y_sol = y;
            fprintf(fout, "%-6d %-15.6e Точка 1\n",
                    *iter_count, norm_F);
            return 0; // успешное завершение
        }

        // Решаем систему J * dx = -F
        int solve_result = solve_2x2_system(J, F, dx);
        if(solve_result != 0)
        {
            *x_sol = x;
            *y_sol = y;
            fprintf(fout, "%-6d %-15.6e Точка 2\n",
                    *iter_count, norm_F);
            return -2; // вырожденная матрица Якоби
        }
        
        // Поиск оптимального tau методом дробления шага
        double tau = 1.0;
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
            system_jacobian(x_new, y_new, J);
            compute_alpha_coefficients(J, alpha);
            //new_norm_F = sqrt((1./(alpha[0] * alpha[0]))*F[0]*F[0] + (1./(alpha[0] * alpha[0]))*F[1]*F[1]);
            new_norm_F = norma(F, alpha);

            // Печать информации о текущем tau
            fprintf(fout, "%-6d %-15.6e %-15.6e %-15.6e %-15.6e\n",
                    *iter_count, tau, x_new, y_new, new_norm_F);
            
            if (new_norm_F < norm_F)
            {
                fprintf(fout, "%-6d norm_F =%-15.6e \n",
                    *iter_count, norm_F);
                fprintf(fout, "%-6d new_norm_F =%-15.6e \n",
                    *iter_count, new_norm_F);
                tau_found = 1;
                break; // условие выполнено - шаг улучшает решение
            }
            
            tau *= 0.5; // уменьшаем шаг
            tau_iter++;
            
            if (tau_iter > max_iter) // защита от бесконечного цикла
            {
                fprintf(fout, "%-6d %-15.6e Точка 4\n",
                    *iter_count, norm_F);
                break;
            }
        }
           
        if (!tau_found)
        {
            fprintf(fout, "%-6d %-15.6e Точка 5\n",
                    *iter_count, norm_F);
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
            fprintf(fout, "%-6d %-15.6e Точка 6\n",
                    *iter_count, norm_F);
            *x_sol = x;
            *y_sol = y;
            return 0; // успешное завершение
        }

        fprintf(fout, "--------------------------------------------------------------------\n");
    }
    
    *x_sol = x;
    *y_sol = y;
    return -1; // превышено максимальное число итераций
}



void print_solution_info(double x, double y, int iter_count, int error_code)
{
    double F[2];        // вектор функций
    double J[4];        // матрица Якоби
    double alpha[2];    // коэффициенты нормирования
    
    system_equations(x, y, F);
    system_jacobian(x, y, J);
    compute_alpha_coefficients(J, alpha);
    //double residual = sqrt((1./(alpha[0] * alpha[0]))*F[0]*F[0] + (1./(alpha[0] * alpha[0]))*F[1]*F[1]);
    double residual = norma(F, alpha);

    std::cout << std::endl << "=== SOLUTION INFO ===" << std::endl;
    std::cout << "x = " << std::setprecision(15) << x << std::endl;
    std::cout << "y = " << std::setprecision(15) << y << std::endl;
    std::cout << "Residual norm: " << residual << std::endl;
    std::cout << "Iterations: " << iter_count << std::endl;
    std::cout << "Detailed iteration info saved to 'fedorenko_out.txt'" << std::endl;
    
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