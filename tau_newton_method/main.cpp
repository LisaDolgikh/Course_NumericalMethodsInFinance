#include "newton_tau.hpp"
#include "functions.hpp"

int main(int argc, char *argv[])
{
    double x0 = 2.0, y0 = 3.0; 
    double epsilon = 1e-10;
    int max_iter = MAX_ITER;
    double tau_min = TAU_MIN;
    const char *filename_out = "out.txt";
    
    double x_sol, y_sol;       // решение
    int iter_count;           // счетчик итераций
    int error_code;           // код ошибки

    // Обработка параметров командной строки
    if (argc == 1)
    {
        // Используем значения по умолчанию
    }
    else if ( argc == 2 || argc == 3 || argc == 4)
    {
        if (toDouble(argv[1], &epsilon) != 0 || !(epsilon > 0))
        {
            std::cerr << "Wrong parameter 'epsilon'" << std::endl;
            manual(argv[0]);
            return -1;
        }
        
        if (argc > 2)
        {
            if (toInt(argv[2], &max_iter) != 0 || max_iter <= 0)
            {
                std::cerr << "Wrong parameter 'max_iter'" << std::endl;
                manual(argv[0]);
                return -1;
            }
        }

        if (argc > 3)
        {
            if (toDouble(argv[3], &tau_min) != 0 || !(tau_min > 0))
            {
                std::cerr << "Wrong parameter 'tau_min'" << std::endl;
                manual(argv[0]);
                return -1;
            }
        }
    }
    else
    {
        fprintf(stderr, "Wrong number of parameters\n");
        manual(argv[0]);
        return -1;
    }

    // Открываем файл для записи в main.cpp
    FILE *fout = fopen(filename_out, "w");
    if (!fout)
    {
        std::cerr << "Can not open file " << filename_out << std::endl;
        return -4;
    }

     fprintf(fout, "%-6s %-15s %-15s %-15s %-15s\n", 
            "Iter", "tau", "x", "y", "residual");
    fprintf(fout, "------------------------------------------------------------\n");
    
    // Вывод информации о решаемой задаче
    std::cout << "Solving system of equations with tau-Newton method:" << std::endl;
    std::cout << "f1(x,y) = x^5 + y^4 - 2 = 0" << std::endl;
    std::cout << "f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0" << std::endl;
    std::cout << "Initial approximation: (" << x0 << ", " << y0 << ")" << std::endl;
    std::cout << "Epsilon: " << epsilon << std::endl;
    std::cout << "Max iterations: " << max_iter << std::endl;
    std::cout << "Min step size (tau_min): " << tau_min << std::endl;
    std::cout << "Output file: " << filename_out << std::endl;
    
    try
    {
        // Вызов метода Ньютона с регулировкой шага
        error_code = newton_tau_method(x0, y0, &x_sol, &y_sol, 
                                     epsilon, max_iter, tau_min, &iter_count,
                                     fout);

        fclose(fout);
        
        // Вывод результатов
        print_solution_info(x_sol, y_sol, iter_count, error_code);
        
        if (error_code == -2)
        {
            return -2; // вырожденная матрица
        }
        else if (error_code == -3)
        {
            return -3; // не удалось найти подходящий шаг
        }
        else if (error_code == -1) 
        {
            return -1; // превышено число итераций
        }
    }
    catch (const char* error)
    {
        std::cerr << "Error: " << error << std::endl;
        return -1;
    }
    catch (...)
    {
        std::cerr << "Unknown error occurred" << std::endl;
        return -1;
    }
    
    return 0;
}


void manual(const char *prog_name)
{
    const char *txt = 
        "Newton's method with step size control (tau-method):\n\n"
        "System of equations:\n"
        "f1(x,y) = x^5 + y^4 - 2 = 0\n"
        "f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0\n\n"
        "Usage:\n"
        "  %s [epsilon] [max_iter] [tau_min]\n\n"
        "Parameters:\n"
        "  epsilon  - accuracy (default: 1e-10)\n"
        "  max_iter - maximum iterations (default: 100)\n"
        "  tau_min  - minimum step size (default: 1e-8)\n\n"
        "Output:\n"
        "  Detailed iteration info saved to 'out.txt'\n\n"
        "Examples:\n"
        "  %s                          # use defaults\n"
        "  %s 1e-12                    # specify epsilon only\n"
        "  %s 1e-12 50                 # epsilon and max_iter\n"
        "  %s 1e-12 50 1e-10           # all parameters\n";
    
    fprintf(stderr, txt, prog_name, prog_name, prog_name, prog_name);
}