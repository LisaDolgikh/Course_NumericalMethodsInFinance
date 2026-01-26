#include "newton.hpp"
#include "functions.hpp"

int main(int argc, char *argv[])
{
    double x0 = 2.0, y0 = 3.0; 
    double epsilon = 1e-10;
    int max_iter = MAX_ITER;
    
    double x_sol, y_sol;       // решение
    int iter_count;           // счетчик итераций
    int error_code;           // код ошибки

    // Обработка параметров командной строки
    if (argc == 1)
    {
        // Используем значения по умолчанию
    }
    else if ( argc == 2 || argc == 3)
    {
        
        // Опциональные параметры
        if (argc > 1)
        {
            if (toDouble(argv[1], &epsilon) != 0 || !(epsilon > 0))
            {
                std::cerr << "Wrong parameter 'epsilon'" << std::endl;
                manual(argv[0]);
                return -1;
            }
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
    }
    else
    {
        fprintf(stderr, "Wrong number of parameters\n");
        manual(argv[0]);
        return -1;
    }
    
    // Вывод информации о решаемой задаче
    std::cout << "Solving system of equations:" << std::endl;
    std::cout << "f1(x,y) = x^5 + y^4 - 2 = 0" << std::endl;
    std::cout << "f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0" << std::endl;
    std::cout << "Initial approximation: (" << x0 << ", " << y0 << ")" << std::endl;
    std::cout << "Epsilon: " << epsilon << std::endl;
    std::cout << "Max iterations: " << max_iter << std::endl;
    
    try
    {
        // Вызов метода Ньютона для системы
        error_code = newton_system_method(x0, y0, &x_sol, &y_sol, 
                                        epsilon, max_iter, &iter_count);
        
        // Вывод результатов
        print_solution_info(x_sol, y_sol, iter_count, error_code);
        
        if (error_code == -2)
        {
            return -2; // вырожденная матрица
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
        "Newton's method for solving nonlinear system:\n\n"
        "System of equations:\n"
        "f1(x,y) = x^5 + y^4 - 2 = 0\n"
        "f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0\n\n"
        "Usage:\n"
        "  %s epsilon max_iter\n\n"
        "Parameters:\n"
        "  epsilon  - accuracy (default: 1e-10)\n"
        "  max_iter - maximum iterations (default: 100)\n\n"
        "Examples:\n"
        "  %s                    # use defaults\n"
        "  %s 1e-12 50           # all parameters\n";
    
    fprintf(stderr, txt, prog_name, prog_name, prog_name, prog_name);
}