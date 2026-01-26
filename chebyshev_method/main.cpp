#include "chebyshev.hpp"
#include "functions.hpp"

int main(int argc, char *argv[])
{
    int m = 0;
    double a = 0.0;
    double epsilon = 1e-10;
    int max_iter = MAX_ITER;
    double x0 = 1.0;
    
    double x_sol;           // решение
    int iter_count;         // счетчик итераций
    int error_code;         // код ошибки

    // Обработка параметров командной строки
    if (argc < 3 || argc > 4 )
    {
        fprintf(stderr, "Wrong number of parameters\n");
        manual(argv[0]);
        return -1;
    }
    
    // Обязательные параметры: m и a
    if (toInt(argv[1], &m) != 0 || m <= 0)
    {
        std::cerr << "Wrong parameter 'm' - must be natural number" << std::endl;
        manual(argv[0]);
        return -1;
    }
    
    if (toDouble(argv[2], &a) != 0 || a < 0)
    {
        std::cerr << "Wrong parameter 'a' - must be non-negative number" << std::endl;
        manual(argv[0]);
        return -1;
    }
    
    if (argc > 3)
    {
        if (toDouble(argv[3], &x0) != 0 || !(x0 > 0) )
        {
            std::cerr << "Wrong parameter 'x0' - must be positive number" << std::endl;
            manual(argv[0]);
            return -1;
        }
    }
    
    // Вывод информации о решаемой задаче
    std::cout << "Solving equation: x^" << m << " - " << a << " = 0" << std::endl;
    std::cout << "Initial approximation: " << x0 << std::endl;
    std::cout << "Epsilon: " << epsilon << std::endl;
    std::cout << "Max iterations: " << max_iter << std::endl;
    
    try
    {
        // Вызов метода Чебышева
        error_code = chebyshev_method(m, a, x0, &x_sol, epsilon, max_iter, &iter_count);
        
        // Вывод результатов
        print_solution_info(m, a, x_sol, iter_count, error_code);
        
        if (error_code == -1) 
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
        "Chebyshev's method for solving equation: x^m - a = 0\n\n"
        "Usage:\n"
        "  %s m a [x0]\n\n"
        "Parameters:\n"
        "  m        - natural number, power (required)\n"
        "  a        - non-negative number (required)\n"
        "  x0       - initial approximation (default: 1.0)\n\n"
        "Examples:\n"
        "  %s 2 4                  # square root of 4\n"
        "  %s 3 8 2.0     # all parameters specified\n";
    
    fprintf(stderr, txt, prog_name, prog_name, prog_name, prog_name);
}
