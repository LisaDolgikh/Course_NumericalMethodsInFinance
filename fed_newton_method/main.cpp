#include "fedorenko.hpp"
#include "functions.hpp"

int main(int argc, char *argv[])
{
    double x0 = 2.0, y0 = 3.0; 
    double epsilon = 1e-10;
    int max_iter = MAX_ITER;
    const char *filename_out = "fedorenko_out.txt";
    
    double x_sol, y_sol;       // решение
    int iter_count;           // счетчик итераций
    int error_code;           // код ошибки

    // Обработка параметров командной строки
    if (argc == 1)
    {
        // Используем значения по умолчанию
    }
    else if (argc == 2 || argc == 3)
    {
        // Чтение epsilon из argv[1]
        if (toDouble(argv[1], &epsilon) != 0 || !(epsilon > 0))
        {
            std::cerr << "Wrong parameter 'epsilon'" << std::endl;
            manual(argv[0]);
            return -1;
        }
        
        // Чтение max_iter из argv[2] (если есть)
        if (argc >= 3)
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
    
    // Открываем файл для записи
    FILE *fout = fopen(filename_out, "w");
    if (!fout)
    {
        std::cerr << "Can not open file " << filename_out << std::endl;
        return -4;
    }
    
    // Вывод информации о решаемой задаче
    std::cout << "Solving system with Fedorenko-modified Newton method:" << std::endl;
    std::cout << "f1(x,y) = x^5 + y^4 - 2 = 0" << std::endl;
    std::cout << "f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0" << std::endl;
    std::cout << "Initial approximation: (" << x0 << ", " << y0 << ")" << std::endl;
    std::cout << "Epsilon: " << epsilon << std::endl;
    std::cout << "Max iterations: " << max_iter << std::endl;
    std::cout << "Output file: " << filename_out << std::endl;
    
    try
    {
        // Вызов модифицированного метода Федоренко
        error_code = fedorenko_newton_method(x0, y0, &x_sol, &y_sol, 
                                           epsilon, max_iter, &iter_count, fout);
        
        // Закрываем файл
        fclose(fout);
        
        // Вывод результатов
        print_solution_info(x_sol, y_sol, iter_count, error_code);
        
        // Возврат соответствующих кодов ошибок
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
        fclose(fout);
        return -1;
    }
    catch (...)
    {
        std::cerr << "Unknown error occurred" << std::endl;
        fclose(fout);
        return -1;
    }
    
    return 0;
}


void manual(const char *prog_name)
{
    const char *txt = 
        "Fedorenko-modified Newton method for solving nonlinear system:\n\n"
        "System of equations:\n"
        "f1(x,y) = x^5 + y^4 - 2 = 0\n"
        "f2(x,y) = (x-2)^3 + (y-2)^3 + 16 = 0\n\n"
        "Features:\n"
        "  - Uses alpha-norm: ||F||_alpha = sqrt(alpha₁·F₁² + alpha₂·F₂²)\n"
        "  - alpha coefficients based on gradient norms\n"
        "  - Adaptive step size control with ε parameter\n\n"
        "Usage:\n"
        "  %s [epsilon] [max_iter]\n\n"
        "Parameters:\n"
        "  epsilon  - accuracy (default: 1e-10)\n"
        "  max_iter - maximum iterations (default: 100)\n\n"
        "Examples:\n"
        "  %s                    # use defaults\n"
        "  %s 1e-12             # specify epsilon only\n"
        "  %s 1e-12 50          # all parameters\n";
    
    fprintf(stderr, txt, prog_name, prog_name, prog_name);
}