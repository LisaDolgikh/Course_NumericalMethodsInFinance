#include "functions.hpp"

int main(int argc, char *argv[]) 
{
    int N; // число узлов по x
    int number_fun = 1; // номер тестовой функции
    double x_a, x_b;
    double m_0 = 0., m_N = 0.;
    
    double *nodes_x, *nodes_f, *nodes_m, *massive_w;
    // Технические массивы для прогонки
    double *a, *b, *c, *f, *alpha, *beta; 

    double *memory = nullptr;

    FILE *file = nullptr;
    FILE *fout = nullptr;
    const char *filename_in = nullptr;
    const char *filename_out_0 = "out_0.txt";
    const char *filename_out_1 = "out_1.txt";
    int mode = 0; // 0 - обычные веса, 1 - адаптивные

    // Вариант 1: N filename mode (argc = 5)
    // Вариант 2: N number_fun x_a x_b mode (argc = 6)

    if (argc == 4 || argc == 6) 
    {
        if (toInt(argv[1], &N) != 0 || N < 2)
        {
            std::cerr << "Wrong parameter 'N'" << std::endl;
            return -1;
        }

        // Разделение логики по количеству аргументов
        bool from_file = (argc == 4);

        if(from_file) // Чтение из файла
        {
            filename_in = argv[2];
            // Считываем mode
            if (toInt(argv[3], &mode) != 0 || mode < 0 || mode > 1)
            {
                std::cerr << "Wrong parameter 'mode'" << std::endl;
                return -1;
            }

            file = fopen(filename_in, "r");
            if (!file)
            {
                std::cerr << "Can not open file " << filename_in << std::endl;
                return -1;
            }
        }
        else // Аналитическое задание (argc == 6)
        {
            if (toInt(argv[2], &number_fun) != 0 || number_fun < 0 || number_fun > 3)
            {
                std::cerr << "Wrong parameter 'number_fun'" << std::endl;
                return -1;
            }

            if (toDouble(argv[3], &x_a) != 0)
            {
                std::cerr << "Wrong parameter 'x_a'" << std::endl;
                return -1;
            }

            if (toDouble(argv[4], &x_b) != 0 || ! (x_a < x_b))
            {
                std::cerr << "Wrong parameter 'x_b'" << std::endl;
                return -1;
            }

            // Считываем mode
            if (toInt(argv[5], &mode) != 0 || mode < 0 || mode > 1)
            {
                std::cerr << "Wrong parameter 'mode'" << std::endl;
                return -1;
            }
        }
        if(mode)
        {
            fout = fopen(filename_out_1, "w");
            if (!fout)
            {
                std::cerr << "Can not open file " << filename_out_1 << std::endl;
                return -1;
            }  
        }
        else
        {
            fout = fopen(filename_out_0, "w");
            if (!fout)
            {
                std::cerr << "Can not open file " << filename_out_0 << std::endl;
                return -1;
            }  
        }
          
        
        try
        {
            memory = new double[10 * (N + 1)];

            if (memory == nullptr)
            {
                std::cerr << "Can't allocate memory" << std::endl;
                return -1;
            }
            
            nodes_x = memory;               // size = N + 1
            nodes_f = nodes_x + (N + 1);    // size = N + 1
            nodes_m = nodes_f + (N + 1);    // size = N + 1

            // технические массивы для метода прогонки
            a = nodes_m + (N + 1);  // size = N + 1
            b = a + (N + 1);        // size = N + 1
            c = b + (N + 1);        // size = N + 1
            f = c + (N + 1);        // size = N + 1

            alpha = f + (N + 1);      // size = N + 1
            beta = alpha + (N + 1);   // size = N + 1
            massive_w = beta + (N+1); // size = N + 1

            if(from_file)
            {
                if (read_data_from_file(file, nodes_x, nodes_f, massive_w, N) != 0)
                {
                    std::cerr << "Can't read data from file " << filename_in << std::endl;
                    return -1;
                }
                fclose(file);
                
                // Если режим адаптивный, мы пересчитываем веса, начиная с тех, что были в файле
                if (mode == 1) 
                {
                    compute_weights(N, nodes_x, nodes_f, massive_w);
                }
                // Если mode == 0, оставляем веса как есть из файла
            }
            else // Равноотстоящие узлы
            {
                double tmp = (x_b - x_a) / N;
            
                for(int i = 0; i <= N; i++)
                {
                    nodes_x[i] = x_a + i * tmp;
                    nodes_f[i] = fun(number_fun, nodes_x[i]); 
                    massive_w[i] = 1.; 
                }

                // Если включен адаптивный режим, пересчитываем веса
                if (mode == 1)
                {
                    compute_weights(N, nodes_x, nodes_f, massive_w);
                }

                // Находим производные на границах
                fun_derivative(number_fun, x_a, x_b, m_0, m_N);
            }

            // Метод прогонки (решение СЛАУ для моментов)
            a[0] = 0.;
            b[0] = 0.;
            c[0] = 1.;
            f[0] = m_0;

            a[N] = 0.;
            c[N] = 1.;
            f[N] = m_N;
            b[N] = 0.;

            for(int i = 1; i < N; i++)
            {
                a[i] = -massive_w[i] / (nodes_x[i] - nodes_x[i-1]);
                b[i] = -massive_w[i+1] / (nodes_x[i+1] - nodes_x[i]);
                c[i] = -2. * (a[i] + b[i]);

                f[i] = 3. * (massive_w[i] *(nodes_f[i] - nodes_f[i-1]) / ((nodes_x[i] - nodes_x[i-1]) * (nodes_x[i] - nodes_x[i-1])) +
                 massive_w[i+ 1]*(nodes_f[i+1] - nodes_f[i]) / ((nodes_x[i+1] - nodes_x[i]) * (nodes_x[i+1] - nodes_x[i])));
            }
                
            sweep_method(a, b, c, f, nodes_m, alpha, beta, N);

            // Вывод весов для отладки
            for(int i = 0; i <= N; i++)
            {
                std::cout << massive_w[i] << " ";
            }
            std::cout << std::endl;

            // Запись результатов
            if(from_file)
            {
                write_from_file_to_file(fout, nodes_x, nodes_f, nodes_m, N, 3);
            }
            else 
            {
                write_to_file(fout, nodes_x, nodes_f, nodes_m, N, 3, number_fun);
            }

            fclose(fout);
            
        }
        catch (std::bad_alloc &)
        {
            std::cerr << "Memory allocation error"<<std::endl;
            return -2;
        }
        catch (...)
        {
            std::cerr << "Unknown error..." << std::endl;
            delete[] memory;
            return -2;
        }
        delete[] memory;
    }
    else 
    {
        fprintf(stderr, "Wrong parameters.\nUsage:\n1) N filename mode\n2) N number_fun x_a x_b mode\n(mode: 0 - default weights, 1 - adaptive)\n");
        manual(argv[0]);
        return -1;
    }
    return 0;
}

void fun_derivative(int number_fun, double x_a, double x_b, double& deriv_a, double& deriv_b)
{
    // Вычисляем производные в точках x_a и x_b
    switch(number_fun)
    {
        case 0: // f(x) = 0
            deriv_a = 0;
            deriv_b = 0;
            break;
        case 1: // f(x) = 2x^3 - 3x^2
            // f'(x) = 6x^2 - 6x
            deriv_a = 6. * x_a * x_a - 6. * x_a;
            deriv_b = 6. * x_b * x_b - 6. * x_b;
            break;
        case 2: // f(x) = x^2(x-1)^2
            // f'(x) = 2x(1-x)(1-2x)
            deriv_a = 2. * x_a * (1. - x_a)*(1. -2. * x_a);
            deriv_b = 2. * x_b * (1. - x_b)*(1. - 2. * x_b);
            break;
        case 3: // f(x) = exp(x^2(x-1)^2)
            // f'(x) = 2x(1-x)(1-2x) * exp(x^2(x-1)^2)
            {
                double exponent_a = x_a * x_a * (x_a - 1.) * (x_a - 1.);
                double exponent_b = x_b * x_b * (x_b - 1.) * (x_b - 1.);
                deriv_a = 2. * x_a * (1. - x_a) * (1. - 2. * x_a) * exp(exponent_a);
                deriv_b = 2. * x_b * (1. - x_b) * (1. - 2. * x_b) * exp(exponent_b);
            }
            break;
        default:
            deriv_a = 0;
            deriv_b = 0;
    }
}

void manual (const char *str)
{
    const char *txt = 
        "Functions:                                     \n"
        "f0(x)=0 / your_test                      	    \n"
        "f1(x)=(2*x*x*x - 3*x*x)                        \n"
        "f2(x)=x*x*(x-1.)*(x-1.)                        \n"
        "f3(x)=exp(x*x*(x-1.)*(x-1.))                   \n";
    fprintf(stderr, "Input: %s N fileneme mode OR N number_fun x_a x_b mode \n%s\n", str, txt);
}