#include "functions.hpp"


int main(int argc, char *argv[]) 
{
    int N; //число узлов по x
    int number_fun = 1; // номер тестовой функции
    double x_a, x_b;
    double m_0 = 0., m_N = 0.;
    double *nodes_x, *nodes_f, *nodes_m;

    double *a, *b, *c, *f, *alpha, *beta; // в массиве y храним значения m_i

    double *memory = nullptr;

    FILE *file = nullptr;
    FILE *fout = nullptr;
    const char *filename_in = nullptr;
    const char *filename_out = "out.txt";

    fout = fopen(filename_out, "w");
    if (!fout)
    {
        std::cerr << "Can not open file " << filename_out << std::endl;
        return -1;
    }    

    if (argc == 4 || argc == 5) 
    {
        if (toInt(argv[1], &N) != 0 || N < 2)
        {
            std::cerr << "Wrong parameter 'N' for 'x'" << std::endl;
            return -1;
        }

        if (toInt(argv[2], &number_fun) != 0 || number_fun < 1 || number_fun > 3)
        {
            std::cerr << "Wrong parameter 'number_fun'" << std::endl;
            return -1;
        }

        if(argc == 4) // считываем узлы из файла
        {
            filename_in = argv[3];
            //printf("%s", filename_in);
            file = fopen(filename_in, "r");
            if (!file)
            {
                std::cerr << "Can not open file  " << filename_in << std::endl;
                return -1;
            }
        }

        else // равноотстоящие узлы на отрезке [a, b]
        {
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

        }
        
        
        // метод прогонки
        try
        {
            memory = new double[9 * (N + 1)];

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
            b = a + (N + 1);   // size = N + 1
            c = b + (N + 1);   // size = N + 1
            f = c + (N + 1);   // size = N + 1

            alpha = f + (N + 1);      // size = N + 1
            beta = alpha + (N + 1);   // size = N + 1

            if(argc == 4) // считываем узлы из файла
            {
                for(int i = 0; i <= N; i++)
                {
                    if(fscanf(file, "%lf", &nodes_x[i]) != 1)
                    {
                        std::cerr << "Can't read data from file" << filename_in << std::endl;
                        return -1;
                    }
                }
                fclose(file);
            }
            else // равноотстоящие узлы на отрезке [a, b]
            {
                double tmp = (x_b - x_a) / N;
            
                for(int i = 0; i <= N; i++)
                {
                    nodes_x[i] = x_a + i * tmp;
                }
            }
            
            for(int  i= 0; i <= N; i++)
            {
                nodes_f[i] = fun(number_fun, nodes_x[i]); 
            }

            if(argc == 4)
            {
                x_a = nodes_x[0];
                x_b = nodes_x[N];
            }
            // находим m_0 и m_N
            fun_derivative(number_fun, x_a, x_b, m_0, m_N);

            // начинаем метод прогонки

            a[0] = 0.;
            b[0] = 0.;
            c[0] = 1.;
            //f[0] = 0.;
            f[0] = m_0;

            a[N] = 0.;
            c[N] = 1.;
            //f[N] = 0.;
            f[N] = m_N;
            b[N] = 0.;

            for(int i = 1; i < N; i++)
            {
                a[i] = -1. / (nodes_x[i] - nodes_x[i-1]);
                b[i] = -1. / (nodes_x[i+1] - nodes_x[i]);
                c[i] = -2. * (a[i] + b[i]);

                f[i] = 3. * ((nodes_f[i] - nodes_f[i-1]) / ((nodes_x[i] - nodes_x[i-1]) * (nodes_x[i] - nodes_x[i-1])) +
                 (nodes_f[i+1] - nodes_f[i]) / ((nodes_x[i+1] - nodes_x[i]) * (nodes_x[i+1] - nodes_x[i])));
            }
                
            sweep_method(a, b, c, f, nodes_m, alpha, beta, N);
            write_to_file(fout, nodes_x, nodes_f, nodes_m, N, 3, number_fun);

            fclose(fout);
            
        }
        catch (std::bad_alloc &)
        {
            std::cerr << "Memory allocation error"<<std::endl;
            return -2;
        }

        catch (const char* error) 
        {
            std::cerr << "Ошибка: " << error << std::endl;
        }

        catch(...)
        {
            std::cerr << "Unknown error..." << std::endl;
            delete[] memory;
            return -2;
        }
        delete[] memory;
    }
    else 
    {
        fprintf(stderr, "Wrong extra parameters. Must be: N number_fun fileneme  OR  N number_fun x_a x_b\n");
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
    fprintf(stderr, "Input: %s N number_fun fileneme OR N number_fun x_a x_b \n%s\n", str, txt);
}