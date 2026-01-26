#include "functions.hpp"

void compute_weights(int N, double* nodes_x, double* nodes_f, double* massive_w)
{
    double eps = 1e-6; 
    double one_over_eps = 1.0 / eps;


    // --- Прямой проход (слева направо) ---
    for (int i = 1; i < N; i++)
    {
        double h_i = nodes_x[i] - nodes_x[i-1];     // h_i
        double h_ip1 = nodes_x[i+1] - nodes_x[i];   // h_{i+1}

        double diff_i = (nodes_f[i] - nodes_f[i-1]) / h_i;      // f[x_{i-1}, x_i]
        double diff_ip1 = (nodes_f[i+1] - nodes_f[i]) / h_ip1;  // f[x_i, x_{i+1}]

        // Строго проверяем монотонность (> EPS)
        if (diff_i * diff_ip1 > EPS) 
        {
            // Данные монотонны, проверяем условия Теоремы 4.2
            // Текущий вес w_i (это massive_w[i])
            double w_curr = massive_w[i];
            // Пытаемся положить w_{i+1} = w_i
            double w_next = w_curr;
            
            // Защита от деления на ноль, если diff_ip1 очень мал
            if (fabs(diff_ip1) > EPS)
            {
                // Условие 1: (w_{i+1}/w_i) * (h_i / h_{i+1}) >= (diff_i / diff_ip1) - 2
                // Отсюда w_{i+1} >= w_i * (h_{i+1}/h_i) * (...)
                double val1 = (diff_i / diff_ip1) - 2.0;
                double bound1 = w_curr * (h_ip1 / h_i) * val1;

                //Обычно мы увеличивают веса, чтобы сгладить (убрать "выброс").
                // Поэтому ориентируемся на нижнюю границу для w_{i+1}.
                if (w_next < bound1)
                {
                    massive_w[i+1] = bound1;
                }
            }
        }
        // Если монотонности нет (экстремум) или плато (0), веса оставляем 1.0 (или сбрасываем)
    }

    // Ограничиваем веса после прямого прохода
    for(int i = 0; i <= N; i++)
    {
        if (massive_w[i] < eps) massive_w[i] = eps;
        if (massive_w[i] > one_over_eps) massive_w[i] = one_over_eps;
    }

    // --- Обратный проход (справа налево) ---
    // Это нужно, чтобы подготовить веса ПЕРЕД резким скачком
    for (int i = N - 1; i > 0; i--)
    {
        double h_i = nodes_x[i] - nodes_x[i-1];
        double h_ip1 = nodes_x[i+1] - nodes_x[i];

        double diff_i = (nodes_f[i] - nodes_f[i-1]) / h_i;
        double diff_ip1 = (nodes_f[i+1] - nodes_f[i]) / h_ip1;

        if (diff_i * diff_ip1 > EPS) 
        {
            double w_next = massive_w[i+1];

            // Используем второе условие теоремы для w_i через w_{i+1}
            // (w_i / w_{i+1}) * (h_{i+1} / h_i) >= (diff_ip1 / diff_i) - 2
            // w_i >= w_{i+1} * (h_i / h_{i+1}) * (...)
            
            if (fabs(diff_i) > EPS)
            {
                double val2 = (diff_ip1 / diff_i) - 2.0;
                double bound2 = w_next * (h_i / h_ip1) * val2;

                if (massive_w[i] < bound2)
                {
                    massive_w[i] = bound2;
                }
            }
        }
    }

    // Финальное ограничение
    for(int i = 0; i <= N; i++)
    {
        if (massive_w[i] < eps) massive_w[i] = eps;
        if (massive_w[i] > one_over_eps) massive_w[i] = one_over_eps;
    }
}
/*
void compute_weights(int N, double* nodes_x, double* nodes_f, double* massive_w)
{
    // Инициализация весов единицами и epsilon
    double eps = 1e-6; 
    double one_over_eps = 1.0 / eps;

    // Проходим по внутренним узлам и выстраиваем веса
    // massive_w[i] соответствует интервалу [x_{i-1}, x_i]
    // Начинаем с первого интервала, где w_1 = 1.0 (уже задано)
    
    for (int i = 1; i < N; i++)
    {
        double h_i = nodes_x[i] - nodes_x[i-1];      // h_i
        double h_ip1 = nodes_x[i+1] - nodes_x[i];    // h_{i+1}

        double diff_i = (nodes_f[i] - nodes_f[i-1]) / h_i;       // f[x_{i-1}, x_i]
        double diff_ip1 = (nodes_f[i+1] - nodes_f[i]) / h_ip1;   // f[x_i, x_{i+1}]

        // Проверяем монотонность данных: производные должны быть одного знака и не ноль
        if (diff_i * diff_ip1 > EPS) 
        {
            // Данные монотонны, проверяем условия Теоремы 4.2
            // Текущий вес w_i (это massive_w[i])
            double w_curr = massive_w[i];
            
            // Пытаемся положить w_{i+1} = w_i
            double w_next = w_curr;

            // Условие 1: (w_{i+1}/w_i) * (h_i / h_{i+1}) >= (diff_i / diff_ip1) - 2
            // Отсюда w_{i+1} >= w_i * (h_{i+1}/h_i) * (...)
            double val1 = (diff_i / diff_ip1) - 2.0;
            double bound1 = w_curr * (h_ip1 / h_i) * val1;

            // Условие 2: (w_i/w_{i+1}) * (h_{i+1} / h_i) >= (diff_ip1 / diff_i) - 2
            // Отсюда w_{i+1} <= w_i * (h_{i+1}/h_i) / (...) - это верхняя граница,
            // но алгоритм предлагает "заменять оценки на равенства" для выбора следующего веса,
            // если условие нарушается. Обычно мы увеличиваем веса, чтобы сгладить (убрать "выброс").
            // Поэтому ориентируемся на нижнюю границу для w_{i+1}.

            if (w_next < bound1)
            {
                w_next = bound1;
            }
            
            // Применяем ограничения на вес: eps <= w <= 1/eps
            if (w_next < eps) w_next = eps;
            if (w_next > one_over_eps) w_next = one_over_eps;

            massive_w[i+1] = w_next;
        }
        else
        {
            // Если монотонность нарушается (экстремум) или плато,
            // начинаем новый участок монотонности с единичного веса.
            massive_w[i+1] = 1.0;
        }
    }
}
*/
int sweep_method(double *a, double *b, double *c, double *f, double *y, double *alpha, double *beta, int N) 
{
    /* На самом деле, система должна иметь размер N+1, здесь обозначения из лекций Чижонкова*/
    alpha[0] = 0;
    beta[0] = 0;

    alpha[1] = b[0] / c[0];
    beta[1] = f[0] / c[0];
    for(int i = 1; i < N; i++)
    {
        alpha[i + 1] = b[i]                   / (c[i] - a[i] * alpha[i]);
        beta[i + 1] = (f[i] + a[i] * beta[i]) / (c[i] - a[i] * alpha[i]);
    }

    y[N] = (f[N] + a[N] * beta[N]) / (c[N] - a[N] * alpha[N]);

    for(int i = N - 1; i > -1; i--)
    {
        y[i] = alpha[i + 1] * y[i + 1] + beta[i + 1]; 
        // printf("y%d %lf  \n\n", i, y[i]);
    }
    return 1;
}

double loc_cubic_spline(double x1, double x2, double f1, double f2, double m1, double m2, double x)
{
    double h = x2 - x1;

    double dx1 = x - x1;
    double dx2 = x - x2;

    double tmp1 = dx2 * dx2 * dx1 / (h * h);
    double tmp2 = dx1 * dx1 * dx2 / (h * h);
    double tmp3 = dx2 * dx2 * (2.0 * dx1 + h) / (h * h * h);
    double tmp4 = dx1 * dx1 * (-2.0 * dx2 + h) / (h * h * h);

    double res = tmp1 * m1 + tmp2 * m2 + tmp3 * f1 + tmp4 * f2;

	return res;
}

void write_to_file(FILE *fout, double *nodes_x, double *nodes_f, double *nodes_m, int N, int k, int number_fun)
{
    double h =1., x = 1., tmp = 0.;

    for(int i = 0; i < N; i++)
    {
        h = (nodes_x[i+1] - nodes_x[i]) / (double)(k+1);
        for(int j = 0; j <= k; j++)
        {
            x = nodes_x[i] + j * h;
            tmp = loc_cubic_spline(nodes_x[i], nodes_x[i+1], nodes_f[i], nodes_f[i+1], nodes_m[i], nodes_m[i+1], x);
            fprintf(fout,"%20.15e %20.15e %20.15e\n", x, fun(number_fun, x), tmp);

        }
    }

    x = nodes_x[N];
    tmp = loc_cubic_spline(nodes_x[N-1], nodes_x[N], nodes_f[N-1], nodes_f[N], nodes_m[N-1], nodes_m[N], x);
    fprintf(fout,"%20.15e %20.15e %20.15e\n", x, fun(number_fun, x), tmp);    
}

void write_from_file_to_file(FILE *fout, double *nodes_x, double *nodes_f, double *nodes_m, int N, int k)
{
    double h =1., x = 1., tmp = 0.;

    for(int i = 0; i < N; i++)
    {
        h = (nodes_x[i+1] - nodes_x[i]) / (double)(k+1);

        x = nodes_x[i];
        tmp = loc_cubic_spline(nodes_x[i], nodes_x[i+1], nodes_f[i], nodes_f[i+1], nodes_m[i], nodes_m[i+1], x);
        fprintf(fout,"%20.15e %20.15e %20.15e\n", x, nodes_f[i], tmp);

        for(int j = 1; j <= k; j++)
        {
            x = nodes_x[i] + j * h;
            tmp = loc_cubic_spline(nodes_x[i], nodes_x[i+1], nodes_f[i], nodes_f[i+1], nodes_m[i], nodes_m[i+1], x);
            fprintf(fout,"%20.15e %s %20.15e\n", x, "Nan", tmp);

        }
    }

    x = nodes_x[N];
    tmp = loc_cubic_spline(nodes_x[N-1], nodes_x[N], nodes_f[N-1], nodes_f[N], nodes_m[N-1], nodes_m[N], x);
    fprintf(fout,"%20.15e %20.15e %20.15e\n", x, nodes_f[N], tmp);    

}



int read_data_from_file(FILE *file, double *nodes_x, double *nodes_f, double *massive_w, int N) 
{
    for (int i = 0; i <= N; i++) 
    {
        // Читаем три double значения из файла, игнорируя пробелы
        int count = fscanf(file, "%lf %lf %lf", &nodes_x[i], &nodes_f[i], &massive_w[i]);
        
        if (count != 3) 
        {
            std::cerr << "Can't read data from file " << " at line " << i+1 << std::endl;
            fclose(file);
            return -1;
        }
    }
    
    return 0; // Успешное завершение
}
