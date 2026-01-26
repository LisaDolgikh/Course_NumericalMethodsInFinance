#include "functions.hpp"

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

/*double cubic_spline_x(double x, double *nodes_x, double *nodes_f, double *y, int N)
{
    if (x < nodes_x[0] || x > nodes_x[N - 1]) 
    {
        throw "Точка x находится вне диапазона узлов";
    }
    
    int i = 0;
    // Поиск интервала, содержащего x
    for (; i < N; ++i) 
    {
        if (x >= nodes_x[i] && x < nodes_x[i+1]) 
        {
            break;
        }
    }
    
    // Если x совпадает с последним узлом
    if (i == N - 1) 
    {
        return nodes_f[N - 1];
    }
    
    i = i + 1;
    double x_1 = nodes_x[i-1];
    double x_2 = nodes_x[i];
    double h = x_2 - x_1;
    
    // Вычисление по формуле для интервала [x_{i-1}, x_i]
    double dx1 = x - x_1;
    double dx2 = x - x_2;
    
    double tmp1 = dx1 * dx1 * (-2.0 * dx2 + h) / (h * h * h) * nodes_f[i];
    double tmp2 = dx2 * dx2 * (2.0 * dx1 + h) / (h * h * h) * nodes_f[i-1];
    double tmp3 = dx1 * dx1 * dx2 / (h * h) * y[i];
    double tmp4 = dx2 * dx2 * dx1 / (h * h) * y[i - 1];
    
    return tmp1 + tmp2 + tmp3 + tmp4;
}*/

/*double cubic_spline_i(double *nodes_x, double *nodes_f, double *y, int N, int i, int j)
{
    double x_1 = nodes_x[i-1];
    double x_2 = nodes_x[i];
    double h = x_2 - x_1;
    double x = x_1 + j * h / 4.;
    
    // Вычисление по формуле для интервала [x_{i-1}, x_i]
    double dx1 = x - x_1;
    double dx2 = x - x_2;
    
    double tmp1 = dx1 * dx1 * (-2.0 * dx2 + h) / (h * h * h) * nodes_f[i];
    double tmp2 = dx2 * dx2 * (2.0 * dx1 + h) / (h * h * h) * nodes_f[i-1];
    double tmp3 = dx1 * dx1 * dx2 / (h * h) * y[i];
    double tmp4 = dx2 * dx2 * dx1 / (h * h) * y[i - 1];
    
    return tmp1 + tmp2 + tmp3 + tmp4;
}*/
