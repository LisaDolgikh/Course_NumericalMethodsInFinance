#include "functions.hpp"

double fun(int number_fun, double x)
{
    switch(number_fun)
    {
        case 0:
            return - (exp(100*x)-1)/(exp(100)-1);
        case 1:
            return (2*x*x*x - 3*x*x);
        case 2:
            return x*x*(x-1.)*(x-1.);

        case 3:
            return exp(x*x*(x-1.)*(x-1.));

        default:
            return 0;

    }
}

int toInt(const char *str, int *value) 
{
    long result;
    char *e;
    errno = 0;
    result = strtol(str, &e, 10);

    if (errno != 0 || *e != '\0') 
        return -1;

    if (INT_MIN <= result && result <= INT_MAX) 
    {
        *value = (int) result;
        return 0;
    }
    return -1;
}

int toDouble(const char *str, double *value) 
{
    char *e;

    errno = 0;

    *value = strtod(str, &e);

    if (errno != 0 || *e != '\0') 
    {
        return -1;
    }

    return 0;
}
