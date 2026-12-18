/* ln|Gamma(x)| through the reentrant lgamma_r: lgamma writes the global
 * signgam, a data race when special functions run in OpenMP threads. */
#define _DEFAULT_SOURCE
#define _REENTRANT
#include <math.h>

double fortnum_lgamma(double x)
{
    int sign;
    return lgamma_r(x, &sign);
}
