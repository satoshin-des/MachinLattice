#include <cstdlib>
#include <iostream>
#include <vector>
#include <string>

#include <NTL/vec_ZZ.h>
#include <NTL/mat_ZZ.h>

#include "machin_lattice.hpp"

#define PARAM_C 10

int main(int argc, char **argv)
{
    long i;
    const int N = 5;
    NTL::mat_ZZ B;
    NTL::vec_ZZ t;
    std::vector<NTL::ZZ> a(N);
    NTL::vec_ZZ p;
    long double S;
    std::string eq_str;
    std::string tex_str;
    NTL::ZZ prod;

    srand((unsigned int)time(nullptr));

    for (;;)
    {
        for (i = 0; i < N; ++i)
        {
            a[i] = NTL::to_ZZ(rand() % 1000 + 1);
        }

        B = makeLattice(a, PARAM_C);
        t = makeTarget(a, PARAM_C);

        NTL::LLL_XD(B);

        p = babai(B, t);

        eq_str = "";
        tex_str = "";
        S = 0;
        prod = 1;
        for (i = 0; i < N; ++i)
        {
            prod *= p[i];

            if (p[i] < 0)
            {
                eq_str += std::to_string(NTL::to_int(p[i])) + " * atan(1 / " + std::to_string(NTL::to_int(a[i])) + ")";
                tex_str += std::to_string(NTL::to_int(p[i])) + " \\arctan\\left(\\frac{1}{" + std::to_string(NTL::to_int(a[i])) + "}\\right)";
            }
            else if (p[i] > 0)
            {
                eq_str += "+" + std::to_string(NTL::to_int(p[i])) + " * atan(1 / " + std::to_string(NTL::to_int(a[i])) + ")";
                tex_str += "+" + std::to_string(NTL::to_int(p[i])) + " \\arctan\\left(\\frac{1}{" + std::to_string(NTL::to_int(a[i])) + "}\\right)";
            }
            S += static_cast<long double>(NTL::to_double(p[i])) * atanl(1.0L / static_cast<long double>(NTL::to_double(a[i])));
        }

        if ((fabsl(S - acosl(-1) / 4) < 1e-16) && (prod != 0))
        {
            std::cout << fabsl(S - acosl(-1) / 4) << std::endl;
            std::cout << eq_str << std::endl;
            std::cout << tex_str << std::endl;
        }
    }

    return 0;
}