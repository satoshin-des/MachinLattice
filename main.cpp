#include <iostream>
#include <vector>

#include <NTL/vec_ZZ.h>
#include <NTL/mat_ZZ.h>

#include "machin_lattice.hpp"

#define PARAM_C 10

int main(int argc, char **argv)
{
    const int N = argc - 1;
    NTL::mat_ZZ B;
    NTL::vec_ZZ t;
    std::vector<NTL::ZZ> a(N);

    for (long i = 0; i < N; ++i)
    {
        a[i] = NTL::to_ZZ(argv[i + 1]);
    }

    B = makeLattice(a, PARAM_C);
    t = makeTarget(a, PARAM_C);

    NTL::LLL_XD(B);

    std::cout << babai(B, t) << std::endl;

    return 0;
}