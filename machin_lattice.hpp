#ifndef MACHIN_LATTICE_HPP
#define MACHIN_LATTICE_HPP

#include <iostream>
#include <vector>
#include <numbers>

#include <NTL/ZZ.h>
#include <NTL/RR.h>
#include <NTL/vec_ZZ.h>
#include <NTL/mat_ZZ.h>
#include <NTL/vec_RR.h>
#include <NTL/mat_RR.h>
#include <NTL/LLL.h>

/**
 * @brief Compute GSO-informations
 *
 * @param basis lattice basis matrix
 * @param bs GSO-vectors
 * @param mu GSO-coefficient matrix
 */
void GramSchmidt(const NTL::mat_ZZ &basis, NTL::mat_RR &bs, NTL::mat_RR &mu)
{
    const long d = basis.NumRows();
    bs.SetDims(d, basis.NumCols());
    mu.SetDims(d, d);

    for (long i = 0, j; i < d; ++i)
    {
        mu[i][i] = 1;
        bs[i] = NTL::conv<NTL::vec_RR>(basis[i]);
        for (j = 0; j < i; ++j)
        {
            mu[i][j] = (NTL::conv<NTL::vec_RR>(basis[i]) * bs[j]) / (bs[j] * bs[j]);
            bs[i] -= mu[i][j] * bs[j];
        }
    }
}

/**
 * @brief Make lattice for Machin-typed formula
 *
 * @param a a_i's
 * @param c precision parameter
 * @return NTL::mat_ZZ lattice basis matrix
 */
NTL::mat_ZZ makeLattice(const std::vector<NTL::ZZ> &a, const long c)
{
    const long n = a.size();
    NTL::mat_ZZ B;

    B.SetDims(n, n + 1);
    for (long i = 0; i < n; ++i)
    {
        B[i][i] = 1;
        B[i][n] = roundl(powl(10, c) * atanl(1.0L / NTL::to_double(a[i])));
    }

    return B;
}

/**
 * @brief make target vector
 *
 * @param a
 * @param c
 * @return NTL::vec_ZZ target vector
 */
NTL::vec_ZZ makeTarget(const std::vector<NTL::ZZ> &a, const long c)
{
    const long n = a.size();
    NTL::vec_ZZ t;

    t.SetLength(n + 1);
    t[n] = roundl(powl(10, c) * acosl(-1) * 0.25L);

    return t;
}

/**
 * @brief Babai's nearest plane algorithm
 *
 * @param basis lattice basis matrix
 * @param t target vector
 * @return NTL::vec_ZZ the approx solution
 */
NTL::vec_ZZ babai(const NTL::mat_ZZ &basis, const NTL::vec_ZZ &t)
{
    const long n = basis.NumRows();
    NTL::vec_ZZ w;
    NTL::mat_RR bs;
    NTL::mat_RR mu;

    GramSchmidt(basis, bs, mu);

    w = t;
    for (long i = n - 1; i > -1; --i)
    {
        w -= NTL::RoundToZZ((NTL::conv<NTL::vec_RR>(w) * bs[i]) / (bs[i] * bs[i])) * basis[i];
    }

    return t - w;
}

#endif // !MACHIN_LATTICE_HPP