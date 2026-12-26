/**
 * Low-level functions for evaluating B-spline basis functions and their derivatives
 * 
 * Use of this source code is governed by a BSD-style license that can be found in
 * the LICENSE file.
 */

#ifndef TINYNURBS_BASIS_H
#define TINYNURBS_BASIS_H

#include "../util/array2.h"
#include "../util/util.h"
#include <algorithm>
#include <vector>

namespace tinynurbs
{

/**
 * Find the span of the given parameter in the knot vector.
 * @param[in] degree Degree of the curve.
 * @param[in] knots Knot vector of the curve.
 * @param[in] u Parameter value.
 * @return Span index into the knot vector such that knots[span] <= u < knots[span + 1] in the interior
*/
template <typename T> int findSpan(unsigned int degree, const std::vector<T> &knots, T u)
{
    // index of last control point
    int n = static_cast<int>(knots.size()) - degree - 2;
    assert(n >= 0);

    // For values of u that lies outside the domain
    if (!(u < knots[n + 1]))
    {
        return n;
    }
    if (u <= knots[degree])
    {
        return degree;
    }

    const auto next = std::upper_bound(knots.begin() + degree, knots.begin() + n + 1, u);
    return static_cast<int>(next - knots.begin()) - 1;
}

namespace internal
{

constexpr unsigned int kSmallDegreeStackLimit = 31;

template <typename T>
void bsplineBasisInto(unsigned int deg, int span, const std::vector<T> &knots, T u, T *N)
{
    T left_stack[kSmallDegreeStackLimit + 1];
    T right_stack[kSmallDegreeStackLimit + 1];
    std::vector<T> left_heap;
    std::vector<T> right_heap;
    T *left = left_stack;
    T *right = right_stack;
    if (deg > kSmallDegreeStackLimit)
    {
        left_heap.resize(deg + 1);
        right_heap.resize(deg + 1);
        left = left_heap.data();
        right = right_heap.data();
    }

    const T *kptr = knots.data();
    N[0] = T(1.0);

    for (int j = 1; j <= static_cast<int>(deg); j++)
    {
        left[j] = u - kptr[span + 1 - j];
        right[j] = kptr[span + j] - u;
        T saved = T(0.0);
        for (int r = 0; r < j; r++)
        {
            const T width = kptr[span + r + 1] - kptr[span + r + 1 - j];
            const T basis = N[r];
            N[r] = saved + (right[r + 1] / width) * basis;
            saved = (left[j - r] / width) * basis;
        }
        N[j] = saved;
    }
}

} // namespace internal

/**
 * Compute a single B-spline basis function
 * @param[in] i The ith basis function to compute.
 * @param[in] deg Degree of the basis function.
 * @param[in] knots Knot vector corresponding to the basis functions.
 * @param[in] u Parameter to evaluate the basis functions at.
 * @return The value of the ith basis function at u.
 */
template <typename T> T bsplineOneBasis(int i, unsigned int deg, const std::vector<T> &U, T u)
{
    int m = static_cast<int>(U.size()) - 1;
    // Special case
    if ((i == 0 && u == U[0]) || (i == m - deg - 1 && u == U[m]))
    {
        return 1.0;
    }
    // Local property ensures that basis function is zero outside span
    if (u < U[i] || u >= U[i + deg + 1])
    {
        return 0.0;
    }
    // Initialize zeroth-degree functions
    T N_stack[internal::kSmallDegreeStackLimit + 1];
    std::vector<T> N_heap;
    T *N = N_stack;
    if (deg > internal::kSmallDegreeStackLimit)
    {
        N_heap.resize(deg + 1);
        N = N_heap.data();
    }
    for (int j = 0; j <= static_cast<int>(deg); j++)
    {
        N[j] = (u >= U[i + j] && u < U[i + j + 1]) ? 1.0 : 0.0;
    }
    // Compute triangular table
    for (int k = 1; k <= static_cast<int>(deg); k++)
    {
        T saved = U[i + k] == U[i] ? T(0) : ((u - U[i]) / (U[i + k] - U[i])) * N[0];
        for (int j = 0; j < static_cast<int>(deg) - k + 1; j++)
        {
            T Uleft = U[i + j + 1];
            T Uright = U[i + j + k + 1];
            if (Uright == Uleft)
            {
                N[j] = saved;
                saved = 0.0;
            }
            else
            {
                const T width = Uright - Uleft;
                const T next = N[j + 1];
                N[j] = saved + ((Uright - u) / width) * next;
                saved = ((u - Uleft) / width) * next;
            }
        }
    }
    return N[0];
}

/**
 * Compute all non-zero B-spline basis functions
 * @param[in] deg Degree of the basis function.
 * @param[in] span Index obtained from findSpan() corresponding the u and knots.
 * @param[in] knots Knot vector corresponding to the basis functions.
 * @param[in] u Parameter to evaluate the basis functions at.
 * @return N Values of (deg+1) non-zero basis functions.
 */
template <typename T>
std::vector<T> bsplineBasis(unsigned int deg, int span, const std::vector<T> &knots, T u)
{
    std::vector<T> N(deg + 1, T(0));
    internal::bsplineBasisInto(deg, span, knots, u, N.data());
    return N;
}

/**
 * Compute all non-zero derivatives of B-spline basis functions
 * @param[in] deg Degree of the basis function.
 * @param[in] span Index obtained from findSpan() corresponding the u and knots.
 * @param[in] knots Knot vector corresponding to the basis functions.
 * @param[in] u Parameter to evaluate the basis functions at.
 * @param[in] num_ders Number of derivatives to compute (num_ders <= deg)
 * @return ders Values of non-zero derivatives of basis functions.
 */
template <typename T>
array2<T> bsplineDerBasis(unsigned int deg, int span, const std::vector<T> &knots, T u,
                          int num_ders)
{
    const size_t stride = deg + 1;
    T left_stack[internal::kSmallDegreeStackLimit + 1];
    T right_stack[internal::kSmallDegreeStackLimit + 1];
    T a_stack[2 * (internal::kSmallDegreeStackLimit + 1)];
    std::vector<T> left_heap, right_heap, a_heap;
    T *left = left_stack;
    T *right = right_stack;
    T *a = a_stack;
    if (deg > internal::kSmallDegreeStackLimit)
    {
        left_heap.resize(stride, T(0.0));
        right_heap.resize(stride, T(0.0));
        a_heap.resize(2 * stride);
        left = left_heap.data();
        right = right_heap.data();
        a = a_heap.data();
    }

    constexpr unsigned int kSmallNduLimit = 15;
    T ndu_stack[(kSmallNduLimit + 1) * (kSmallNduLimit + 1)];
    std::vector<T> ndu_heap;
    T *ndu = ndu_stack;
    if (deg > kSmallNduLimit)
    {
        ndu_heap.resize(stride * stride);
        ndu = ndu_heap.data();
    }

    auto ndu_at = [ndu, stride](int row, int col) -> T & { return ndu[row * stride + col]; };
    auto a_at = [a, stride](int row, int col) -> T & { return a[row * stride + col]; };

    const T *kptr = knots.data();
    T saved = 0.0;

    ndu_at(0, 0) = 1.0;

    for (int j = 1; j <= static_cast<int>(deg); j++)
    {
        left[j] = u - kptr[span + 1 - j];
        right[j] = kptr[span + j] - u;
        saved = 0.0;

        for (int r = 0; r < j; r++)
        {
            // Lower triangle
            const T width = kptr[span + r + 1] - kptr[span + r + 1 - j];
            ndu_at(j, r) = width;
            // Upper triangle
            const T basis = ndu_at(r, j - 1);
            ndu_at(r, j) = saved + (right[r + 1] / width) * basis;
            saved = (left[j - r] / width) * basis;
        }

        ndu_at(j, j) = saved;
    }

    array2<T> ders(num_ders + 1, deg + 1, T(0));

    for (int j = 0; j <= static_cast<int>(deg); j++)
    {
        ders(0, j) = ndu_at(j, deg);
    }

    for (int r = 0; r <= static_cast<int>(deg); r++)
    {
        int s1 = 0;
        int s2 = 1;
        a_at(0, 0) = 1.0;

        for (int k = 1; k <= num_ders; k++)
        {
            T d = 0.0;
            int rk = r - k;
            int pk = deg - k;
            int j1 = 0;
            int j2 = 0;

            if (r >= k)
            {
                a_at(s2, 0) = a_at(s1, 0) / ndu_at(pk + 1, rk);
                d = a_at(s2, 0) * ndu_at(rk, pk);
            }

            if (rk >= -1)
            {
                j1 = 1;
            }
            else
            {
                j1 = -rk;
            }

            if (r - 1 <= pk)
            {
                j2 = k - 1;
            }
            else
            {
                j2 = deg - r;
            }

            for (int j = j1; j <= j2; j++)
            {
                a_at(s2, j) = (a_at(s1, j) - a_at(s1, j - 1)) / ndu_at(pk + 1, rk + j);
                d += a_at(s2, j) * ndu_at(rk + j, pk);
            }

            if (r <= pk)
            {
                a_at(s2, k) = -a_at(s1, k - 1) / ndu_at(pk + 1, r);
                d += a_at(s2, k) * ndu_at(r, pk);
            }

            ders(k, r) = d;

            int temp = s1;
            s1 = s2;
            s2 = temp;
        }
    }

    T fac = static_cast<T>(deg);
    for (int k = 1; k <= num_ders; k++)
    {
        for (int j = 0; j <= static_cast<int>(deg); j++)
        {
            ders(k, j) *= fac;
        }
        fac *= static_cast<T>(deg - k);
    }

    return ders;
}

} // namespace tinynurbs

#endif // TINYNURBS_BASIS_H
