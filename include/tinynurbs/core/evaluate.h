/**
 * Core functionality for evaluating points, derivatives and related
 * quantities on NURBS curves and surfaces.
 *
 * Use of this source code is governed by a BSD-style license that can be found in
 * the LICENSE file.
 */

#ifndef TINYNURBS_EVALUATE_H
#define TINYNURBS_EVALUATE_H

#include "../util/util.h"
#include "basis.h"
#include "curve.h"
#include "glm/glm.hpp"
#include "surface.h"
#include "tinynurbs/util/array2.h"
#include <algorithm>
#include <cmath>
#include <tuple>
#include <vector>

namespace tinynurbs
{

/////////////////////////////////////////////////////////////////////

namespace internal
{

template <typename T>
glm::vec<3, T> scaleDirection(glm::vec<3, T> vector)
{
    const T scale = std::max({std::abs(vector.x), std::abs(vector.y), std::abs(vector.z)});
    if (scale != T(0))
    {
        vector /= scale;
    }
    return vector;
}

template <typename T>
glm::vec<3, T> normalFromDerivatives(const array2<glm::vec<3, T>> &derivatives)
{
    const auto dv = scaleDirection(derivatives(0, 1));
    const auto du = scaleDirection(derivatives(1, 0));
    const auto normal = scaleDirection(glm::cross(dv, du));
    const T length = glm::length(normal);
    return length == T(0) ? normal : normal / length;
}

/**
 * Evaluate point on a nonrational NURBS curve
 * @param[in] degree Degree of the given curve.
 * @param[in] knots Knot vector of the curve.
 * @param[in] control_points Control points of the curve.
 * @param[in] u Parameter to evaluate the curve at.
 * @return point Resulting point on the curve at parameter u.
 */
template <int dim, typename T>
glm::vec<dim, T> curvePoint(unsigned int degree, const std::vector<T> &knots,
                            const std::vector<glm::vec<dim, T>> &control_points, T u)
{
    // Initialize result to 0s
    glm::vec<dim, T> point(T(0));

    // Find span and corresponding non-zero basis functions
    int span = findSpan(degree, knots, u);
    T N_stack[kSmallDegreeStackLimit + 1];
    std::vector<T> N_heap;
    T *N = N_stack;
    if (degree > kSmallDegreeStackLimit)
    {
        N_heap.resize(degree + 1);
        N = N_heap.data();
    }
    bsplineBasisInto(degree, span, knots, u, N);

    // Compute point
    const int base = span - static_cast<int>(degree);
    for (unsigned int j = 0; j <= degree; j++)
    {
        point += static_cast<T>(N[j]) * control_points[base + static_cast<int>(j)];
    }
    return point;
}

/**
 * Evaluate derivatives of a non-rational NURBS curve
 * @param[in] degree Degree of the curve
 * @param[in] knots Knot vector of the curve.
 * @param[in] control_points Control points of the curve.
 * @param[in] num_ders Number of times to derivate.
 * @param[in] u Parameter to evaluate the derivatives at.
 * @return curve_ders Derivatives of the curve at u.
 * E.g. curve_ders[n] is the nth derivative at u, where 0 <= n <= num_ders.
 */
template <int dim, typename T>
std::vector<glm::vec<dim, T>> curveDerivatives(unsigned int degree, const std::vector<T> &knots,
                                               const std::vector<glm::vec<dim, T>> &control_points,
                                               int num_ders, T u)
{

    typedef glm::vec<dim, T> tvecn;
    using std::vector;

    std::vector<glm::vec<dim, T>> curve_ders;
    curve_ders.resize(num_ders + 1);

    // Assign higher order derivatives to zero
    for (int k = degree + 1; k <= num_ders; k++)
    {
        curve_ders[k] = tvecn(0.0);
    }

    // Find the span and corresponding non-zero basis functions & derivatives
    int span = findSpan(degree, knots, u);
    array2<T> ders = bsplineDerBasis<T>(degree, span, knots, u, num_ders);

    // Compute first num_ders derivatives
    int du = num_ders < static_cast<int>(degree) ? num_ders : static_cast<int>(degree);
    for (int k = 0; k <= du; k++)
    {
        curve_ders[k] = tvecn(0.0);
        for (int j = 0; j <= static_cast<int>(degree); j++)
        {
            curve_ders[k] += static_cast<T>(ders(k, j)) * control_points[span - degree + j];
        }
    }
    return curve_ders;
}

/**
 * Evaluate point on a nonrational NURBS surface
 * @param[in] degree_u Degree of the given surface in u-direction.
 * @param[in] degree_v Degree of the given surface in v-direction.
 * @param[in] knots_u Knot vector of the surface in u-direction.
 * @param[in] knots_v Knot vector of the surface in v-direction.
 * @param[in] control_points Control points of the surface in a 2d array.
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return point Resulting point on the surface at (u, v).
 */
template <int dim, typename T>
glm::vec<dim, T> surfacePoint(unsigned int degree_u, unsigned int degree_v,
                              const std::vector<T> &knots_u, const std::vector<T> &knots_v,
                              const array2<glm::vec<dim, T>> &control_points, T u, T v)
{

    // Initialize result to 0s
    glm::vec<dim, T> point(T(0.0));

    // Find span and non-zero basis functions
    int span_u = findSpan(degree_u, knots_u, u);
    int span_v = findSpan(degree_v, knots_v, v);

    T Nu_stack[kSmallDegreeStackLimit + 1];
    T Nv_stack[kSmallDegreeStackLimit + 1];
    std::vector<T> Nu_heap, Nv_heap;
    T *Nu = Nu_stack;
    T *Nv = Nv_stack;
    if (degree_u > kSmallDegreeStackLimit)
    {
        Nu_heap.resize(degree_u + 1);
        Nu = Nu_heap.data();
    }
    if (degree_v > kSmallDegreeStackLimit)
    {
        Nv_heap.resize(degree_v + 1);
        Nv = Nv_heap.data();
    }
    bsplineBasisInto(degree_u, span_u, knots_u, u, Nu);
    bsplineBasisInto(degree_v, span_v, knots_v, v, Nv);

    const int base_u = span_u - static_cast<int>(degree_u);
    const int base_v = span_v - static_cast<int>(degree_v);
    for (int l = 0; l <= static_cast<int>(degree_v); l++)
    {
        glm::vec<dim, T> temp(0.0);
        for (int k = 0; k <= static_cast<int>(degree_u); k++)
        {
            temp += static_cast<T>(Nu[k]) * control_points(base_u + k, base_v + l);
        }

        point += static_cast<T>(Nv[l]) * temp;
    }
    return point;
}

/**
 * Evaluate derivatives on a non-rational NURBS surface
 * @param[in] degree_u Degree of the given surface in u-direction.
 * @param[in] degree_v Degree of the given surface in v-direction.
 * @param[in] knots_u Knot vector of the surface in u-direction.
 * @param[in] knots_v Knot vector of the surface in v-direction.
 * @param[in] control_points Control points of the surface in a 2D array.
 * @param[in] num_ders Number of times to differentiate
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @param[out] surf_ders Derivatives of the surface at (u, v).
 */
template <int dim, typename T>
array2<glm::vec<dim, T>>
surfaceDerivatives(unsigned int degree_u, unsigned int degree_v, const std::vector<T> &knots_u,
                   const std::vector<T> &knots_v, const array2<glm::vec<dim, T>> &control_points,
                   unsigned int num_ders, T u, T v)
{

    array2<glm::vec<dim, T>> surf_ders(num_ders + 1, num_ders + 1, glm::vec<dim, T>(0.0));

    // Set higher order derivatives to 0
    for (int k = degree_u + 1; k <= num_ders; k++)
    {
        for (int l = degree_v + 1; l <= num_ders; l++)
        {
            surf_ders(k, l) = glm::vec<dim, T>(0.0);
        }
    }

    // Find span and basis function derivatives
    int span_u = findSpan(degree_u, knots_u, u);
    int span_v = findSpan(degree_v, knots_v, v);
    array2<T> ders_u = bsplineDerBasis(degree_u, span_u, knots_u, u, num_ders);
    array2<T> ders_v = bsplineDerBasis(degree_v, span_v, knots_v, v, num_ders);

    // Number of non-zero derivatives is <= degree
    unsigned int du = std::min(num_ders, degree_u);
    unsigned int dv = std::min(num_ders, degree_v);

    glm::vec<dim, T> temp_stack[kSmallDegreeStackLimit + 1];
    std::vector<glm::vec<dim, T>> temp_heap;
    glm::vec<dim, T> *temp = temp_stack;
    if (degree_v > kSmallDegreeStackLimit)
    {
        temp_heap.resize(degree_v + 1);
        temp = temp_heap.data();
    }
    const int base_u = span_u - static_cast<int>(degree_u);
    const int base_v = span_v - static_cast<int>(degree_v);
    // Compute derivatives
    for (int k = 0; k <= static_cast<int>(du); k++)
    {
        for (int s = 0; s <= static_cast<int>(degree_v); s++)
        {
            temp[s] = glm::vec<dim, T>(0.0);
            for (int r = 0; r <= static_cast<int>(degree_u); r++)
            {
                temp[s] += static_cast<T>(ders_u(k, r)) * control_points(base_u + r, base_v + s);
            }
        }

        int dd = std::min(static_cast<int>(num_ders) - k, static_cast<int>(dv));

        for (int l = 0; l <= dd; l++)
        {
            for (int s = 0; s <= static_cast<int>(degree_v); s++)
            {
                surf_ders(k, l) += ders_v(l, s) * temp[s];
            }
        }
    }
    return surf_ders;
}

} // namespace internal

/////////////////////////////////////////////////////////////////////

/**
Evaluate point on a nonrational NURBS curve
@param[in] crv Curve object
@param[in] u Parameter to evaluate the curve at.
@return point Resulting point on the curve at parameter u.
*/
template <typename T> glm::vec<3, T> curvePoint(const Curve<T> &crv, T u)
{
    return internal::curvePoint(crv.degree, crv.knots, crv.control_points, u);
}

/**
 * Evaluate point on a rational NURBS curve
 * @param[in] crv RationalCurve object
 * @param[in] u Parameter to evaluate the curve at.
 * @return point Resulting point on the curve.
 */
template <typename T> glm::vec<3, T> curvePoint(const RationalCurve<T> &crv, T u)
{
    typedef glm::vec<4, T> tvecnp1;

    int span = findSpan(crv.degree, crv.knots, u);
    T N_stack[internal::kSmallDegreeStackLimit + 1];
    std::vector<T> N_heap;
    T *N = N_stack;
    if (crv.degree > internal::kSmallDegreeStackLimit)
    {
        N_heap.resize(crv.degree + 1);
        N = N_heap.data();
    }
    internal::bsplineBasisInto(crv.degree, span, crv.knots, u, N);

    tvecnp1 pointw(T(0));
    const int base = span - static_cast<int>(crv.degree);
    for (unsigned int j = 0; j <= crv.degree; j++)
    {
        const int idx = base + static_cast<int>(j);
        pointw += static_cast<T>(N[j]) *
                  util::cartesianToHomogenous(crv.control_points[idx], crv.weights[idx]);
    }

    // Convert back to cartesian coordinates
    return util::homogenousToCartesian(pointw);
}

/**
 * Evaluate derivatives of a non-rational NURBS curve
 * @param[in] crv Curve object
 * @param[in] num_ders Number of times to derivate.
 * @param[in] u Parameter to evaluate the derivatives at.
 * @return curve_ders Derivatives of the curve at u.
 * E.g. curve_ders[n] is the nth derivative at u, where 0 <= n <= num_ders.
 */
template <typename T>
std::vector<glm::vec<3, T>> curveDerivatives(const Curve<T> &crv, int num_ders, T u)
{
    return internal::curveDerivatives(crv.degree, crv.knots, crv.control_points, num_ders, u);
}

/**
 * Evaluate derivatives of a rational NURBS curve
 * @param[in] u Parameter to evaluate the derivatives at.
 * @param[in] knots Knot vector of the curve.
 * @param[in] control_points Control points of the curve.
 * @param[in] weights Weights corresponding to each control point.
 * @param[in] num_ders Number of times to differentiate.
 * @param[inout] curve_ders Derivatives of the curve at u.
 * E.g. curve_ders[n] is the nth derivative at u, where n is between 0 and
 * num_ders-1.
 */
template <typename T>
std::vector<glm::vec<3, T>> curveDerivatives(const RationalCurve<T> &crv, int num_ders, T u)
{

    typedef glm::vec<3, T> tvecn;
    typedef glm::vec<4, T> tvecnp1;

    std::vector<tvecn> curve_ders;
    curve_ders.reserve(num_ders + 1);

    int span = findSpan(crv.degree, crv.knots, u);
    array2<T> ders = bsplineDerBasis<T>(crv.degree, span, crv.knots, u, num_ders);

    std::vector<tvecnp1> Cwders(num_ders + 1, tvecnp1(T(0.0)));
    const int du = num_ders < static_cast<int>(crv.degree) ? num_ders : static_cast<int>(crv.degree);
    const int base = span - static_cast<int>(crv.degree);
    for (int k = 0; k <= du; k++)
    {
        tvecnp1 acc(T(0.0));
        for (int j = 0; j <= static_cast<int>(crv.degree); j++)
        {
            const int idx = base + j;
            acc += static_cast<T>(ders(k, j)) *
                   util::cartesianToHomogenous(crv.control_points[idx], crv.weights[idx]);
        }
        Cwders[k] = acc;
    }

    // Compute rational derivatives
    const T w0 = Cwders[0].w;
    for (int k = 0; k <= num_ders; k++)
    {
        tvecn v = util::truncateHomogenous(Cwders[k]);
        for (int i = 1; i <= k; i++)
        {
            v -= static_cast<T>(util::binomial(k, i)) * Cwders[i].w * curve_ders[k - i];
        }
        curve_ders.push_back(v / w0);
    }
    return curve_ders;
}

/**
 * Evaluate the tangent of a B-spline curve
 * @param[in] crv Curve object
 * @return Unit tangent of the curve at u.
 */
template <typename T> glm::vec<3, T> curveTangent(const Curve<T> &crv, T u)
{
    std::vector<glm::vec<3, T>> ders = curveDerivatives(crv, 1, u);
    glm::vec<3, T> du = ders[1];
    T du_len = glm::length(du);
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    return du;
}

/**
 * Evaluate the tangent of a rational B-spline curve
 * @param[in] crv RationalCurve object
 * @return Unit tangent of the curve at u.
 */
template <typename T> glm::vec<3, T> curveTangent(const RationalCurve<T> &crv, T u)
{
    std::vector<glm::vec<3, T>> ders = curveDerivatives(crv, 1, u);
    glm::vec<3, T> du = ders[1];
    T du_len = glm::length(du);
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    return du;
}

/**
 * Evaluate point on a nonrational NURBS surface
 * @param[in] srf Surface object
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return Resulting point on the surface at (u, v).
 */
template <typename T> glm::vec<3, T> surfacePoint(const Surface<T> &srf, T u, T v)
{
    return internal::surfacePoint(srf.degree_u, srf.degree_v, srf.knots_u, srf.knots_v,
                                  srf.control_points, u, v);
}

/**
 * Evaluate point on a non-rational NURBS surface
 * @param[in] srf RationalSurface object
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return Resulting point on the surface at (u, v).
 */
template <typename T> glm::vec<3, T> surfacePoint(const RationalSurface<T> &srf, T u, T v)
{
    typedef glm::vec<4, T> tvecnp1;

    int span_u = findSpan(srf.degree_u, srf.knots_u, u);
    int span_v = findSpan(srf.degree_v, srf.knots_v, v);

    T Nu_stack[internal::kSmallDegreeStackLimit + 1];
    T Nv_stack[internal::kSmallDegreeStackLimit + 1];
    std::vector<T> Nu_heap, Nv_heap;
    T *Nu = Nu_stack;
    T *Nv = Nv_stack;
    if (srf.degree_u > internal::kSmallDegreeStackLimit)
    {
        Nu_heap.resize(srf.degree_u + 1);
        Nu = Nu_heap.data();
    }
    if (srf.degree_v > internal::kSmallDegreeStackLimit)
    {
        Nv_heap.resize(srf.degree_v + 1);
        Nv = Nv_heap.data();
    }
    internal::bsplineBasisInto(srf.degree_u, span_u, srf.knots_u, u, Nu);
    internal::bsplineBasisInto(srf.degree_v, span_v, srf.knots_v, v, Nv);

    tvecnp1 pointw(T(0.0));
    const int base_u = span_u - static_cast<int>(srf.degree_u);
    const int base_v = span_v - static_cast<int>(srf.degree_v);
    for (int l = 0; l <= static_cast<int>(srf.degree_v); l++)
    {
        tvecnp1 temp(T(0.0));
        const int iv = base_v + l;
        for (int k = 0; k <= static_cast<int>(srf.degree_u); k++)
        {
            const int iu = base_u + k;
            temp += static_cast<T>(Nu[k]) *
                    util::cartesianToHomogenous(srf.control_points(iu, iv), srf.weights(iu, iv));
        }

        pointw += static_cast<T>(Nv[l]) * temp;
    }

    // Convert back to cartesian coordinates
    return util::homogenousToCartesian(pointw);
}

/**
 * Evaluate derivatives on a non-rational NURBS surface
 * @param[in] degree_u Degree of the given surface in u-direction.
 * @param[in] degree_v Degree of the given surface in v-direction.
 * @param[in] knots_u Knot vector of the surface in u-direction.
 * @param[in] knots_v Knot vector of the surface in v-direction.
 * @param[in] control_points Control points of the surface in a 2D array.
 * @param[in] num_ders Number of times to differentiate
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return surf_ders Derivatives of the surface at (u, v).
 */
template <typename T>
array2<glm::vec<3, T>> surfaceDerivatives(const Surface<T> &srf, int num_ders, T u, T v)
{
    return internal::surfaceDerivatives(srf.degree_u, srf.degree_v, srf.knots_u, srf.knots_v,
                                        srf.control_points, num_ders, u, v);
}

/**
 * Evaluate derivatives on a rational NURBS surface
 * @param[in] srf RationalSurface object
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @param[in] num_ders Number of times to differentiate
 * @return Derivatives on the surface at parameter (u, v).
 */
template <typename T>
array2<glm::vec<3, T>> surfaceDerivatives(const RationalSurface<T> &srf, int num_ders, T u, T v)
{

    using namespace std;
    using namespace glm;

    typedef vec<3, T> tvecn;
    typedef vec<4, T> tvecnp1;

    int span_u = findSpan(srf.degree_u, srf.knots_u, u);
    int span_v = findSpan(srf.degree_v, srf.knots_v, v);
    array2<T> ders_u = bsplineDerBasis(srf.degree_u, span_u, srf.knots_u, u, num_ders);
    array2<T> ders_v = bsplineDerBasis(srf.degree_v, span_v, srf.knots_v, v, num_ders);

    array2<tvecnp1> homo_ders(num_ders + 1, num_ders + 1, tvecnp1(T(0.0)));
    const int du = std::min(num_ders, static_cast<int>(srf.degree_u));
    const int dv = std::min(num_ders, static_cast<int>(srf.degree_v));

    tvecnp1 temp_stack[internal::kSmallDegreeStackLimit + 1];
    std::vector<tvecnp1> temp_heap;
    tvecnp1 *temp = temp_stack;
    if (srf.degree_v > internal::kSmallDegreeStackLimit)
    {
        temp_heap.resize(srf.degree_v + 1);
        temp = temp_heap.data();
    }

    const int base_u = span_u - static_cast<int>(srf.degree_u);
    const int base_v = span_v - static_cast<int>(srf.degree_v);
    for (int k = 0; k <= du; k++)
    {
        for (int s = 0; s <= static_cast<int>(srf.degree_v); s++)
        {
            tvecnp1 acc(T(0.0));
            const int iv = base_v + s;
            for (int r = 0; r <= static_cast<int>(srf.degree_u); r++)
            {
                const int iu = base_u + r;
                acc += static_cast<T>(ders_u(k, r)) *
                       util::cartesianToHomogenous(srf.control_points(iu, iv), srf.weights(iu, iv));
            }
            temp[s] = acc;
        }

        int dd = std::min(num_ders - k, dv);
        for (int l = 0; l <= dd; l++)
        {
            for (int s = 0; s <= static_cast<int>(srf.degree_v); s++)
            {
                homo_ders(k, l) += ders_v(l, s) * temp[s];
            }
        }
    }

    array2<tvecn> surf_ders(num_ders + 1, num_ders + 1);
    const T inv_w0 = T(1) / homo_ders(0, 0).w;
    for (int k = 0; k < num_ders + 1; ++k)
    {
        for (int l = 0; l < num_ders - k + 1; ++l)
        {
            auto der = util::truncateHomogenous(homo_ders(k, l));

            for (int j = 1; j < l + 1; ++j)
            {
                der -= (T)util::binomial(l, j) * homo_ders(0, j).w * surf_ders(k, l - j);
            }

            for (int i = 1; i < k + 1; ++i)
            {
                der -= (T)util::binomial(k, i) * homo_ders(i, 0).w * surf_ders(k - i, l);

                tvecn tmp((T)0.0);
                for (int j = 1; j < l + 1; ++j)
                {
                    tmp -= (T)util::binomial(l, j) * homo_ders(i, j).w * surf_ders(k - 1, l - j);
                }

                der -= (T)util::binomial(k, i) * tmp;
            }

            der *= inv_w0;
            surf_ders(k, l) = der;
        }
    }
    return surf_ders;
}

/**
 * Evaluate the two orthogonal tangents of a non-rational surface at the given
 * parameters
 * @param[in] srf Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Tuple with unit tangents along u- and v-directions
 */
template <typename T>
std::tuple<glm::vec<3, T>, glm::vec<3, T>> surfaceTangent(const Surface<T> &srf, T u, T v)
{
    array2<glm::vec<3, T>> ptder = surfaceDerivatives(srf, 1, u, v);
    glm::vec<3, T> du = ptder(1, 0);
    glm::vec<3, T> dv = ptder(0, 1);
    T du_len = glm::length(ptder(1, 0));
    T dv_len = glm::length(ptder(0, 1));
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    if (!util::close(dv_len, T(0)))
    {
        dv /= dv_len;
    }
    return std::make_tuple(std::move(du), std::move(dv));
}

/**
 * Evaluate the two orthogonal tangents of a rational surface at the given
 * parameters
 * @param[in] srf Rational Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Tuple with unit tangents along u- and v-directions
 */
template <typename T>
std::tuple<glm::vec<3, T>, glm::vec<3, T>> surfaceTangent(const RationalSurface<T> &srf, T u, T v)
{
    array2<glm::vec<3, T>> ptder = surfaceDerivatives(srf, 1, u, v);
    glm::vec<3, T> du = ptder(1, 0);
    glm::vec<3, T> dv = ptder(0, 1);
    T du_len = glm::length(ptder(1, 0));
    T dv_len = glm::length(ptder(0, 1));
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    if (!util::close(dv_len, T(0)))
    {
        dv /= dv_len;
    }
    return std::make_tuple(std::move(du), std::move(dv));
}

/**
 * Evaluate the normal of a non-rational surface at the given parameters
 * @param[in] srf Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Unit normal, or the zero vector for a singular surface point.
 */
template <typename T> glm::vec<3, T> surfaceNormal(const Surface<T> &srf, T u, T v)
{
    return internal::normalFromDerivatives(surfaceDerivatives(srf, 1, u, v));
}

/**
 * Evaluate the normal of a rational surface at the given parameters
 * @param[in] srf Rational Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Unit normal, or the zero vector for a singular surface point.
 */
template <typename T> glm::vec<3, T> surfaceNormal(const RationalSurface<T> &srf, T u, T v)
{
    return internal::normalFromDerivatives(surfaceDerivatives(srf, 1, u, v));
}

} // namespace tinynurbs

#endif // TINYNURBS_EVALUATE_H
