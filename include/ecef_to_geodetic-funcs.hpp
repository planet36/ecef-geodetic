// SPDX-FileCopyrightText: Steven Ward
// SPDX-License-Identifier: MPL-2.0

/// Functions for converting coordinates from ECEF to geodetic
/**
* \file
* \author Steven Ward
*/

#pragma once

#include "ellipsoid-wgs84.hpp"

#include <algorithm>
#include <cmath>
#include <concepts>
#include <limits>
#include <numbers>
#include <string>
#include <utility>

/// the ellipsoid to use
constexpr auto ell = WGS84<double>;

/// get the 2D hypotenuse
/**
* Do not name this \c hypot.  The C library declares <code>::hypot(double, double)</code>,
* and an unqualified call with two \c double arguments prefers that function over a
* template, so every call would silently run the slower library version.
*
* The result overflows once \a x or \a y passes about 1E154, which \c std::hypot avoids.
*
* \sa https://mathworld.wolfram.com/Norm.html
* \sa https://mathworld.wolfram.com/VectorNorm.html
* \sa https://mathworld.wolfram.com/L2-Norm.html
* \sa https://en.cppreference.com/w/cpp/numeric/math/hypot
* \param x the X coordinate
* \param y the Y coordinate
* \return the 2D hypotenuse
*/
template <std::floating_point T>
auto fast_hypot(const T x, const T y) noexcept
{
#if 0
    // SDW: this is a little more accurate, but much slower
    return std::hypot(x, y);
#else
    return std::sqrt(x * x + y * y);
#endif
}

/// make a unit vector (i.e., normalize the vector components)
/**
* \pre The magnitude of &lt;\a x, \a y&gt; is non-zero.
* \sa https://mathworld.wolfram.com/NormalizedVector.html
* \sa https://mathworld.wolfram.com/UnitVector.html
* \param[in,out] x the X coordinate
* \param[in,out] y the Y coordinate
*/
template <std::floating_point T>
void normalize(T& x, T& y) noexcept
{
    const auto h = fast_hypot(x, y);
    x /= h;
    y /= h;
}

/// get the cosine of the angle, given the sine of the angle
/**
* \pre original angle is within the interval [-90°, +90°]
* \pre abs(\a sin_x) <= 1
* \param sin_x the sine of the angle
* \return the cosine of the angle
*/
template <std::floating_point T>
auto cos_from_sin(const T sin_x) noexcept
{
    return std::sqrt(1 - sin_x * sin_x);
}

// these are the lines in the function params and after the function body
//constexpr int lines_to_ignore = 7+2;

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define SQ(X)   ((X) * (X))
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define CB(X)   ((X) * (X) * (X))
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define POW4(X) ((X) * (X) * (X) * (X))
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define POW5(X) ((X) * (X) * (X) * (X) * (X))
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define POW6(X) ((X) * (X) * (X) * (X) * (X) * (X))

// common declarations for the ECEF-to-geodetic functions
#define COMMON_FIRST_DECLS                         \
    const auto w2 = x * x + y * y;                 \
    [[maybe_unused]] const auto w = std::sqrt(w2); \
    [[maybe_unused]] const auto z2 = z * z;        \
    lon_rad = std::atan2(y, x);

// these are the lines in the common first decls
constexpr int lines_common_first_decls = 4;

// common declarations for the ECEF-to-geodetic functions
// that need code for corner cases (i.e., the equator or the poles)
#define COMMON_FIRST_DECLS_CHECKED                            \
    const auto w2 = x * x + y * y;                            \
    if (w2 != 0)                                              \
    {                                                         \
        lon_rad = std::atan2(y, x);                           \
    }                                                         \
    else /* on the axis of rotation */                        \
    {                                                         \
        lon_rad = 0;                                          \
        if (z == 0) /* center of earth */                     \
        {                                                     \
            lat_rad = 0;                                      \
            ht = -ell.a;                                      \
        }                                                     \
        else                                                  \
        {                                                     \
            lat_rad = std::copysign(std::numbers::pi / 2, z); \
            ht = std::abs(z) - ell.b;                         \
        }                                                     \
        return;                                               \
    }                                                         \
    const auto w = std::sqrt(w2);                             \
    if (z == 0) /* on the equatorial plane */                 \
    {                                                         \
        lat_rad = 0;                                          \
        ht = w - ell.a;                                       \
        return;                                               \
    }                                                         \
    [[maybe_unused]] const auto z2 = z * z;

// these are the lines in the common first decls (checked)
constexpr int lines_common_first_decls_checked = 28;

/// a pointer to an ECEF-to-geodetic conversion function
template <std::floating_point T>
using ecef_to_geodetic_func = void (*)(const T, const T, const T, T&, T&, T&);

/// an ECEF-to-geodetic algorithm and its metadata
/**
* \c ilog10_mean_dist_err is 99 when the mean distance error is at least 1000 meters or is not
* finite, and -99 when it is exactly 0.
*/
struct func_info_t
{
    ecef_to_geodetic_func<double> func{};          ///< the conversion function
    int               num_lines;                   ///< lines of code, with prologue and helpers
    const bool        needs_code_for_corner_cases; ///< uses \c COMMON_FIRST_DECLS_CHECKED
    const int         ilog10_mean_dist_err;        ///< floor of log10 of the mean error (m)
    const std::string display_name;                ///< the name shown in the results
    const std::string algo_author;                 ///< who devised the algorithm
    const std::string code_copyright;              ///< who holds the copyright of the code
    const std::string license;                     ///< the license of the code
    const std::string orig_impl_lang;              ///< the language of the original code
    const std::string url;                         ///< where the algorithm is published
    const std::string citation;                    ///< the publication that describes it

    func_info_t(const ecef_to_geodetic_func<double> _func,
                const int          _num_lines,
                const bool         _needs_code_for_corner_cases,
                const int          _ilog10_mean_dist_err,
                std::string        _display_name,
                std::string        _algo_author,
                std::string        _code_copyright,
                std::string        _license,
                std::string        _orig_impl_lang,
                std::string        _url,
                std::string        _citation
            ):
        func                       (_func                       ),
        num_lines                  (_num_lines                  ),
        needs_code_for_corner_cases(_needs_code_for_corner_cases),
        ilog10_mean_dist_err       (_ilog10_mean_dist_err       ),
        display_name               (std::move(_display_name)    ),
        algo_author                (std::move(_algo_author)     ),
        code_copyright             (std::move(_code_copyright)  ),
        license                    (std::move(_license)         ),
        orig_impl_lang             (std::move(_orig_impl_lang)  ),
        url                        (std::move(_url)             ),
        citation                   (std::move(_citation)        )
    {
        if (needs_code_for_corner_cases)
            num_lines += lines_common_first_decls_checked;
        else
            num_lines += lines_common_first_decls;
    }
};

/**
* Derivation of naive II algorithm...
*
* Another source:
*
* Geometric Geodesy
* Part 1
* by
* Richard H. Rapp
* The Ohio State University
* April 1991
*
* Page 121 (131)
*/

/**
* Derivation (starting with naive I algorithm):
*
* tan == z * (Rn + ht) / (w * (Rn * (1-e2) + ht))
*
*
* Equatorial:
*
* w / (Rn + ht) == cos
*
* tan == z / (cos * (Rn * (1-e2) + ht))
*
* cos * (Rn * (1-e2) + ht) == w - cos * Rn * e2
*
* tan == z / (w - cos * Rn * e2)
*
*
* Polar:
*
* z / (Rn * (1-e2) + ht) == sin
*
* tan == sin * (Rn + ht) / w
*
* sin * (Rn + ht) == z + sin * Rn * e2
*
* tan == (z + sin * Rn * e2) / w
*/

/**
* Original equation: (from Hirvonen)
*
* Equatorial:
* tan = z / (w - cos * Rn * e2)
*
* Polar:
* tan = (z + sin * Rn * e2) / w
*
* (z + sin * Rn * e2) / w = z / (w - cos * Rn * e2)
* (z + sin * Rn * e2) * (w - cos * Rn * e2) = z * w
* z * w + w * sin * Rn * e2 - z * cos * Rn * e2 - sin * cos * Rn² * e4 = z * w
* w * sin * Rn * e2 - z * cos * Rn * e2 - sin * cos * Rn² * e4 = 0
* Rn * e2 * (w * sin - z * cos - sin * cos * Rn * e2) = 0
* w * sin - z * cos - sin * cos * Rn * e2 = 0
* Rn * e2 * sin * cos - w * sin + z * cos = 0
*
* let d = sqrt(1 - e2 * sin²)
* Rn = a / d
*
* Original equation:
* f(φ) = Rn * e2 * sin * cos - w * sin + z * cos = 0
*
* first derivative: (unsimplified)
* f′(φ) = a * e2² * sin² * cos² / d³ - a * e2 * sin² / d + a * e2 * cos² / d - w * cos - z * sin = 0
*
* first derivative: (simplified)
* f′(φ) = Rn * (d² - (1-e2) / d²) - w * cos - z * sin = 0
*
* second derivative: (unsimplified)
* f″(φ) = a * e2 * sin * cos * (d² - (1-e2) / d²) / d³ - 2 * a * e2 * sin * cos * ((1-e2) / d⁴ + 1) / d + w * sin - z * cos = 0
*
* second derivative: (simplified)
* f″(φ) = -Rn * e2 * sin * cos * (3 * (1-e2) / d⁴ + 1) + w * sin - z * cos = 0
* OR
* f″(φ) = -Rn * e2 * sin * cos * (3 * (1-e2) / d² + d²) / d² + w * sin - z * cos = 0
*/

/// get f, f′
template <std::floating_point T>
void get_f_fp(const T w, const T z, const T sin_lat, const T cos_lat,
              T& f, T& fp) noexcept
{
    const auto d2 = 1 - ell.e2 * sin_lat * sin_lat;
    const auto d = std::sqrt(d2);
    const auto Rn = ell.a / d;
    f = Rn * ell.e2 * sin_lat * cos_lat - w * sin_lat + z * cos_lat;
    fp = Rn * (d2 - (1 - ell.e2) / d2) - w * cos_lat - z * sin_lat;
}

constexpr int lines_f_fp = 10;

/// get f, f′, f″
template <std::floating_point T>
void get_f_fp_fpp(const T w, const T z, const T sin_lat, const T cos_lat,
                  T& f, T& fp, T& fpp) noexcept
{
    const auto d2 = 1 - ell.e2 * sin_lat * sin_lat;
    const auto d = std::sqrt(d2);
    const auto Rn = ell.a / d;
    f = Rn * ell.e2 * sin_lat * cos_lat - w * sin_lat + z * cos_lat;
    fp = Rn * (d2 - (1 - ell.e2) / d2) - w * cos_lat - z * sin_lat;
    fpp = -Rn * ell.e2 * sin_lat * cos_lat *
          (d2 + 3 * (1 - ell.e2) / d2) / d2 + w * sin_lat - z * cos_lat;
}

constexpr int lines_f_fp_fpp = 12;

/// get the Newton-Raphson step for the geodetic latitude
template <std::floating_point T>
auto newton_raphson_delta_lat(const T w, const T z,
                              const T sin_lat, const T cos_lat) noexcept
{
    T f, fp;
    get_f_fp(w, z, sin_lat, cos_lat, f, fp);
    return f / fp;
}

constexpr int lines_newton_raphson_delta_lat = 8 + lines_f_fp;

/// get Householder's step for the geodetic latitude
template <std::floating_point T>
auto householder_delta_lat(const T w, const T z,
                           const T sin_lat, const T cos_lat) noexcept
{
    T f, fp, fpp;
    get_f_fp_fpp(w, z, sin_lat, cos_lat, f, fp, fpp);
    return (f / fp) * (1 + 0.5 * f * fpp / (fp * fp));
}

constexpr int lines_householder_delta_lat = 8 + lines_f_fp_fpp;

/// get Schröder's step for the geodetic latitude
template <std::floating_point T>
auto schroder_delta_lat(const T w, const T z,
                        const T sin_lat, const T cos_lat) noexcept
{
    T f, fp, fpp;
    get_f_fp_fpp(w, z, sin_lat, cos_lat, f, fp, fpp);
    return (f * fp) / (fp * fp - f * fpp);
}

constexpr int lines_schroder_delta_lat = 8 + lines_f_fp_fpp;

/// get Halley's step for the geodetic latitude
template <std::floating_point T>
auto halley_delta_lat(const T w, const T z,
                      const T sin_lat, const T cos_lat) noexcept
{
    T f, fp, fpp;
    get_f_fp_fpp(w, z, sin_lat, cos_lat, f, fp, fpp);
    return (f * fp) / (fp * fp - 0.5 * f * fpp);
}

constexpr int lines_halley_delta_lat = 8 + lines_f_fp_fpp;

/// get Ligas's normal condition for the foot point (we, ze)
template <std::floating_point T>
auto ligas_f1(const T w, const T we,
              const T z, const T ze) noexcept
{
    return (1 - ell.e2) * we * (ze - z) - ze * (we - w);
}

/// get Ligas's ellipse condition for the foot point (we, ze)
template <std::floating_point T>
auto ligas_f2(const T we, const T ze) noexcept
{
    return (1 - ell.e2) * we * we + ze * ze - ell.b2;
}

/// get the determinant of a 2×2 matrix
template <std::floating_point T>
auto det(const T (&A)[2][2]) noexcept
{
    return A[0][0] * A[1][1] - A[0][1] * A[1][0];
}

/// invert a 2×2 matrix
template <std::floating_point T>
void inv(const T (&A)[2][2], T (&result)[2][2]) noexcept
{
    const auto d = det(A);

    result[0][0] = +A[1][1] / d;
    result[0][1] = -A[0][1] / d;
    result[1][0] = -A[1][0] / d;
    result[1][1] = +A[0][0] / d;
}

/// multiply a 2×2 matrix by a 2-vector
template <std::floating_point T>
void mul(const T (&A)[2][2], const T (&X)[2], T (&result)[2]) noexcept
{
    result[0] = A[0][0] * X[0] + A[0][1] * X[1];
    result[1] = A[1][0] * X[0] + A[1][1] * X[1];
}

/// get the Jacobian of Ligas's two conditions
template <std::floating_point T>
void ligas_Jacobian(const T w, const T we, const T z, const T ze,
                    T (&result)[2][2]) noexcept
{
    result[0][0] = (1 - ell.e2) * (ze - z) - ze;
    result[0][1] = (1 - ell.e2) * we - (we - w);
    result[1][0] = 2 * (1 - ell.e2) * we;
    result[1][1] = 2 * ze;
}

constexpr int lines_ligas_util = 6 + 5 + 5 + 10 + 6 + 9;

/// get the Newton step for the Lin and Wang (1995) parameter m
template <std::floating_point T>
auto lin_wang_1995_delta_m(const T w2, const T z2, const T m) noexcept
{
    const auto tmp_a = ell.a + 2 * m / ell.a;
    const auto tmp_b = ell.b + 2 * m / ell.b;

    const auto f = w2 / (tmp_a * tmp_a) + z2 / (tmp_b * tmp_b) - 1;
    const auto fp = -4 * (w2 / (ell.a * CB(tmp_a)) +
                          z2 / (ell.b * CB(tmp_b)));

    return f / fp;
}

constexpr int lines_lin_wang_1995_delta_m = 12;

/// get the Newton step for the Shu (2010) parameter k
template <std::floating_point T>
auto shu_2010_delta_k(const T w2, const T z2, const T k) noexcept
{
    const auto p = ell.a + ell.b * k;
    const auto q = ell.b + ell.a * k;
    const auto p2 = p * p;
    const auto q2 = q * q;

    const auto f = p2 * q2 - w2 * q2 - z2 * p2;
    const auto fp = 2 * (ell.b * p * (q2 - z2) +
                         ell.a * q * (p2 - w2));

    return f / fp;
}

constexpr int lines_shu_2010_delta_k = 14;

/// get the Newton step for the Wu (2003) parameter t
template <std::floating_point T>
auto wu_2003_delta_t(const T A, const T B, const T C, const T t) noexcept
{
    const auto t2 = t * t;
    const auto t3 = t * t * t;
    const auto t4 = t * t * t * t;

    const auto f = (A * t4 + (B + C) * t3 + (B - C) * t - A);
    const auto fp = (4 * A * t3 + 3 * (B + C) * t2 + (B - C));

    return f / fp;
}

constexpr int lines_wu_2003_delta_t = 12;

namespace borkowski_1989
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // a*e2/(1-f) == b*ep2
    // SDW: NaNs at the poles
    //const auto E = (ell.b * std::abs(z) - ell.a2 * ell.e2) / (ell.a * w);
    //const auto F = (ell.b * std::abs(z) + ell.a2 * ell.e2) / (ell.a * w);
    const auto E = ((1 - ell.f) * std::abs(z) - ell.a * ell.e2) / w;
    const auto F = ((1 - ell.f) * std::abs(z) + ell.a * ell.e2) / w;

    const auto P = 4 * (E * F + 1) / 3;
    const auto Q = 2 * (E * E - F * F);
    const auto D = P * P * P + Q * Q;
    double v = 0;
    if (D < 0)
    {
        const auto sqrt_n_P = std::sqrt(-P);
        v = 2 * sqrt_n_P * std::cos(std::acos(Q / CB(sqrt_n_P)) / 3);
    }
    else
    {
        const auto sqrt_D = std::sqrt(D);
        v = std::cbrt(sqrt_D - Q) - std::cbrt(sqrt_D + Q);
    }
    const auto G = (std::sqrt(E * E + v) + E) / 2;
    const auto t = std::sqrt(G * G + (F - v * G) / (2 * G - E)) - G;

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    auto sin_lat = 1 - t * t;
    auto cos_lat = 2 * t * (1 - ell.f);

    if (z < 0)
        sin_lat = -sin_lat;

    lat_rad = std::atan2(sin_lat, cos_lat);

    // Formula (15b): http://www.astro.uni.torun.pl/~kb/Papers/ASS/Geod-ASS.htm
    // Formula (19): http://wwwold.astro.umk.pl/~kb/Papers/geod/Geod-BG.htm
    // SDW: this does not work
    //ht = (w - ell.a * t) * cos_lat + (z - ell.b) * sin_lat;

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -7,
    /*.display_name                =*/ "Borkowski 1989",
    /*.algo_author                 =*/ "K.M. Borkowski",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "http://www.astro.uni.torun.pl/~kb/Papers/geod/Geod-BG.htm",
    /*.citation                    =*/ R"(Borkowski, K.M. Bull. Geodesique (1989) 63: 50. https://doi.org/10.1007/BF02520228
https://link.springer.com/article/10.1007/BF02520228)"
);

}
// }}}

namespace bowring_1976_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // (i = 0) geocentric to parametric
    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.f);
    normalize(cos_lat, sin_lat);

    // (i = 1) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Bowring 1976 (x1)",
    /*.algo_author                 =*/ "B.R. Bowring",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/233496226_Transformation_from_spatial_to_geographical_coordinates",
    /*.citation                    =*/ R"(R. Bowring, B. (1976). Transformation from spatial to geographical coordinates. Survey Review. 23. 323-327. 10.1179/003962676791280626.
https://www.tandfonline.com/doi/abs/10.1179/sre.1976.23.181.323)"
);

}
// }}}

namespace bowring_1976_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // (i = 0) geocentric to parametric
    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.f);
    normalize(cos_lat, sin_lat);

    // (i = 1) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    // geodetic to parametric
    sin_lat *= (1 - ell.f);
    normalize(cos_lat, sin_lat);

    // (i = 2) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Bowring 1976 (x2)",
    /*.algo_author                 =*/ "B.R. Bowring",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/233496226_Transformation_from_spatial_to_geographical_coordinates",
    /*.citation                    =*/ R"(R. Bowring, B. (1976). Transformation from spatial to geographical coordinates. Survey Review. 23. 323-327. 10.1179/003962676791280626.
https://www.tandfonline.com/doi/abs/10.1179/sre.1976.23.181.323)"
);

}
// }}}

namespace bowring_1985_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    // (i = 0) ??? to parametric
    auto sin_lat = z * (1 - ell.f + ell.a * ell.e2 / r);
    // SDW: this is not more accurate
    //auto sin_lat = z * (1 - ell.f) + ell.a * ell.e2 * (z / r);
    auto cos_lat = w;
    normalize(cos_lat, sin_lat);

    // (i = 1) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -7,
    /*.display_name                =*/ "Bowring 1985 (x1)",
    /*.algo_author                 =*/ "B.R. Bowring",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://gis.stackexchange.com/questions/28446/computational-most-efficient-way-to-convert-cartesian-to-geodetic-coordinates",
    /*.citation                    =*/ R"(Bowring's Method with improved initial guess [1985])"
);

}
// }}}

namespace bowring_1985_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    // (i = 0) ??? to parametric
    auto sin_lat = z * (1 - ell.f + ell.a * ell.e2 / r);
    // SDW: this is not more accurate
    //auto sin_lat = z * (1 - ell.f) + ell.a * ell.e2 * (z / r);
    auto cos_lat = w;
    normalize(cos_lat, sin_lat);

    // (i = 1) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    // geodetic to parametric
    sin_lat *= (1 - ell.f);
    normalize(cos_lat, sin_lat);

    // (i = 2) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Bowring 1985 (x2)",
    /*.algo_author                 =*/ "B.R. Bowring",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://gis.stackexchange.com/questions/28446/computational-most-efficient-way-to-convert-cartesian-to-geodetic-coordinates",
    /*.citation                    =*/ R"(Bowring's Method with improved initial guess [1985])"
);

}
// }}}

namespace bowring_toms_1995_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);
    double aD_b = 0;

    if (r <= 2E6 + (ell.a + ell.b) / 2) // region 1
        aD_b = 1.0026;
    else if (r <= 6E6 + (ell.a + ell.b) / 2) // region 2
        aD_b = 1.00092592;
    else if (r <= 18E6 + (ell.a + ell.b) / 2) // region 3
        aD_b = 0.999250297;
    else // if (r <= 1E9 + (ell.a + ell.b) / 2) // region 4
        aD_b = 0.997523508;

    // (i = 0) geocentric to parametric
    auto sin_lat = z * aD_b;
    auto cos_lat = w;
    normalize(cos_lat, sin_lat);

    // (i = 1) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "Bowring-Toms 1995 (x1)",
    /*.algo_author                 =*/ "B.R. Bowring, R. Toms",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.osti.gov/biblio/231228",
    /*.citation                    =*/ R"(Ralph M. Toms, An Improved Algorithm for Geocentric to Geodetic Coordinate Conversion)"
);

}
// }}}

namespace bowring_toms_1995_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);
    double aD_b = 0;

    if (r <= 2E6 + (ell.a + ell.b) / 2) // region 1
        aD_b = 1.0026;
    else if (r <= 6E6 + (ell.a + ell.b) / 2) // region 2
        aD_b = 1.00092592;
    else if (r <= 18E6 + (ell.a + ell.b) / 2) // region 3
        aD_b = 0.999250297;
    else // if (r <= 1E9 + (ell.a + ell.b) / 2) // region 4
        aD_b = 0.997523508;

    // (i = 0) geocentric to parametric
    auto sin_lat = z * aD_b;
    auto cos_lat = w;
    normalize(cos_lat, sin_lat);

    // (i = 1) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    // geodetic to parametric
    sin_lat *= (1 - ell.f);
    normalize(cos_lat, sin_lat);

    // (i = 2) parametric to geodetic
    sin_lat = z + ell.b * ell.ep2 * CB(sin_lat);
    cos_lat = w - ell.a * ell.e2 * CB(cos_lat);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Bowring-Toms 1995 (x2)",
    /*.algo_author                 =*/ "B.R. Bowring, R. Toms",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.osti.gov/biblio/231228",
    /*.citation                    =*/ R"(Ralph M. Toms, An Improved Algorithm for Geocentric to Geodetic Coordinate Conversion)"
);

}
// }}}

// Fukushima (1999) iterates Newton's method until it converges, which takes 4.92 steps on
// average, and at most 7, on geod.2d.region-all.txt.  So the 1 or 2 steps of the
// fukushima_1999 functions leave them inaccurate.  The initial values of equations (13)
// and (14) are bounds on t, chosen so that the steps converge monotonically (Appendix A),
// not so that they start close.  Near the poles, Case 1 starts at about 0.5 while the root
// is near 0.

namespace fukushima_1999_x1
// {{{
{

constexpr int max_iterations = 1;

template <std::floating_point T>
auto f(const T t, const T u, const T v, const T w) noexcept
{
    // w * t⁴ + u * t³ + v * t - w
    return w * t * t * t * t + u * t * t * t + v * t - w;
}

template <std::floating_point T>
auto fp(const T t, const T u, const T v, const T w) noexcept
{
    // 4 * w * t³ + 3 * u * t² + v
    return 4 * w * t * t * t + 3 * u * t * t + v;
}

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto c = ell.a * ell.e2;
    constexpr auto ep = 1 - ell.f;
    const auto zp = ep * std::abs(z);
    const auto u = 2 * (zp - c);
    const auto v = 2 * (zp + c);

    const auto tM = (c - zp) / w;

    double t = 0;

    if (tM <= 0) // Case 1
    {
        t = (w - c + zp) / (w - c + 2 * zp);
    }
    else if (tM >= 1) // Case 2
    {
        // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
        t = w / v;
    }
    else // Case 3
    {
        const auto fM = f(tM, u, v, w);

        if (fM >= 0) // Case 3a // (same as Case 2)
        {
            // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
            t = w / v;
        }
        else // fM < 0 // Case 3b // (same as Case 1)
        {
            t = (w - c + zp) / (w - c + 2 * zp);
        }
    }

    for (int i = 1; i <= max_iterations; ++i)
    {
        t -= f(t, u, v, w) / fp(t, u, v, w);
    }

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    auto sin_lat = (1 - t * t);
    auto cos_lat = 2 * t * ep;

    if (z < 0)
        sin_lat = -sin_lat;

    // 2 * tan(x/2) / (1 - tan(x/2)^2) == tan(x)
    // https://www.wolframalpha.com/input/?i=2+*+tan(x%2F2)+%2F+(1+-+tan(x%2F2)%5E2),+tan(x)

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = (2 * w * ep * t + std::abs(z) * (1 - t * t) - ell.a * ep * (1 + t * t)) /
         std::sqrt(SQ(1 + t * t) - 4 * ell.e2 * t * t);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 6 + 6;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Fukushima 1999 (x1)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/226311152_Fast_transform_from_geocentric_to_geodetic_coordinates",
    /*.citation                    =*/ R"(Fukushima, T. Fast transform from geocentric to geodetic coordinates. Journal of Geodesy 73, 603–610 (1999). https://doi.org/10.1007/s001900050271)"
);

}
// }}}

namespace fukushima_1999_x2
// {{{
{

constexpr int max_iterations = 2;

template <std::floating_point T>
auto f(const T t, const T u, const T v, const T w) noexcept
{
    // w * t⁴ + u * t³ + v * t - w
    return w * t * t * t * t + u * t * t * t + v * t - w;
}

template <std::floating_point T>
auto fp(const T t, const T u, const T v, const T w) noexcept
{
    // 4 * w * t³ + 3 * u * t² + v
    return 4 * w * t * t * t + 3 * u * t * t + v;
}

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto c = ell.a * ell.e2;
    constexpr auto ep = 1 - ell.f;
    const auto zp = ep * std::abs(z);
    const auto u = 2 * (zp - c);
    const auto v = 2 * (zp + c);

    const auto tM = (c - zp) / w;

    double t = 0;

    if (tM <= 0) // Case 1
    {
        t = (w - c + zp) / (w - c + 2 * zp);
    }
    else if (tM >= 1) // Case 2
    {
        // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
        t = w / v;
    }
    else // Case 3
    {
        const auto fM = f(tM, u, v, w);

        if (fM >= 0) // Case 3a // (same as Case 2)
        {
            // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
            t = w / v;
        }
        else // fM < 0 // Case 3b // (same as Case 1)
        {
            t = (w - c + zp) / (w - c + 2 * zp);
        }
    }

    for (int i = 1; i <= max_iterations; ++i)
    {
        t -= f(t, u, v, w) / fp(t, u, v, w);
    }

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    auto sin_lat = (1 - t * t);
    auto cos_lat = 2 * t * ep;

    if (z < 0)
        sin_lat = -sin_lat;

    // 2 * tan(x/2) / (1 - tan(x/2)^2) == tan(x)
    // https://www.wolframalpha.com/input/?i=2+*+tan(x%2F2)+%2F+(1+-+tan(x%2F2)%5E2),+tan(x)

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = (2 * w * ep * t + std::abs(z) * (1 - t * t) - ell.a * ep * (1 + t * t)) /
         std::sqrt(SQ(1 + t * t) - 4 * ell.e2 * t * t);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 6 + 6;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Fukushima 1999 (x2)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/226311152_Fast_transform_from_geocentric_to_geodetic_coordinates",
    /*.citation                    =*/ R"(Fukushima, T. Fast transform from geocentric to geodetic coordinates. Journal of Geodesy 73, 603–610 (1999). https://doi.org/10.1007/s001900050271)"
);

}
// }}}

namespace fukushima_1999_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

template <std::floating_point T>
auto f(const T t, const T u, const T v, const T w) noexcept
{
    // w * t⁴ + u * t³ + v * t - w
    return w * t * t * t * t + u * t * t * t + v * t - w;
}

template <std::floating_point T>
auto fp(const T t, const T u, const T v, const T w) noexcept
{
    // 4 * w * t³ + 3 * u * t² + v
    return 4 * w * t * t * t + 3 * u * t * t + v;
}

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto c = ell.a * ell.e2;
    constexpr auto ep = 1 - ell.f;
    const auto zp = ep * std::abs(z);
    const auto u = 2 * (zp - c);
    const auto v = 2 * (zp + c);

    const auto tM = (c - zp) / w;

    double t = 0;

    if (tM <= 0) // Case 1
    {
        t = (w - c + zp) / (w - c + 2 * zp);
    }
    else if (tM >= 1) // Case 2
    {
        // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
        t = w / v;
    }
    else // Case 3
    {
        const auto fM = f(tM, u, v, w);

        if (fM >= 0) // Case 3a // (same as Case 2)
        {
            // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
            t = w / v;
        }
        else // fM < 0 // Case 3b // (same as Case 1)
        {
            t = (w - c + zp) / (w - c + 2 * zp);
        }
    }

    for (int i = 1; i <= max_iterations; ++i)
    {
        t -= f(t, u, v, w) / fp(t, u, v, w);
    }

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    auto sin_lat = (1 - t * t);
    auto cos_lat = 2 * t * ep;

    if (z < 0)
        sin_lat = -sin_lat;

    // 2 * tan(x/2) / (1 - tan(x/2)^2) == tan(x)
    // https://www.wolframalpha.com/input/?i=2+*+tan(x%2F2)+%2F+(1+-+tan(x%2F2)%5E2),+tan(x)

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = (2 * w * ep * t + std::abs(z) * (1 - t * t) - ell.a * ep * (1 + t * t)) /
         std::sqrt(SQ(1 + t * t) - 4 * ell.e2 * t * t);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 6 + 6;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Fukushima 1999 (c.h.) (x1)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/226311152_Fast_transform_from_geocentric_to_geodetic_coordinates",
    /*.citation                    =*/ R"(Fukushima, T. Fast transform from geocentric to geodetic coordinates. Journal of Geodesy 73, 603–610 (1999). https://doi.org/10.1007/s001900050271)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace fukushima_1999_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

template <std::floating_point T>
auto f(const T t, const T u, const T v, const T w) noexcept
{
    // w * t⁴ + u * t³ + v * t - w
    return w * t * t * t * t + u * t * t * t + v * t - w;
}

template <std::floating_point T>
auto fp(const T t, const T u, const T v, const T w) noexcept
{
    // 4 * w * t³ + 3 * u * t² + v
    return 4 * w * t * t * t + 3 * u * t * t + v;
}

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto c = ell.a * ell.e2;
    constexpr auto ep = 1 - ell.f;
    const auto zp = ep * std::abs(z);
    const auto u = 2 * (zp - c);
    const auto v = 2 * (zp + c);

    const auto tM = (c - zp) / w;

    double t = 0;

    if (tM <= 0) // Case 1
    {
        t = (w - c + zp) / (w - c + 2 * zp);
    }
    else if (tM >= 1) // Case 2
    {
        // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
        t = w / v;
    }
    else // Case 3
    {
        const auto fM = f(tM, u, v, w);

        if (fM >= 0) // Case 3a // (same as Case 2)
        {
            // SDW: equation (14) ends with w / (zp + c), which is incorrect for t0
            t = w / v;
        }
        else // fM < 0 // Case 3b // (same as Case 1)
        {
            t = (w - c + zp) / (w - c + 2 * zp);
        }
    }

    for (int i = 1; i <= max_iterations; ++i)
    {
        t -= f(t, u, v, w) / fp(t, u, v, w);
    }

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    auto sin_lat = (1 - t * t);
    auto cos_lat = 2 * t * ep;

    if (z < 0)
        sin_lat = -sin_lat;

    // 2 * tan(x/2) / (1 - tan(x/2)^2) == tan(x)
    // https://www.wolframalpha.com/input/?i=2+*+tan(x%2F2)+%2F+(1+-+tan(x%2F2)%5E2),+tan(x)

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = (2 * w * ep * t + std::abs(z) * (1 - t * t) - ell.a * ep * (1 + t * t)) /
         std::sqrt(SQ(1 + t * t) - 4 * ell.e2 * t * t);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 6 + 6;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Fukushima 1999 (c.h.) (x2)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/226311152_Fast_transform_from_geocentric_to_geodetic_coordinates",
    /*.citation                    =*/ R"(Fukushima, T. Fast transform from geocentric to geodetic coordinates. Journal of Geodesy 73, 603–610 (1999). https://doi.org/10.1007/s001900050271)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace fukushima_2006_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Consider a point within a * 1E-16 of the axis of rotation to be on it.
    constexpr auto a2_eps = ell.a2 * 1E-32;
    if (w2 <= a2_eps)
    {
        lat_rad = std::copysign(std::numbers::pi / 2, z);
        ht = std::abs(z) - ell.b;
        return;
    }

    const auto ec = 1 - ell.f; // SDW: was sqrt(ec2), which equals 1 - f
    // P is "p normalized", the distance from the polar axis in units of a
    const auto P = w / ell.a; // (2) SDW: was p*ainv
    const auto E = ell.e2; // (2)

    // (17) has a typo.  It gives S_0 = Z, but the Fortran uses S_0 = |z|/a.
    auto S_n = std::abs(z) / ell.a; // (17) SDW: was absz*ainv
    auto C_n = ec * P; // (17)
    const auto Z = ec * S_n; // (2), with S_n = S_0 = |z|/a

    // SDW: The Fortran applies one iteration, with the B_0 of (18), which holds only at the
    // starting values.  This loop uses the general B_n of (15).
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton correction factors
        const auto A_n2 = SQ(C_n) + SQ(S_n);
        const auto A_n = std::sqrt(A_n2); // (14)
        const auto A_n3 = A_n2 * A_n;
        const auto D_n = Z * A_n3 + E * CB(S_n); // (12)
        const auto F_n = P * A_n3 - E * CB(C_n); // (13)

        // Halley correction factor
        const auto B_n = 1.5 * E * S_n * SQ(C_n) *
            ((P * S_n - Z * C_n) * A_n - E * S_n * C_n); // (15)

        S_n = D_n * F_n - B_n * S_n; // (10)
        C_n = SQ(F_n) - B_n * C_n; // (11)
    }

    auto sin_lat = S_n;
    // SDW: The Fortran applies this factor of ec inside its one iteration.
    auto cos_lat = ec * C_n; // (21)

#ifdef USE_CUSTOM_HT
    const auto sin_lat2 = SQ(sin_lat);
    const auto cos_lat2 = SQ(cos_lat);
    // In the paper, (20) has b * A_{n+1} in place of a * sqrt(...), which is equal.
    ht = (w * cos_lat + std::abs(z) * sin_lat -
          ell.a * std::sqrt((1 - E) * sin_lat2 + cos_lat2)) /
         std::sqrt(sin_lat2 + cos_lat2); // (20)
#endif

    if (z < 0) // (19)
        sin_lat = -sin_lat;

    // SDW: was atan(s1/cc), then the sign of z, which is slightly less accurate
    lat_rad = std::atan2(sin_lat, cos_lat); // (19)

#if !defined(USE_CUSTOM_HT)
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

// Original Fortran implementation
// https://doi.org/10.13140/RG.2.1.1113.3602

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -5,
    /*.display_name                =*/ "Fukushima 2006 (x1)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Toshio Fukushima",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "Fortran",
    /*.url                         =*/ "https://www.researchgate.net/publication/227215135_Transformation_from_Cartesian_to_Geodetic_Coordinates_Accelerated_by_Halley%27s_Method",
    /*.citation                    =*/ R"(Fukushima, Toshio. (2006). Transformation from Cartesian to Geodetic Coordinates Accelerated by Halley’s Method. Journal of Geodesy. 79. 689-693. 10.1007/s00190-006-0023-2.)"
);

}
// }}}

namespace fukushima_2006_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Consider a point within a * 1E-16 of the axis of rotation to be on it.
    constexpr auto a2_eps = ell.a2 * 1E-32;
    if (w2 <= a2_eps)
    {
        lat_rad = std::copysign(std::numbers::pi / 2, z);
        ht = std::abs(z) - ell.b;
        return;
    }

    const auto ec = 1 - ell.f; // SDW: was sqrt(ec2), which equals 1 - f
    // P is "p normalized", the distance from the polar axis in units of a
    const auto P = w / ell.a; // (2) SDW: was p*ainv
    const auto E = ell.e2; // (2)

    // (17) has a typo.  It gives S_0 = Z, but the Fortran uses S_0 = |z|/a.
    auto S_n = std::abs(z) / ell.a; // (17) SDW: was absz*ainv
    auto C_n = ec * P; // (17)
    const auto Z = ec * S_n; // (2), with S_n = S_0 = |z|/a

    // SDW: The Fortran applies one iteration, with the B_0 of (18), which holds only at the
    // starting values.  This loop uses the general B_n of (15).
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton correction factors
        const auto A_n2 = SQ(C_n) + SQ(S_n);
        const auto A_n = std::sqrt(A_n2); // (14)
        const auto A_n3 = A_n2 * A_n;
        const auto D_n = Z * A_n3 + E * CB(S_n); // (12)
        const auto F_n = P * A_n3 - E * CB(C_n); // (13)

        // Halley correction factor
        const auto B_n = 1.5 * E * S_n * SQ(C_n) *
            ((P * S_n - Z * C_n) * A_n - E * S_n * C_n); // (15)

        S_n = D_n * F_n - B_n * S_n; // (10)
        C_n = SQ(F_n) - B_n * C_n; // (11)
    }

    auto sin_lat = S_n;
    // SDW: The Fortran applies this factor of ec inside its one iteration.
    auto cos_lat = ec * C_n; // (21)

#ifdef USE_CUSTOM_HT
    const auto sin_lat2 = SQ(sin_lat);
    const auto cos_lat2 = SQ(cos_lat);
    // In the paper, (20) has b * A_{n+1} in place of a * sqrt(...), which is equal.
    ht = (w * cos_lat + std::abs(z) * sin_lat -
          ell.a * std::sqrt((1 - E) * sin_lat2 + cos_lat2)) /
         std::sqrt(sin_lat2 + cos_lat2); // (20)
#endif

    if (z < 0) // (19)
        sin_lat = -sin_lat;

    // SDW: was atan(s1/cc), then the sign of z, which is slightly less accurate
    lat_rad = std::atan2(sin_lat, cos_lat); // (19)

#if !defined(USE_CUSTOM_HT)
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

// Original Fortran implementation
// https://doi.org/10.13140/RG.2.1.1113.3602

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Fukushima 2006 (x2)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Toshio Fukushima",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "Fortran",
    /*.url                         =*/ "https://www.researchgate.net/publication/227215135_Transformation_from_Cartesian_to_Geodetic_Coordinates_Accelerated_by_Halley%27s_Method",
    /*.citation                    =*/ R"(Fukushima, Toshio. (2006). Transformation from Cartesian to Geodetic Coordinates Accelerated by Halley’s Method. Journal of Geodesy. 79. 689-693. 10.1007/s00190-006-0023-2.)"
);

}
// }}}

namespace fukushima_2006_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Consider a point within a * 1E-16 of the axis of rotation to be on it.
    constexpr auto a2_eps = ell.a2 * 1E-32;
    if (w2 <= a2_eps)
    {
        lat_rad = std::copysign(std::numbers::pi / 2, z);
        ht = std::abs(z) - ell.b;
        return;
    }

    const auto ec = 1 - ell.f; // SDW: was sqrt(ec2), which equals 1 - f
    // P is "p normalized", the distance from the polar axis in units of a
    const auto P = w / ell.a; // (2) SDW: was p*ainv
    const auto E = ell.e2; // (2)

    // (17) has a typo.  It gives S_0 = Z, but the Fortran uses S_0 = |z|/a.
    auto S_n = std::abs(z) / ell.a; // (17) SDW: was absz*ainv
    auto C_n = ec * P; // (17)
    const auto Z = ec * S_n; // (2), with S_n = S_0 = |z|/a

    // SDW: The Fortran applies one iteration, with the B_0 of (18), which holds only at the
    // starting values.  This loop uses the general B_n of (15).
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton correction factors
        const auto A_n2 = SQ(C_n) + SQ(S_n);
        const auto A_n = std::sqrt(A_n2); // (14)
        const auto A_n3 = A_n2 * A_n;
        const auto D_n = Z * A_n3 + E * CB(S_n); // (12)
        const auto F_n = P * A_n3 - E * CB(C_n); // (13)

        // Halley correction factor
        const auto B_n = 1.5 * E * S_n * SQ(C_n) *
            ((P * S_n - Z * C_n) * A_n - E * S_n * C_n); // (15)

        S_n = D_n * F_n - B_n * S_n; // (10)
        C_n = SQ(F_n) - B_n * C_n; // (11)
    }

    auto sin_lat = S_n;
    // SDW: The Fortran applies this factor of ec inside its one iteration.
    auto cos_lat = ec * C_n; // (21)

#ifdef USE_CUSTOM_HT
    const auto sin_lat2 = SQ(sin_lat);
    const auto cos_lat2 = SQ(cos_lat);
    // In the paper, (20) has b * A_{n+1} in place of a * sqrt(...), which is equal.
    ht = (w * cos_lat + std::abs(z) * sin_lat -
          ell.a * std::sqrt((1 - E) * sin_lat2 + cos_lat2)) /
         std::sqrt(sin_lat2 + cos_lat2); // (20)
#endif

    if (z < 0) // (19)
        sin_lat = -sin_lat;

    // SDW: was atan(s1/cc), then the sign of z, which is slightly less accurate
    lat_rad = std::atan2(sin_lat, cos_lat); // (19)

#if !defined(USE_CUSTOM_HT)
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

// Original Fortran implementation
// https://doi.org/10.13140/RG.2.1.1113.3602

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -5,
    /*.display_name                =*/ "Fukushima 2006 (c.h.) (x1)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Toshio Fukushima",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "Fortran",
    /*.url                         =*/ "https://www.researchgate.net/publication/227215135_Transformation_from_Cartesian_to_Geodetic_Coordinates_Accelerated_by_Halley%27s_Method",
    /*.citation                    =*/ R"(Fukushima, Toshio. (2006). Transformation from Cartesian to Geodetic Coordinates Accelerated by Halley’s Method. Journal of Geodesy. 79. 689-693. 10.1007/s00190-006-0023-2.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace fukushima_2006_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Consider a point within a * 1E-16 of the axis of rotation to be on it.
    constexpr auto a2_eps = ell.a2 * 1E-32;
    if (w2 <= a2_eps)
    {
        lat_rad = std::copysign(std::numbers::pi / 2, z);
        ht = std::abs(z) - ell.b;
        return;
    }

    const auto ec = 1 - ell.f; // SDW: was sqrt(ec2), which equals 1 - f
    // P is "p normalized", the distance from the polar axis in units of a
    const auto P = w / ell.a; // (2) SDW: was p*ainv
    const auto E = ell.e2; // (2)

    // (17) has a typo.  It gives S_0 = Z, but the Fortran uses S_0 = |z|/a.
    auto S_n = std::abs(z) / ell.a; // (17) SDW: was absz*ainv
    auto C_n = ec * P; // (17)
    const auto Z = ec * S_n; // (2), with S_n = S_0 = |z|/a

    // SDW: The Fortran applies one iteration, with the B_0 of (18), which holds only at the
    // starting values.  This loop uses the general B_n of (15).
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton correction factors
        const auto A_n2 = SQ(C_n) + SQ(S_n);
        const auto A_n = std::sqrt(A_n2); // (14)
        const auto A_n3 = A_n2 * A_n;
        const auto D_n = Z * A_n3 + E * CB(S_n); // (12)
        const auto F_n = P * A_n3 - E * CB(C_n); // (13)

        // Halley correction factor
        const auto B_n = 1.5 * E * S_n * SQ(C_n) *
            ((P * S_n - Z * C_n) * A_n - E * S_n * C_n); // (15)

        S_n = D_n * F_n - B_n * S_n; // (10)
        C_n = SQ(F_n) - B_n * C_n; // (11)
    }

    auto sin_lat = S_n;
    // SDW: The Fortran applies this factor of ec inside its one iteration.
    auto cos_lat = ec * C_n; // (21)

#ifdef USE_CUSTOM_HT
    const auto sin_lat2 = SQ(sin_lat);
    const auto cos_lat2 = SQ(cos_lat);
    // In the paper, (20) has b * A_{n+1} in place of a * sqrt(...), which is equal.
    ht = (w * cos_lat + std::abs(z) * sin_lat -
          ell.a * std::sqrt((1 - E) * sin_lat2 + cos_lat2)) /
         std::sqrt(sin_lat2 + cos_lat2); // (20)
#endif

    if (z < 0) // (19)
        sin_lat = -sin_lat;

    // SDW: was atan(s1/cc), then the sign of z, which is slightly less accurate
    lat_rad = std::atan2(sin_lat, cos_lat); // (19)

#if !defined(USE_CUSTOM_HT)
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

// Original Fortran implementation
// https://doi.org/10.13140/RG.2.1.1113.3602

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Fukushima 2006 (c.h.) (x2)",
    /*.algo_author                 =*/ "Toshio Fukushima",
    /*.code_copyright              =*/ "Toshio Fukushima",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "Fortran",
    /*.url                         =*/ "https://www.researchgate.net/publication/227215135_Transformation_from_Cartesian_to_Geodetic_Coordinates_Accelerated_by_Halley%27s_Method",
    /*.citation                    =*/ R"(Fukushima, Toshio. (2006). Transformation from Cartesian to Geodetic Coordinates Accelerated by Halley’s Method. Journal of Geodesy. 79. 689-693. 10.1007/s00190-006-0023-2.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace geographiclib
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;
    //constexpr auto maxrad = 2 * ell.a / std::numeric_limits<double>::epsilon();

    //auto w = hypot(x, y);
    //double sin_lambda = w != 0 ? y / w : 0;
    //double cos_lambda = w != 0 ? x / w : 1;
    //ht = hypot(w, z);      // Distance to center of earth
    ht = std::sqrt(w2 + z2);      // Distance to center of earth
    double sin_lat = 0;
    double cos_lat = 0;

#if 0
    if (ht > maxrad)
    {
        // We really far away (> 12 million light years); treat the earth as a
        // point and ht, above, is an acceptable approximation to the height.
        // This avoids overflow, e.g., in the computation of disc below.  It's
        // possible that ht has overflowed to inf; but that's OK.
        //
        // Treat the case x, y finite, but w overflows to +inf by scaling by 2.
        w = fast_hypot(x/2, y/2);
        sin_lambda = w != 0 ? (y/2) / w : 0;
        cos_lambda = w != 0 ? (x/2) / w : 1;
        const auto H = fast_hypot(z/2, w);
        sin_lat = (z/2) / H;
        cos_lat = w / H;
    }
    else
#endif
    if constexpr (e4 == 0)
    {
        // Treat the spherical case.  Dealing with underflow in the general case
        // with e2 = 0 is difficult.  Origin maps to N pole same as with
        // ellipsoid.
        const auto H = fast_hypot(ht == 0 ? 1 : z, w);
        sin_lat = (ht == 0 ? 1 : z) / H;
        cos_lat = w / H;
#ifdef USE_CUSTOM_HT
        ht -= ell.a;
#endif
    }
    else
    {
        // Treat prolate spheroids by swapping w and z here and by switching
        // the arguments to phi = atan2(...) at the end.
        //auto p = SQ(w / ell.a);
        auto p = w2 / ell.a2;
        //auto q = (1 - ell.e2) * SQ(z / ell.a);
        auto q = (1 - ell.e2) * (z2 / ell.a2);
        const auto r = (p + q - e4) / 6;

        if constexpr (ell.f < 0)
        {
            std::swap(p, q);
        }

        if (!(e4 * q == 0 && r <= 0)) // NOLINT(readability-simplify-boolean-expr)
        {
            // Avoid possible division by zero when r = 0 by multiplying
            // equations for s and t by r^3 and r, resp.
            const auto S = e4 * p * q / 4; // S = r^3 * s
            const auto r2 = SQ(r);
            const auto r3 = r * r2;
            const auto disc = S * (2 * r3 + S);
            auto u = r;
            if (disc >= 0)
            {
                auto T3 = S + r3;
                // Pick the sign on the sqrt to maximize abs(T3).  This minimizes
                // loss of precision due to cancellation.  The result is unchanged
                // because of the way the T is used in definition of u.
                T3 += T3 < 0 ? -std::sqrt(disc) : std::sqrt(disc); // T3 = (r * t)^3
                // N.B. cbrt always returns the real root.  cbrt(-8) = -2.
                const auto T = std::cbrt(T3); // T = r * t
                // T can be zero; but then r2 / T -> 0.
                u += T + (T != 0 ? r2 / T : 0);
            }
            else
            {
                // T is complex, but the way u is defined the result is real.
                const auto ang = std::atan2(std::sqrt(-disc), -(S + r3));
                // There are three possible cube roots.  We choose the root which
                // avoids cancellation.  Note that disc < 0 implies that r < 0.
                u += 2 * r * std::cos(ang / 3);
            }
            const auto v = std::sqrt(SQ(u) + e4 * q); // guaranteed positive
            // Avoid loss of accuracy when u < 0.  Underflow doesn't occur in
            // e4 * q / (v - u) because u ~ e^4 when q is small and u < 0.
            const auto uv = u < 0 ? e4 * q / (v - u) : u + v; // u+v, guaranteed positive
            // Need to guard against w_ going negative due to roundoff in uv - q.
            const auto w_ = std::max(0.0, std::abs(ell.e2) * (uv - q) / (2 * v));
            // Rearrange expression for k to avoid loss of accuracy due to
            // subtraction.  Division by 0 not possible because uv > 0, w_ >= 0.
            const auto k = uv / (std::sqrt(uv + SQ(w_)) + w_);
            const auto k1 = ell.f >= 0 ? k : k - ell.e2;
            const auto k2 = ell.f >= 0 ? k + ell.e2 : k;
#ifdef USE_CUSTOM_HT
            const auto d = k1 * w / k2;
#endif
            const auto H = fast_hypot(z/k1, w/k2);
            sin_lat = (z/k1) / H;
            cos_lat = (w/k2) / H;
#ifdef USE_CUSTOM_HT
            ht = (1 - (1 - ell.e2)/k1) * fast_hypot(d, z);
#endif
        }
        else
        {
            // e4 * q == 0 && r <= 0
            // This leads to k = 0 (oblate, equatorial plane) and k + e^2 = 0
            // (prolate, rotation axis) and the generation of 0/0 in the general
            // formulas for phi and ht.  using the general formula and division by 0
            // in formula for ht.  So handle this case by taking the limits:
            // f > 0: z -> 0, k      ->   e2 * sqrt(q)/sqrt(e4 - p)
            // f < 0: w -> 0, k + e2 -> - e2 * sqrt(q)/sqrt(e4 - p)
            const auto zz = std::sqrt((ell.f >= 0 ? e4 - p : p) / (1 - ell.e2));
            const auto xx = std::sqrt(ell.f <  0 ? e4 - p : p);
            const auto H = fast_hypot(zz, xx);
            sin_lat = zz / H;
            cos_lat = xx / H;
            if (z < 0)
                sin_lat = -sin_lat; // for tiny negative z (not for prolate)

#ifdef USE_CUSTOM_HT
            ht = -ell.a * (ell.f >= 0 ? (1 - ell.e2) : 1) * H / std::abs(ell.e2);
#endif
        }
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    //lon_rad = std::atan2(sin_lambda, cos_lambda);

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
    // This is faster but less accurate than above.
    //normalize(cos_lat, sin_lat);
    //ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "GeographicLib",
    /*.algo_author                 =*/ "Charles F. F. Karney",
    /*.code_copyright              =*/ "Charles Karney",
    /*.license                     =*/ "MIT/X11",
    /*.orig_impl_lang              =*/ "C++",
    /*.url                         =*/ "https://github.com/geographiclib/geographiclib/blob/main/src/Geocentric.cpp#L51",
    /*.citation                    =*/ R"(Geodesics on an ellipsoid of revolution
Charles F. F. Karney
https://arxiv.org/abs/1102.1215)"
);

}
// }}}

namespace geographiclib_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;
    //constexpr auto maxrad = 2 * ell.a / std::numeric_limits<double>::epsilon();

    //auto w = hypot(x, y);
    //double sin_lambda = w != 0 ? y / w : 0;
    //double cos_lambda = w != 0 ? x / w : 1;
    //ht = hypot(w, z);      // Distance to center of earth
    ht = std::sqrt(w2 + z2);      // Distance to center of earth
    double sin_lat = 0;
    double cos_lat = 0;

#if 0
    if (ht > maxrad)
    {
        // We really far away (> 12 million light years); treat the earth as a
        // point and ht, above, is an acceptable approximation to the height.
        // This avoids overflow, e.g., in the computation of disc below.  It's
        // possible that ht has overflowed to inf; but that's OK.
        //
        // Treat the case x, y finite, but w overflows to +inf by scaling by 2.
        w = fast_hypot(x/2, y/2);
        sin_lambda = w != 0 ? (y/2) / w : 0;
        cos_lambda = w != 0 ? (x/2) / w : 1;
        const auto H = fast_hypot(z/2, w);
        sin_lat = (z/2) / H;
        cos_lat = w / H;
    }
    else
#endif
    if constexpr (e4 == 0)
    {
        // Treat the spherical case.  Dealing with underflow in the general case
        // with e2 = 0 is difficult.  Origin maps to N pole same as with
        // ellipsoid.
        const auto H = fast_hypot(ht == 0 ? 1 : z, w);
        sin_lat = (ht == 0 ? 1 : z) / H;
        cos_lat = w / H;
#ifdef USE_CUSTOM_HT
        ht -= ell.a;
#endif
    }
    else
    {
        // Treat prolate spheroids by swapping w and z here and by switching
        // the arguments to phi = atan2(...) at the end.
        //auto p = SQ(w / ell.a);
        auto p = w2 / ell.a2;
        //auto q = (1 - ell.e2) * SQ(z / ell.a);
        auto q = (1 - ell.e2) * (z2 / ell.a2);
        const auto r = (p + q - e4) / 6;

        if constexpr (ell.f < 0)
        {
            std::swap(p, q);
        }

        if (!(e4 * q == 0 && r <= 0)) // NOLINT(readability-simplify-boolean-expr)
        {
            // Avoid possible division by zero when r = 0 by multiplying
            // equations for s and t by r^3 and r, resp.
            const auto S = e4 * p * q / 4; // S = r^3 * s
            const auto r2 = SQ(r);
            const auto r3 = r * r2;
            const auto disc = S * (2 * r3 + S);
            auto u = r;
            if (disc >= 0)
            {
                auto T3 = S + r3;
                // Pick the sign on the sqrt to maximize abs(T3).  This minimizes
                // loss of precision due to cancellation.  The result is unchanged
                // because of the way the T is used in definition of u.
                T3 += T3 < 0 ? -std::sqrt(disc) : std::sqrt(disc); // T3 = (r * t)^3
                // N.B. cbrt always returns the real root.  cbrt(-8) = -2.
                const auto T = std::cbrt(T3); // T = r * t
                // T can be zero; but then r2 / T -> 0.
                u += T + (T != 0 ? r2 / T : 0);
            }
            else
            {
                // T is complex, but the way u is defined the result is real.
                const auto ang = std::atan2(std::sqrt(-disc), -(S + r3));
                // There are three possible cube roots.  We choose the root which
                // avoids cancellation.  Note that disc < 0 implies that r < 0.
                u += 2 * r * std::cos(ang / 3);
            }
            const auto v = std::sqrt(SQ(u) + e4 * q); // guaranteed positive
            // Avoid loss of accuracy when u < 0.  Underflow doesn't occur in
            // e4 * q / (v - u) because u ~ e^4 when q is small and u < 0.
            const auto uv = u < 0 ? e4 * q / (v - u) : u + v; // u+v, guaranteed positive
            // Need to guard against w_ going negative due to roundoff in uv - q.
            const auto w_ = std::max(0.0, std::abs(ell.e2) * (uv - q) / (2 * v));
            // Rearrange expression for k to avoid loss of accuracy due to
            // subtraction.  Division by 0 not possible because uv > 0, w_ >= 0.
            const auto k = uv / (std::sqrt(uv + SQ(w_)) + w_);
            const auto k1 = ell.f >= 0 ? k : k - ell.e2;
            const auto k2 = ell.f >= 0 ? k + ell.e2 : k;
#ifdef USE_CUSTOM_HT
            const auto d = k1 * w / k2;
#endif
            const auto H = fast_hypot(z/k1, w/k2);
            sin_lat = (z/k1) / H;
            cos_lat = (w/k2) / H;
#ifdef USE_CUSTOM_HT
            ht = (1 - (1 - ell.e2)/k1) * fast_hypot(d, z);
#endif
        }
        else
        {
            // e4 * q == 0 && r <= 0
            // This leads to k = 0 (oblate, equatorial plane) and k + e^2 = 0
            // (prolate, rotation axis) and the generation of 0/0 in the general
            // formulas for phi and ht.  using the general formula and division by 0
            // in formula for ht.  So handle this case by taking the limits:
            // f > 0: z -> 0, k      ->   e2 * sqrt(q)/sqrt(e4 - p)
            // f < 0: w -> 0, k + e2 -> - e2 * sqrt(q)/sqrt(e4 - p)
            const auto zz = std::sqrt((ell.f >= 0 ? e4 - p : p) / (1 - ell.e2));
            const auto xx = std::sqrt(ell.f <  0 ? e4 - p : p);
            const auto H = fast_hypot(zz, xx);
            sin_lat = zz / H;
            cos_lat = xx / H;
            if (z < 0)
                sin_lat = -sin_lat; // for tiny negative z (not for prolate)

#ifdef USE_CUSTOM_HT
            ht = -ell.a * (ell.f >= 0 ? (1 - ell.e2) : 1) * H / std::abs(ell.e2);
#endif
        }
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    //lon_rad = std::atan2(sin_lambda, cos_lambda);

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
    // This is faster but less accurate than above.
    //normalize(cos_lat, sin_lat);
    //ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "GeographicLib (c.h.)",
    /*.algo_author                 =*/ "Charles F. F. Karney",
    /*.code_copyright              =*/ "Charles Karney",
    /*.license                     =*/ "MIT/X11",
    /*.orig_impl_lang              =*/ "C++",
    /*.url                         =*/ "https://github.com/geographiclib/geographiclib/blob/main/src/Geocentric.cpp#L51",
    /*.citation                    =*/ R"(Geodesics on an ellipsoid of revolution
Charles F. F. Karney
https://arxiv.org/abs/1102.1215)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace geotransformCpp
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    // UPPER BOUNDS ON POINT

    //const auto ARat1  = std::pow((ell.a + 50005), 2);
    constexpr auto ARat1 = SQ(ell.a + 50005);
    //const auto ARat2  = ARat1 / std::pow((ell.b + 50005), 2);
    constexpr auto ARat2 = ARat1 / SQ(ell.b + 50005);

    // LOWER BOUNDS ON POINT

    //const auto BRat1  = std::pow((ell.a - 10005), 2);
    constexpr auto BRat1 = SQ(ell.a - 10005);
    //const auto BRat2  = BRat1 / std::pow((ell.b - 10005), 2);
    constexpr auto BRat2 = BRat1 / SQ(ell.b - 10005);

    constexpr auto B1 = 0.100225438677758E+01;
    constexpr auto B2 = -0.393246903633930E-04;
    constexpr auto B3 = 0.241216653453483E+12;
    constexpr auto B4 = 0.133733602228679E+14;
    constexpr auto B5 = 0.984537701867943E+00;

    [[maybe_unused]] double
        // w2 = 0,
        // w = 0,
        // z2 = 0,
        testu = 0,
        testb = 0,
        top = 0,
        top2 = 0,
        rr = 0,
        q = 0,
        s12 = 0,
        rnn = 0,
        s1 = 0,
        // zp2 = 0,
        // wp = 0,
        // wp2 = 0,
        cf = 0,
        gee = 0,
        alpha = 0,
        cl = 0,
        arg2 = 0,
        p = 0,
        xarg = 0,
        r2 = 0,
        r1 = 0,
        ro = 0,
        s = 0,
        roe = 0,
        arg = 0,
        v = 0,
        zo = 0;

    //for (int i=0; i < count; i++)
    //{

    /* CHECK FOR SPECIAL CASES*/

    if (x == 0)
    {
        if (y > 0)
        {
            lat_rad = std::numbers::pi / 2;
        }
        else
        {
            if (y < 0)
            {
                //lon_rad = -std::numbers::pi / 2;
            }
            else
            {
                if (z > 0)
                {
                    lat_rad = std::numbers::pi / 2;
                    //lon_rad = 0;
                    //ht = z;
                    ht = z - ell.b;
                    return;
                }
                else
                {
                    if (z < 0)
                    {
                        lat_rad = -std::numbers::pi / 2;
                        //lon_rad = 0;
                        //ht = z;
                        ht = -(z + ell.b);
                        return;
                    }
                    else
                    {
                        lat_rad = 0;
                        //lon_rad = 0;
                        ht = 0;
                        return;
                    }
                }
            }
        }
    }

    /* END OF SPECIAL CASES */

    testu = w2 + ARat2 * z2;
    testb = w2 + BRat2 * z2;

    if ((testb > BRat1) && (testu < ARat1))
    {
        /*POINT IS BETWEEN-10 KIL AND 50 KIL, SO COMPUTE TANGENT LATITUDE */

        top = z * (B1 + (B2 * w2 + B3) / (B4 + w2 * B5 + z2));

        top2 = top * top;

        rr = top2 + w2;

        q = std::sqrt(rr);

#ifdef USE_CUSTOM_HT
        /* ****************************************************************

        COMPUTE H IN LINE SQUARE ROOT OF 1-ell.e2*SIN*SIN.  USE SHORT BINOMIAL
        EXPANSION PLUS ONE ITERATION OF NEWTON'S METHOD FOR SQUARE ROOTS.
        */

        s12 = top2 / rr;

        rnn = ell.a / ((0.25 - 0.25 * ell.e2 * s12 + .9999944354799 / 4) +
                       (0.25 - 0.25 * ell.e2 * s12) /
                       (0.25 - 0.25 * ell.e2 * s12 + .9999944354799 / 4));
        s1 = top / q;

        /******************************************************************/

        /* TEST FOR H NEAR POLE.  if SIN(_)² <= SIN(45.)² THEN NOT NEAR A POLE.*/

        if (s12 < 0.5)
            ht = q - rnn;
        else
            //ht = z / s1 + ((ell.e2 - 1) * rnn);
            ht = z / s1 - (1 - ell.e2) * rnn;
#endif
        //lat_rad = std::atan(top / w);
        lat_rad = std::atan2(top, w);
        //lon_rad = std::atan2(y, x);
    }
    /* POINT ABOVE 50 KILOMETERS OR BELOW -10 KILOMETERS  */
    else /* Do Exact Solution  ************ */
    {
        cf = 54 * ell.b2 * z2;

        //gee = w2 - ((ell.e2 - 1) * z2) - ell.e2 * (ell.a2 - ell.b2);
        // a2-b2 == a2*e2
        //gee = w2 + (1 - ell.e2) * z2 - ell.e2 * (ell.a2 - ell.b2);
        gee = w2 + (1 - ell.e2) * z2 - ell.e2 * ell.a2 * ell.e2;

        alpha = cf / (gee * gee);

        cl = e4 * w2 * alpha / gee;

        arg2 = cl * (cl + 2);

        s1 = 1 + cl + std::sqrt(arg2);

        //s = std::pow(s1, (1.0 / 3));
        s = std::cbrt(s1);

        //p = alpha / (3 * std::pow((s + (1 / s) + 1), 2));
        p = alpha / (3 * SQ(s + (1 / s) + 1));

        xarg = 1 + (2 * e4 * p);

        q = std::sqrt(xarg);

        r2 = -p * (2 * (1 - ell.e2) * z2 / (q * (1 + q)) + w2);

        r1 = (1 + (1 / q));

        r2 /= ell.a2;

        /* DUE TO PRECISION ERRORS THE ARGUMENT MAY BECOME NEGATIVE IF SO SET THE ARGUMENT TO ZERO.*/

        if (r1 + r2 > 0)
            ro = ell.a * std::sqrt(0.5 * (r1 + r2));
        else
            ro = 0;

        ro = ro - p * ell.e2 * w / (1 + q);

        // unused expression arg0 = std::pow((w - ell.e2 * ro),2) + z2;

        roe = ell.e2 * ro;
        //arg = std::pow((w - roe), 2) + z2;
        arg = SQ(w - roe) + z2;
        v = std::sqrt(arg - ell.e2 * z2);

        // b2/a == b*(1-f) == a*(1-e2)
        //zo = (ell.b2 / ell.a) * z / v;
        zo = (ell.a * (1 - ell.e2)) * z / v;

#ifdef USE_CUSTOM_HT
        // b2/a == b*(1-f) == a*(1-e2)
        //ht = std::sqrt(arg) * (1 - (ell.b2 / ell.a) / v);
        ht = std::sqrt(arg) * (1 - (ell.a * (1 - ell.e2)) / v);
#endif

        // (a2-b2)/b2 == ep2
        //top = z + ((ell.a2 - ell.b2) / ell.b2) * zo;
        top = z + ell.ep2 * zo;

        //lat_rad = std::atan(top / w);
        lat_rad = std::atan2(top, w);
        //lon_rad = std::atan2(y, x);
    } /* end of Exact solution */

    //} // end for

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -4,
    /*.display_name                =*/ "geotransformCpp",
    /*.algo_author                 =*/ "R. Toms",
    /*.code_copyright              =*/ "SEDRIS",
    /*.license                     =*/ "\"This software was developed for use by the United States Government with unlimited rights.\"",
    /*.orig_impl_lang              =*/ "C++",
    /*.url                         =*/ "https://web.archive.org/web/20200225202506/http://www.ai.sri.com/geotransform/download.shtml",
    /*.citation                    =*/ R"(geotransformCpp 1.5
file:Gcc_To_Gdc_Converter.cpp)"
);

}
// }}}

namespace geotransformCpp_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    // UPPER BOUNDS ON POINT

    //const auto ARat1  = std::pow((ell.a + 50005), 2);
    constexpr auto ARat1 = SQ(ell.a + 50005);
    //const auto ARat2  = ARat1 / std::pow((ell.b + 50005), 2);
    constexpr auto ARat2 = ARat1 / SQ(ell.b + 50005);

    // LOWER BOUNDS ON POINT

    //const auto BRat1  = std::pow((ell.a - 10005), 2);
    constexpr auto BRat1 = SQ(ell.a - 10005);
    //const auto BRat2  = BRat1 / std::pow((ell.b - 10005), 2);
    constexpr auto BRat2 = BRat1 / SQ(ell.b - 10005);

    constexpr auto B1 = 0.100225438677758E+01;
    constexpr auto B2 = -0.393246903633930E-04;
    constexpr auto B3 = 0.241216653453483E+12;
    constexpr auto B4 = 0.133733602228679E+14;
    constexpr auto B5 = 0.984537701867943E+00;

    [[maybe_unused]] double
        // w2 = 0,
        // w = 0,
        // z2 = 0,
        testu = 0,
        testb = 0,
        top = 0,
        top2 = 0,
        rr = 0,
        q = 0,
        s12 = 0,
        rnn = 0,
        s1 = 0,
        // zp2 = 0,
        // wp = 0,
        // wp2 = 0,
        cf = 0,
        gee = 0,
        alpha = 0,
        cl = 0,
        arg2 = 0,
        p = 0,
        xarg = 0,
        r2 = 0,
        r1 = 0,
        ro = 0,
        s = 0,
        roe = 0,
        arg = 0,
        v = 0,
        zo = 0;

    //for (int i=0; i < count; i++)
    //{

    /* CHECK FOR SPECIAL CASES*/

    if (x == 0)
    {
        if (y > 0)
        {
            lat_rad = std::numbers::pi / 2;
        }
        else
        {
            if (y < 0)
            {
                //lon_rad = -std::numbers::pi / 2;
            }
            else
            {
                if (z > 0)
                {
                    lat_rad = std::numbers::pi / 2;
                    //lon_rad = 0;
                    //ht = z;
                    ht = z - ell.b;
                    return;
                }
                else
                {
                    if (z < 0)
                    {
                        lat_rad = -std::numbers::pi / 2;
                        //lon_rad = 0;
                        //ht = z;
                        ht = -(z + ell.b);
                        return;
                    }
                    else
                    {
                        lat_rad = 0;
                        //lon_rad = 0;
                        ht = 0;
                        return;
                    }
                }
            }
        }
    }

    /* END OF SPECIAL CASES */

    testu = w2 + ARat2 * z2;
    testb = w2 + BRat2 * z2;

    if ((testb > BRat1) && (testu < ARat1))
    {
        /*POINT IS BETWEEN-10 KIL AND 50 KIL, SO COMPUTE TANGENT LATITUDE */

        top = z * (B1 + (B2 * w2 + B3) / (B4 + w2 * B5 + z2));

        top2 = top * top;

        rr = top2 + w2;

        q = std::sqrt(rr);

#ifdef USE_CUSTOM_HT
        /* ****************************************************************

        COMPUTE H IN LINE SQUARE ROOT OF 1-ell.e2*SIN*SIN.  USE SHORT BINOMIAL
        EXPANSION PLUS ONE ITERATION OF NEWTON'S METHOD FOR SQUARE ROOTS.
        */

        s12 = top2 / rr;

        rnn = ell.a / ((0.25 - 0.25 * ell.e2 * s12 + .9999944354799 / 4) +
                       (0.25 - 0.25 * ell.e2 * s12) /
                       (0.25 - 0.25 * ell.e2 * s12 + .9999944354799 / 4));
        s1 = top / q;

        /******************************************************************/

        /* TEST FOR H NEAR POLE.  if SIN(_)² <= SIN(45.)² THEN NOT NEAR A POLE.*/

        if (s12 < 0.5)
            ht = q - rnn;
        else
            //ht = z / s1 + ((ell.e2 - 1) * rnn);
            ht = z / s1 - (1 - ell.e2) * rnn;
#endif
        //lat_rad = std::atan(top / w);
        lat_rad = std::atan2(top, w);
        //lon_rad = std::atan2(y, x);
    }
    /* POINT ABOVE 50 KILOMETERS OR BELOW -10 KILOMETERS  */
    else /* Do Exact Solution  ************ */
    {
        cf = 54 * ell.b2 * z2;

        //gee = w2 - ((ell.e2 - 1) * z2) - ell.e2 * (ell.a2 - ell.b2);
        // a2-b2 == a2*e2
        //gee = w2 + (1 - ell.e2) * z2 - ell.e2 * (ell.a2 - ell.b2);
        gee = w2 + (1 - ell.e2) * z2 - ell.e2 * ell.a2 * ell.e2;

        alpha = cf / (gee * gee);

        cl = e4 * w2 * alpha / gee;

        arg2 = cl * (cl + 2);

        s1 = 1 + cl + std::sqrt(arg2);

        //s = std::pow(s1, (1.0 / 3));
        s = std::cbrt(s1);

        //p = alpha / (3 * std::pow((s + (1 / s) + 1), 2));
        p = alpha / (3 * SQ(s + (1 / s) + 1));

        xarg = 1 + (2 * e4 * p);

        q = std::sqrt(xarg);

        r2 = -p * (2 * (1 - ell.e2) * z2 / (q * (1 + q)) + w2);

        r1 = (1 + (1 / q));

        r2 /= ell.a2;

        /* DUE TO PRECISION ERRORS THE ARGUMENT MAY BECOME NEGATIVE IF SO SET THE ARGUMENT TO ZERO.*/

        if (r1 + r2 > 0)
            ro = ell.a * std::sqrt(0.5 * (r1 + r2));
        else
            ro = 0;

        ro = ro - p * ell.e2 * w / (1 + q);

        // unused expression arg0 = std::pow((w - ell.e2 * ro),2) + z2;

        roe = ell.e2 * ro;
        //arg = std::pow((w - roe), 2) + z2;
        arg = SQ(w - roe) + z2;
        v = std::sqrt(arg - ell.e2 * z2);

        // b2/a == b*(1-f) == a*(1-e2)
        //zo = (ell.b2 / ell.a) * z / v;
        zo = (ell.a * (1 - ell.e2)) * z / v;

#ifdef USE_CUSTOM_HT
        // b2/a == b*(1-f) == a*(1-e2)
        //ht = std::sqrt(arg) * (1 - (ell.b2 / ell.a) / v);
        ht = std::sqrt(arg) * (1 - (ell.a * (1 - ell.e2)) / v);
#endif

        // (a2-b2)/b2 == ep2
        //top = z + ((ell.a2 - ell.b2) / ell.b2) * zo;
        top = z + ell.ep2 * zo;

        //lat_rad = std::atan(top / w);
        lat_rad = std::atan2(top, w);
        //lon_rad = std::atan2(y, x);
    } /* end of Exact solution */

    //} // end for

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -4,
    /*.display_name                =*/ "geotransformCpp (c.h.)",
    /*.algo_author                 =*/ "R. Toms",
    /*.code_copyright              =*/ "SEDRIS",
    /*.license                     =*/ "\"This software was developed for use by the United States Government with unlimited rights.\"",
    /*.orig_impl_lang              =*/ "C++",
    /*.url                         =*/ "https://web.archive.org/web/20200225202506/http://www.ai.sri.com/geotransform/download.shtml",
    /*.citation                    =*/ R"(geotransformCpp 1.5
file:Gcc_To_Gdc_Converter.cpp)"
);

#undef USE_CUSTOM_HT
}
// }}}

// The gersten_1961 functions follow Gersten's method as Olson (1988) gives it in equations
// (1) through (12), with the corrections from the FORTRAN in his appendix.
// D. K. Olson, "Calculation of Geodetic Coordinates from Earth-Centered, Earth-Fixed
// Coordinates," Journal of Guidance, Control, and Dynamics, Vol. 11, No. 2, 1988,
// pp. 188-190.  https://doi.org/10.2514/3.56461

namespace gersten_1961
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);
    const auto e_ = ell.a * ell.e2 / r;
    const auto c = w / r;
    const auto s = z / r;

    const auto cos_lat_lat_ = 1 - 0.5 * e_ * e_ * s * s * c * c;
    // SDW: Olson (1988) prints equation (3) without the factor e_, but his FORTRAN has it.
    const auto sin_lat_lat_ = e_ * s * c * (1 + e_ - (2 * e_ - 0.5 * ell.e2) * s * s);

    auto sin_lat = s * cos_lat_lat_ + c * sin_lat_lat_;
    auto cos_lat = c * cos_lat_lat_ - s * sin_lat_lat_;

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    // SDW: Olson (1988) prints equation (10) with -(0.25 * ell.e2 - e_) * s * s, but his
    // FORTRAN has a plus sign.
    ht = r - ell.a + 0.5 * ell.a * ell.e2 * s * s * (1 + e_ + (0.25 * ell.e2 - e_) * s * s);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Gersten 1961",
    /*.algo_author                 =*/ "R. H. Gersten",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "None",
    /*.citation                    =*/ R"(R. H. Gersten, "Geodetic Sub-Latitude and Altitude of a Space Vehicle," Journal of the Astronautical Sciences, Vol. 8, No. 1, Spring 1961, pp. 28-29.)"
);

}
// }}}

namespace gersten_1961_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);
    const auto e_ = ell.a * ell.e2 / r;
    const auto c = w / r;
    const auto s = z / r;

    const auto cos_lat_lat_ = 1 - 0.5 * e_ * e_ * s * s * c * c;
    // SDW: Olson (1988) prints equation (3) without the factor e_, but his FORTRAN has it.
    const auto sin_lat_lat_ = e_ * s * c * (1 + e_ - (2 * e_ - 0.5 * ell.e2) * s * s);

    auto sin_lat = s * cos_lat_lat_ + c * sin_lat_lat_;
    auto cos_lat = c * cos_lat_lat_ - s * sin_lat_lat_;

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    // SDW: Olson (1988) prints equation (10) with -(0.25 * ell.e2 - e_) * s * s, but his
    // FORTRAN has a plus sign.
    ht = r - ell.a + 0.5 * ell.a * ell.e2 * s * s * (1 + e_ + (0.25 * ell.e2 - e_) * s * s);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Gersten 1961 (c.h.)",
    /*.algo_author                 =*/ "R. H. Gersten",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "None",
    /*.citation                    =*/ R"(R. H. Gersten, "Geodetic Sub-Latitude and Altitude of a Space Vehicle," Journal of the Astronautical Sciences, Vol. 8, No. 1, Spring 1961, pp. 28-29.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace getchell_1972_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // The squares of the paper's x and y, which are in units of a
    const auto x2_ = w2 / ell.a2;
    const auto y2_ = z2 / ell.a2;
    const auto v2 = (1 - ell.e2) * y2_;

    // zeta is the paper's z.
    auto zeta = 1 + ell.e2 / std::sqrt(x2_ + y2_);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto R = std::sqrt(x2_ + v2 * zeta * zeta);
        const auto a = v2 * zeta * (zeta - 1) / R;
        zeta = (R + a * zeta) / (R + a - ell.e2); // (10)
    }

    lat_rad = std::atan2(z * zeta, w); // (7)

#ifdef USE_CUSTOM_HT
    ht = ell.a * (x2_ + y2_ * zeta - std::sqrt(x2_ + v2 * zeta * zeta)) /
         std::sqrt(x2_ + y2_ * zeta * zeta); // (9)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Getchell 1972 (x1)",
    /*.algo_author                 =*/ "B. C. Getchell",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF01228431",
    /*.citation                    =*/ R"(Getchell, B.C. Geodetic latitude and altitude from geocentric coordinates. Celestial Mechanics 5, 300–302 (1972). https://doi.org/10.1007/BF01228431)"
);

}
// }}}

namespace getchell_1972_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // The squares of the paper's x and y, which are in units of a
    const auto x2_ = w2 / ell.a2;
    const auto y2_ = z2 / ell.a2;
    const auto v2 = (1 - ell.e2) * y2_;

    // zeta is the paper's z.
    auto zeta = 1 + ell.e2 / std::sqrt(x2_ + y2_);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto R = std::sqrt(x2_ + v2 * zeta * zeta);
        const auto a = v2 * zeta * (zeta - 1) / R;
        zeta = (R + a * zeta) / (R + a - ell.e2); // (10)
    }

    lat_rad = std::atan2(z * zeta, w); // (7)

#ifdef USE_CUSTOM_HT
    ht = ell.a * (x2_ + y2_ * zeta - std::sqrt(x2_ + v2 * zeta * zeta)) /
         std::sqrt(x2_ + y2_ * zeta * zeta); // (9)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Getchell 1972 (x2)",
    /*.algo_author                 =*/ "B. C. Getchell",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF01228431",
    /*.citation                    =*/ R"(Getchell, B.C. Geodetic latitude and altitude from geocentric coordinates. Celestial Mechanics 5, 300–302 (1972). https://doi.org/10.1007/BF01228431)"
);

}
// }}}

namespace getchell_1972_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // The squares of the paper's x and y, which are in units of a
    const auto x2_ = w2 / ell.a2;
    const auto y2_ = z2 / ell.a2;
    const auto v2 = (1 - ell.e2) * y2_;

    // zeta is the paper's z.
    auto zeta = 1 + ell.e2 / std::sqrt(x2_ + y2_);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto R = std::sqrt(x2_ + v2 * zeta * zeta);
        const auto a = v2 * zeta * (zeta - 1) / R;
        zeta = (R + a * zeta) / (R + a - ell.e2); // (10)
    }

    lat_rad = std::atan2(z * zeta, w); // (7)

#ifdef USE_CUSTOM_HT
    ht = ell.a * (x2_ + y2_ * zeta - std::sqrt(x2_ + v2 * zeta * zeta)) /
         std::sqrt(x2_ + y2_ * zeta * zeta); // (9)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Getchell 1972 (c.h.) (x1)",
    /*.algo_author                 =*/ "B. C. Getchell",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF01228431",
    /*.citation                    =*/ R"(Getchell, B.C. Geodetic latitude and altitude from geocentric coordinates. Celestial Mechanics 5, 300–302 (1972). https://doi.org/10.1007/BF01228431)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace getchell_1972_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // The squares of the paper's x and y, which are in units of a
    const auto x2_ = w2 / ell.a2;
    const auto y2_ = z2 / ell.a2;
    const auto v2 = (1 - ell.e2) * y2_;

    // zeta is the paper's z.
    auto zeta = 1 + ell.e2 / std::sqrt(x2_ + y2_);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto R = std::sqrt(x2_ + v2 * zeta * zeta);
        const auto a = v2 * zeta * (zeta - 1) / R;
        zeta = (R + a * zeta) / (R + a - ell.e2); // (10)
    }

    lat_rad = std::atan2(z * zeta, w); // (7)

#ifdef USE_CUSTOM_HT
    ht = ell.a * (x2_ + y2_ * zeta - std::sqrt(x2_ + v2 * zeta * zeta)) /
         std::sqrt(x2_ + y2_ * zeta * zeta); // (9)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Getchell 1972 (c.h.) (x2)",
    /*.algo_author                 =*/ "B. C. Getchell",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF01228431",
    /*.citation                    =*/ R"(Getchell, B.C. Geodetic latitude and altitude from geocentric coordinates. Celestial Mechanics 5, 300–302 (1972). https://doi.org/10.1007/BF01228431)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace getchell_1972_series
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // The squares of the paper's x and y, which are in units of a
    const auto x2_ = w2 / ell.a2;
    const auto y2_ = z2 / ell.a2;
    const auto v2 = (1 - ell.e2) * y2_;

    const auto t = ell.e2 / std::sqrt(x2_ + v2);
    const auto c = x2_ / (x2_ + v2);

    // zeta is the paper's z.
    const auto zeta = 1 + t + c * SQ(t) + (5 * SQ(c) - 3 * c) * CB(t) / 2 +
                      (2 * c - 9 * SQ(c) + 8 * CB(c)) * POW4(t); // (11)

    lat_rad = std::atan2(z * zeta, w); // (7)

#ifdef USE_CUSTOM_HT
    ht = ell.a * (x2_ + y2_ * zeta - std::sqrt(x2_ + v2 * zeta * zeta)) /
         std::sqrt(x2_ + y2_ * zeta * zeta); // (9)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Getchell 1972 series",
    /*.algo_author                 =*/ "B. C. Getchell",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF01228431",
    /*.citation                    =*/ R"(Getchell, B.C. Geodetic latitude and altitude from geocentric coordinates. Celestial Mechanics 5, 300–302 (1972). https://doi.org/10.1007/BF01228431)"
);

}
// }}}

namespace getchell_1972_series_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // The squares of the paper's x and y, which are in units of a
    const auto x2_ = w2 / ell.a2;
    const auto y2_ = z2 / ell.a2;
    const auto v2 = (1 - ell.e2) * y2_;

    const auto t = ell.e2 / std::sqrt(x2_ + v2);
    const auto c = x2_ / (x2_ + v2);

    // zeta is the paper's z.
    const auto zeta = 1 + t + c * SQ(t) + (5 * SQ(c) - 3 * c) * CB(t) / 2 +
                      (2 * c - 9 * SQ(c) + 8 * CB(c)) * POW4(t); // (11)

    lat_rad = std::atan2(z * zeta, w); // (7)

#ifdef USE_CUSTOM_HT
    ht = ell.a * (x2_ + y2_ * zeta - std::sqrt(x2_ + v2 * zeta * zeta)) /
         std::sqrt(x2_ + y2_ * zeta * zeta); // (9)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Getchell 1972 series (c.h.)",
    /*.algo_author                 =*/ "B. C. Getchell",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF01228431",
    /*.citation                    =*/ R"(Getchell, B.C. Geodetic latitude and altitude from geocentric coordinates. Celestial Mechanics 5, 300–302 (1972). https://doi.org/10.1007/BF01228431)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace halley_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= halley_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_halley_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Halley (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HalleysMethod.html",
    /*.citation                    =*/ R"(Halley's Method: Δφ = (f * f′) / (f′ * f′ - 0.5 * f * f″))"
);

}
// }}}

namespace halley_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= halley_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_halley_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Halley (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HalleysMethod.html",
    /*.citation                    =*/ R"(Halley's Method: Δφ = (f * f′) / (f′ * f′ - 0.5 * f * f″))"
);

}
// }}}

namespace halley_quick_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = halley_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_halley_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Halley quick (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HalleysMethod.html",
    /*.citation                    =*/ R"(Halley's Method: Δφ = (f * f′) / (f′ * f′ - 0.5 * f * f″))"
);

}
// }}}

namespace halley_quick_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = halley_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_halley_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Halley quick (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HalleysMethod.html",
    /*.citation                    =*/ R"(Halley's Method: Δφ = (f * f′) / (f′ * f′ - 0.5 * f * f″))"
);

}
// }}}

// Hedgley (1976) solves the quartic (7) in the Lagrange multiplier with Ferrari's method, which
// loses most of its digits to cancellation in double.  Where the resolvent cubic has one real
// root, A2 can come out near 6E-10 from terms near 4, and QUART then returns the wrong root or
// misses the right one.  So the hedgley_1976 functions stay inaccurate.

namespace hedgley_1976
// {{{
{

template <std::floating_point T>
int quart(T R[5], T root[4]) noexcept
{
    int NI = 0;

    for (int J = 0; J < 5; ++J)
        R[J] /= R[4];
    const auto B = R[3];
    const auto C = R[2];
    const auto D = R[1];
    const auto E = R[0];

    const auto B1 = -C;
    const auto C1 = B * D - 4 * E;
    const auto D1 = -SQ(B) * E + 4 * C * E - SQ(D);

    const auto P = C1 - SQ(B1) / 3;
    const auto Q = D1 - B1 * C1 / 3 + 2 * CB(B1) / 27;

    const auto DELT = 18 * B1 * C1 * D1 - 4 * CB(B1) * D1 + SQ(B1 * C1);
    const auto DELV = -4 * CB(C1) - 27 * SQ(D1);
    const auto DEL = DELT + DELV;

    T Y;
    if (DEL < 0)
    {
        const auto RS = std::abs(CB(P / 3) + SQ(Q / 2));
        auto A = -Q / 2 + std::sqrt(RS);
        auto W = -Q / 2 - std::sqrt(RS);
        A = std::copysign(std::pow(std::abs(A), T{1} / 3), A);
        W = std::copysign(std::pow(std::abs(W), T{1} / 3), W);
        Y = A + W - B1 / 3;
    }
    else
    {
        const auto TN = std::sqrt(std::abs(-4 * P / 3));
        auto COS3A = T{-0.5} * Q * std::pow(-3 / P, T{1.5});
        if (std::abs(COS3A) > 1)
            COS3A = std::copysign(T{1}, COS3A);
        Y = TN * std::cos(std::acos(COS3A) / 3) - B1 / 3;
    }

    auto A2 = SQ(B) / 4 - C + Y;
    const auto B2 = B * Y / 2 - D;
    const auto C2 = SQ(Y) / 4 - E;

    T DX1, DX2, DEL1, DEL2;
    if (A2 == 0)
    {
        DEL1 = SQ(B / 2) - 4 * (Y / 2 - std::sqrt(C2));
        DEL2 = SQ(B / 2) - 4 * (Y / 2 + std::sqrt(C2));
        DX1 = B / 2;
        DX2 = B / 2;
    }
    else
    {
        A2 = std::abs(A2);
        const auto AM = std::sqrt(A2);
        const auto AN = B2 / (2 * AM);
        DX1 = B / 2 - AM;
        DX2 = B / 2 + AM;
        DEL1 = SQ(B / 2 - AM) - 4 * (Y / 2 - AN);
        DEL2 = SQ(B / 2 + AM) - 4 * (Y / 2 + AN);
    }

    if (DEL1 >= 0)
    {
        root[NI++] = -DX1 / 2 + std::sqrt(DEL1) / 2;
        root[NI++] = -DX1 / 2 - std::sqrt(DEL1) / 2;
    }
    if (DEL2 >= 0)
    {
        root[NI++] = -DX2 / 2 + std::sqrt(DEL2) / 2;
        root[NI++] = -DX2 / 2 - std::sqrt(DEL2) / 2;
    }
    return NI;
}

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Normalize in units of a.
    constexpr double a = 1;
    constexpr double b = ell.b / ell.a;
    const auto x0 = x / ell.a;
    const auto y0 = y / ell.a;
    const auto z0 = z / ell.a;

    // the coefficients of the quartic (7) in ascending order
    double R[5];
    R[4] = 1 / SQ(a * b);
    R[3] = -2 * (1 / SQ(a) + 1 / SQ(b));
    R[2] = 4 + SQ(b / a) + SQ(a / b) - SQ(x0 / b) - SQ(y0 / b) - SQ(z0 / a);
    R[1] = 2 * (SQ(x0) + SQ(y0) + SQ(z0)) - 2 * (SQ(a) + SQ(b));
    R[0] = SQ(a * b) - SQ(x0 * b) - SQ(y0 * b) - SQ(z0 * a);

    double root[4];
    const int NI = quart(R, root);

    // Keep the point on the ellipsoid that is closest to the target.
    double PS = 1E30;
    double XJ = 0;
    double YJ = 0;
    double ZJ = 0;
    for (int J = 0; J < NI; ++J)
    {
        const auto alpha = root[J];
        const auto x_2 = x0 * SQ(a) / (SQ(a) - alpha); // (8)
        const auto y_2 = y0 * SQ(a) / (SQ(a) - alpha); // (9)
        const auto z_2 = z0 * SQ(b) / (SQ(b) - alpha); // (10)
        const auto XA = -x0 * alpha / (SQ(a) - alpha);
        const auto YA = -y0 * alpha / (SQ(a) - alpha);
        const auto ZA = -z0 * alpha / (SQ(b) - alpha);
        const auto d = std::sqrt(SQ(XA) + SQ(YA) + SQ(ZA));
        if (d > PS)
            continue;
        PS = d;
        XJ = x_2;
        YJ = y_2;
        ZJ = z_2;
    }

    const auto D = std::sqrt(SQ(XJ) + SQ(YJ));
    lat_rad = std::copysign(std::atan2(ZJ, D * (1 - ell.e2)), z0); // (14)

#ifdef USE_CUSTOM_HT
    const auto sin_lat = std::sin(lat_rad);
    const auto EX = ell.a / std::sqrt(std::abs(1 - ell.e2 * SQ(sin_lat)));
    if (std::abs(sin_lat) > 0.1)
        ht = z / sin_lat - EX * (1 - ell.e2);
    else if (std::abs(std::cos(lon_rad)) > 0.1)
        ht = x / (std::cos(lat_rad) * std::cos(lon_rad)) - EX;
    else
        ht = y / (std::cos(lat_rad) * std::sin(lon_rad)) - EX;
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 77;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Hedgley 1976",
    /*.algo_author                 =*/ "D. R. Hedgley, Jr.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "Fortran",
    /*.url                         =*/ "https://ntrs.nasa.gov/citations/19760012748",
    /*.citation                    =*/ R"(Hedgley, D. R., Jr. (1976). An exact transformation from geocentric to geodetic coordinates for nonzero altitudes (NASA Technical Report R-458). NASA Flight Research Center.)"
);

}
// }}}

namespace hedgley_1976_customht
// {{{
{
#define USE_CUSTOM_HT

template <std::floating_point T>
int quart(T R[5], T root[4]) noexcept
{
    int NI = 0;

    for (int J = 0; J < 5; ++J)
        R[J] /= R[4];
    const auto B = R[3];
    const auto C = R[2];
    const auto D = R[1];
    const auto E = R[0];

    const auto B1 = -C;
    const auto C1 = B * D - 4 * E;
    const auto D1 = -SQ(B) * E + 4 * C * E - SQ(D);

    const auto P = C1 - SQ(B1) / 3;
    const auto Q = D1 - B1 * C1 / 3 + 2 * CB(B1) / 27;

    const auto DELT = 18 * B1 * C1 * D1 - 4 * CB(B1) * D1 + SQ(B1 * C1);
    const auto DELV = -4 * CB(C1) - 27 * SQ(D1);
    const auto DEL = DELT + DELV;

    T Y;
    if (DEL < 0)
    {
        const auto RS = std::abs(CB(P / 3) + SQ(Q / 2));
        auto A = -Q / 2 + std::sqrt(RS);
        auto W = -Q / 2 - std::sqrt(RS);
        A = std::copysign(std::pow(std::abs(A), T{1} / 3), A);
        W = std::copysign(std::pow(std::abs(W), T{1} / 3), W);
        Y = A + W - B1 / 3;
    }
    else
    {
        const auto TN = std::sqrt(std::abs(-4 * P / 3));
        auto COS3A = T{-0.5} * Q * std::pow(-3 / P, T{1.5});
        if (std::abs(COS3A) > 1)
            COS3A = std::copysign(T{1}, COS3A);
        Y = TN * std::cos(std::acos(COS3A) / 3) - B1 / 3;
    }

    auto A2 = SQ(B) / 4 - C + Y;
    const auto B2 = B * Y / 2 - D;
    const auto C2 = SQ(Y) / 4 - E;

    T DX1, DX2, DEL1, DEL2;
    if (A2 == 0)
    {
        DEL1 = SQ(B / 2) - 4 * (Y / 2 - std::sqrt(C2));
        DEL2 = SQ(B / 2) - 4 * (Y / 2 + std::sqrt(C2));
        DX1 = B / 2;
        DX2 = B / 2;
    }
    else
    {
        A2 = std::abs(A2);
        const auto AM = std::sqrt(A2);
        const auto AN = B2 / (2 * AM);
        DX1 = B / 2 - AM;
        DX2 = B / 2 + AM;
        DEL1 = SQ(B / 2 - AM) - 4 * (Y / 2 - AN);
        DEL2 = SQ(B / 2 + AM) - 4 * (Y / 2 + AN);
    }

    if (DEL1 >= 0)
    {
        root[NI++] = -DX1 / 2 + std::sqrt(DEL1) / 2;
        root[NI++] = -DX1 / 2 - std::sqrt(DEL1) / 2;
    }
    if (DEL2 >= 0)
    {
        root[NI++] = -DX2 / 2 + std::sqrt(DEL2) / 2;
        root[NI++] = -DX2 / 2 - std::sqrt(DEL2) / 2;
    }
    return NI;
}

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Normalize in units of a.
    constexpr double a = 1;
    constexpr double b = ell.b / ell.a;
    const auto x0 = x / ell.a;
    const auto y0 = y / ell.a;
    const auto z0 = z / ell.a;

    // the coefficients of the quartic (7) in ascending order
    double R[5];
    R[4] = 1 / SQ(a * b);
    R[3] = -2 * (1 / SQ(a) + 1 / SQ(b));
    R[2] = 4 + SQ(b / a) + SQ(a / b) - SQ(x0 / b) - SQ(y0 / b) - SQ(z0 / a);
    R[1] = 2 * (SQ(x0) + SQ(y0) + SQ(z0)) - 2 * (SQ(a) + SQ(b));
    R[0] = SQ(a * b) - SQ(x0 * b) - SQ(y0 * b) - SQ(z0 * a);

    double root[4];
    const int NI = quart(R, root);

    // Keep the point on the ellipsoid that is closest to the target.
    double PS = 1E30;
    double XJ = 0;
    double YJ = 0;
    double ZJ = 0;
    for (int J = 0; J < NI; ++J)
    {
        const auto alpha = root[J];
        const auto x_2 = x0 * SQ(a) / (SQ(a) - alpha); // (8)
        const auto y_2 = y0 * SQ(a) / (SQ(a) - alpha); // (9)
        const auto z_2 = z0 * SQ(b) / (SQ(b) - alpha); // (10)
        const auto XA = -x0 * alpha / (SQ(a) - alpha);
        const auto YA = -y0 * alpha / (SQ(a) - alpha);
        const auto ZA = -z0 * alpha / (SQ(b) - alpha);
        const auto d = std::sqrt(SQ(XA) + SQ(YA) + SQ(ZA));
        if (d > PS)
            continue;
        PS = d;
        XJ = x_2;
        YJ = y_2;
        ZJ = z_2;
    }

    const auto D = std::sqrt(SQ(XJ) + SQ(YJ));
    lat_rad = std::copysign(std::atan2(ZJ, D * (1 - ell.e2)), z0); // (14)

#ifdef USE_CUSTOM_HT
    const auto sin_lat = std::sin(lat_rad);
    const auto EX = ell.a / std::sqrt(std::abs(1 - ell.e2 * SQ(sin_lat)));
    if (std::abs(sin_lat) > 0.1)
        ht = z / sin_lat - EX * (1 - ell.e2);
    else if (std::abs(std::cos(lon_rad)) > 0.1)
        ht = x / (std::cos(lat_rad) * std::cos(lon_rad)) - EX;
    else
        ht = y / (std::cos(lat_rad) * std::sin(lon_rad)) - EX;
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 77;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Hedgley 1976 (c.h.)",
    /*.algo_author                 =*/ "D. R. Hedgley, Jr.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "Fortran",
    /*.url                         =*/ "https://ntrs.nasa.gov/citations/19760012748",
    /*.citation                    =*/ R"(Hedgley, D. R., Jr. (1976). An exact transformation from geocentric to geodetic coordinates for nonzero altitudes (NASA Technical Report R-458). NASA Flight Research Center.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace heikkinen_1982
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto F = 54 * ell.b2 * z2;
    //const auto G = w2 + (1 - ell.e2) * z2 - ell.a2 * ell.e2 * ell.e2;
    // (a2-b2)*e2 == a2*e4
    const auto G = w2 + (1 - ell.e2) * z2 - ell.a2 * e4;
    const auto C = e4 * F * w2 / CB(G);
    const auto S = std::cbrt(1 + C + std::sqrt(C * (C + 2)));
    const auto tmp1 = S + 1 / S + 1;
    const auto P = F / (3 * tmp1 * tmp1 * G * G);
    const auto Q = std::sqrt(1 + 2 * e4 * P);

    const auto r0_1 = -P * ell.e2 * w / (1 + Q);
    const auto r0_2 = 0.5 * ell.a2 * (1 + 1 / Q);
    const auto r0_3 = (P * (1 - ell.e2) * z2) / (Q * (1 + Q));
    const auto r0_4 = P * w2 / 2;

    // std::abs needed for large heights
    const auto r0 = r0_1 + std::sqrt(std::abs(r0_2 - r0_3 - r0_4));
    const auto V = fast_hypot(w - ell.e2 * r0, (1 - ell.f) * z);
    //const auto z0 = b2 * z / (a * V);
    // b2/a == a*(1-e2)
    //const auto z0 = a * (1-e2) * (z / V);

    //A = z + ell.ep2 * z0;
    //A = z + ell.ep2 * ell.a * (1 - ell.e2) * (z / V);
    // ep2 == e2/(1-e2)
    auto sin_lat = z * (1 + ell.a * ell.e2 / V);
    // SDW: this is more accurate
    //auto sin_lat = z + ell.a * ell.e2 * z / V;
    auto cos_lat = w;

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    const auto U = fast_hypot(w - ell.e2 * r0, z);
    //ht = U * (1 - ell.b2 / (ell.a * V));
    // b2/a == (1-e2)*a
    // SDW: this is more accurate
    ht = U * (1 - (1 - ell.e2) * ell.a / V);
    // SDW: accuracy is comparable to above, but no obvious benefit
    //ht = U - U * (1 - ell.e2) * (ell.a / V);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Heikkinen 1982",
    /*.algo_author                 =*/ "M. Heikkinen",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "None",
    /*.citation                    =*/ R"(Heikkinen, M. "Closed formulas for the calculation of spatial geodetic coordinates from rectangular coordinates." Journal of Surveying 107.1982 (1982): 207-211.)"
);

}
// }}}

namespace heikkinen_1982_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto F = 54 * ell.b2 * z2;
    //const auto G = w2 + (1 - ell.e2) * z2 - ell.a2 * ell.e2 * ell.e2;
    // (a2-b2)*e2 == a2*e4
    const auto G = w2 + (1 - ell.e2) * z2 - ell.a2 * e4;
    const auto C = e4 * F * w2 / CB(G);
    const auto S = std::cbrt(1 + C + std::sqrt(C * (C + 2)));
    const auto tmp1 = S + 1 / S + 1;
    const auto P = F / (3 * tmp1 * tmp1 * G * G);
    const auto Q = std::sqrt(1 + 2 * e4 * P);

    const auto r0_1 = -P * ell.e2 * w / (1 + Q);
    const auto r0_2 = 0.5 * ell.a2 * (1 + 1 / Q);
    const auto r0_3 = (P * (1 - ell.e2) * z2) / (Q * (1 + Q));
    const auto r0_4 = P * w2 / 2;

    // std::abs needed for large heights
    const auto r0 = r0_1 + std::sqrt(std::abs(r0_2 - r0_3 - r0_4));
    const auto V = fast_hypot(w - ell.e2 * r0, (1 - ell.f) * z);
    //const auto z0 = b2 * z / (a * V);
    // b2/a == a*(1-e2)
    //const auto z0 = a * (1-e2) * (z / V);

    //A = z + ell.ep2 * z0;
    //A = z + ell.ep2 * ell.a * (1 - ell.e2) * (z / V);
    // ep2 == e2/(1-e2)
    auto sin_lat = z * (1 + ell.a * ell.e2 / V);
    // SDW: this is more accurate
    //auto sin_lat = z + ell.a * ell.e2 * z / V;
    auto cos_lat = w;

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    const auto U = fast_hypot(w - ell.e2 * r0, z);
    //ht = U * (1 - ell.b2 / (ell.a * V));
    // b2/a == (1-e2)*a
    // SDW: this is more accurate
    ht = U * (1 - (1 - ell.e2) * ell.a / V);
    // SDW: accuracy is comparable to above, but no obvious benefit
    //ht = U - U * (1 - ell.e2) * (ell.a / V);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Heikkinen 1982 (c.h.)",
    /*.algo_author                 =*/ "M. Heikkinen",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "None",
    /*.citation                    =*/ R"(Heikkinen, M. "Closed formulas for the calculation of spatial geodetic coordinates from rectangular coordinates." Journal of Surveying 107.1982 (1982): 207-211.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace householder_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= householder_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_householder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Householder (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HouseholdersMethod.html",
    /*.citation                    =*/ R"(Householder's Method: Δφ = (f / f′) * (1 + 0.5 * f * f″ / (f′ * f′)))"
);

}
// }}}

namespace householder_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= householder_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_householder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Householder (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HouseholdersMethod.html",
    /*.citation                    =*/ R"(Householder's Method: Δφ = (f / f′) * (1 + 0.5 * f * f″ / (f′ * f′)))"
);

}
// }}}

namespace householder_quick_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = householder_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_householder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Householder quick (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HouseholdersMethod.html",
    /*.citation                    =*/ R"(Householder's Method: Δφ = (f / f′) * (1 + 0.5 * f * f″ / (f′ * f′)))"
);

}
// }}}

namespace householder_quick_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = householder_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_householder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Householder quick (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/HouseholdersMethod.html",
    /*.citation                    =*/ R"(Householder's Method: Δφ = (f / f′) * (1 + 0.5 * f * f″ / (f′ * f′)))"
);

}
// }}}

namespace jat_geodetic
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

#if 0
    // SDW: This threshold is too large to be accurate.
    constexpr double MACHEPS = 1.1920929E-7;
    constexpr auto eps = 1000.0 * MACHEPS; // Convergence criterion
    constexpr auto eps_a = eps * ell.a;
#else
    constexpr double eps_a = 1E-4;
#endif

    ht = -ell.a;

    double sin_lat = 0;
    double ZdZ = 0;
    double Nh = 0;
    double Rn = 0;
    auto dZ = ell.e2 * z;
    double dZ_new = 0;

    while (std::abs(dZ - dZ_new) > eps_a)
    {
        ZdZ = z + dZ;
        Nh = fast_hypot(w, ZdZ);
        sin_lat = ZdZ / Nh;
        Rn = ell.get_Rn(sin_lat);
        dZ = dZ_new;
        dZ_new = Rn * ell.e2 * sin_lat;
    }

    lat_rad = std::atan2(ZdZ, w);

    // SDW: This is not accurate.
    //ht = Nh - Rn;

    ht = ell.get_ht(w, z, lat_rad);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "JAT Geodetic",
    /*.algo_author                 =*/ "O. Montenbruck, E. Gill",
    /*.code_copyright              =*/ "NASA",
    /*.license                     =*/ "NASA Open Source Agreement",
    /*.orig_impl_lang              =*/ "Java",
    /*.url                         =*/ "https://sourceforge.net/p/jat/code/HEAD/tree/trunk/src/jat/coreNOSA/timeRef/Geodetic.java",
    /*.citation                    =*/ R"(Java Astrodynamics Toolkit (JAT))"
);

}
// }}}

namespace jones_2002_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The MATLAB handles z = 0 and rho = 0 in branches of its own, which give the same
    // results as the prologue.

    constexpr auto rhostar = ell.a * ell.f * (2 - ell.f); // the rightmost point of the evolute

    // The regions hold only in the northern hemisphere, so the MATLAB solves for |z| and
    // restores the sign of the latitude at the end.
    const auto z_abs = std::abs(z);

    double t = 0; // reduced latitude

    if (w2 + z2 / SQ(1 - ell.f) >= ell.a2)
    {
        // region 1: the point lies on or outside the ellipse
        t = std::atan(z_abs / (w * (1 - ell.f)));
    }
    else if (w <= rhostar + z_abs / (1 - ell.f))
    {
        // region 2: the point lies inside the ellipse with high latitude, on or above the line
        // through the evolute's vertex on the W axis
        t = std::atan((z_abs * (1 - ell.f) + rhostar) / w);
    }
    else // w > rhostar + z_abs / (1 - ell.f)
    {
        // region 3: the point lies inside the ellipse with low latitude, below the line
        // through the evolute's vertex on the W axis
        t = std::atan(z_abs * (1 - ell.f) / (w - rhostar));
    }

    // SDW: The MATLAB iterates until successive values of t differ by at most eps.
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton's method on F(t) = f(t) - t
        const auto A = ((1 - ell.f) * z_abs + rhostar * std::sin(t)) / w;
        const auto f = std::atan(A);
        const auto fprime = rhostar * std::cos(t) / (w * (1 + A * A));
        t = t - (f - t) / (fprime - 1);
    }

    lat_rad = std::atan(std::tan(t) / (1 - ell.f));

#ifdef USE_CUSTOM_HT
    const auto sin_lat = std::sin(lat_rad);
    ht = w * std::cos(lat_rad) + z_abs * sin_lat -
         ell.a * std::sqrt(1 - ell.f * (2 - ell.f) * SQ(sin_lat));
#endif

    if (z < 0)
        lat_rad = -lat_rad;

#if !defined(USE_CUSTOM_HT)
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "Jones 2002 (x1)",
    /*.algo_author                 =*/ "G. C. Jones",
    /*.code_copyright              =*/ "G. C. Jones",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "MATLAB",
    /*.url                         =*/ "https://www.researchgate.net/publication/225462506_New_solutions_for_the_geodetic_coordinate_transformation",
    /*.citation                    =*/ R"(C. Jones, G. (2002). New solutions for the geodetic coordinate transformation. Journal of Geodesy. 76. 437-446. 10.1007/s00190-002-0267-4.)"
);

}
// }}}

namespace jones_2002_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The MATLAB handles z = 0 and rho = 0 in branches of its own, which give the same
    // results as the prologue.

    constexpr auto rhostar = ell.a * ell.f * (2 - ell.f); // the rightmost point of the evolute

    // The regions hold only in the northern hemisphere, so the MATLAB solves for |z| and
    // restores the sign of the latitude at the end.
    const auto z_abs = std::abs(z);

    double t = 0; // reduced latitude

    if (w2 + z2 / SQ(1 - ell.f) >= ell.a2)
    {
        // region 1: the point lies on or outside the ellipse
        t = std::atan(z_abs / (w * (1 - ell.f)));
    }
    else if (w <= rhostar + z_abs / (1 - ell.f))
    {
        // region 2: the point lies inside the ellipse with high latitude, on or above the line
        // through the evolute's vertex on the W axis
        t = std::atan((z_abs * (1 - ell.f) + rhostar) / w);
    }
    else // w > rhostar + z_abs / (1 - ell.f)
    {
        // region 3: the point lies inside the ellipse with low latitude, below the line
        // through the evolute's vertex on the W axis
        t = std::atan(z_abs * (1 - ell.f) / (w - rhostar));
    }

    // SDW: The MATLAB iterates until successive values of t differ by at most eps.
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton's method on F(t) = f(t) - t
        const auto A = ((1 - ell.f) * z_abs + rhostar * std::sin(t)) / w;
        const auto f = std::atan(A);
        const auto fprime = rhostar * std::cos(t) / (w * (1 + A * A));
        t = t - (f - t) / (fprime - 1);
    }

    lat_rad = std::atan(std::tan(t) / (1 - ell.f));

#ifdef USE_CUSTOM_HT
    const auto sin_lat = std::sin(lat_rad);
    ht = w * std::cos(lat_rad) + z_abs * sin_lat -
         ell.a * std::sqrt(1 - ell.f * (2 - ell.f) * SQ(sin_lat));
#endif

    if (z < 0)
        lat_rad = -lat_rad;

#if !defined(USE_CUSTOM_HT)
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Jones 2002 (x2)",
    /*.algo_author                 =*/ "G. C. Jones",
    /*.code_copyright              =*/ "G. C. Jones",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "MATLAB",
    /*.url                         =*/ "https://www.researchgate.net/publication/225462506_New_solutions_for_the_geodetic_coordinate_transformation",
    /*.citation                    =*/ R"(C. Jones, G. (2002). New solutions for the geodetic coordinate transformation. Journal of Geodesy. 76. 437-446. 10.1007/s00190-002-0267-4.)"
);

}
// }}}

namespace jones_2002_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The MATLAB handles z = 0 and rho = 0 in branches of its own, which give the same
    // results as the prologue.

    constexpr auto rhostar = ell.a * ell.f * (2 - ell.f); // the rightmost point of the evolute

    // The regions hold only in the northern hemisphere, so the MATLAB solves for |z| and
    // restores the sign of the latitude at the end.
    const auto z_abs = std::abs(z);

    double t = 0; // reduced latitude

    if (w2 + z2 / SQ(1 - ell.f) >= ell.a2)
    {
        // region 1: the point lies on or outside the ellipse
        t = std::atan(z_abs / (w * (1 - ell.f)));
    }
    else if (w <= rhostar + z_abs / (1 - ell.f))
    {
        // region 2: the point lies inside the ellipse with high latitude, on or above the line
        // through the evolute's vertex on the W axis
        t = std::atan((z_abs * (1 - ell.f) + rhostar) / w);
    }
    else // w > rhostar + z_abs / (1 - ell.f)
    {
        // region 3: the point lies inside the ellipse with low latitude, below the line
        // through the evolute's vertex on the W axis
        t = std::atan(z_abs * (1 - ell.f) / (w - rhostar));
    }

    // SDW: The MATLAB iterates until successive values of t differ by at most eps.
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton's method on F(t) = f(t) - t
        const auto A = ((1 - ell.f) * z_abs + rhostar * std::sin(t)) / w;
        const auto f = std::atan(A);
        const auto fprime = rhostar * std::cos(t) / (w * (1 + A * A));
        t = t - (f - t) / (fprime - 1);
    }

    lat_rad = std::atan(std::tan(t) / (1 - ell.f));

#ifdef USE_CUSTOM_HT
    const auto sin_lat = std::sin(lat_rad);
    ht = w * std::cos(lat_rad) + z_abs * sin_lat -
         ell.a * std::sqrt(1 - ell.f * (2 - ell.f) * SQ(sin_lat));
#endif

    if (z < 0)
        lat_rad = -lat_rad;

#if !defined(USE_CUSTOM_HT)
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "Jones 2002 (c.h.) (x1)",
    /*.algo_author                 =*/ "G. C. Jones",
    /*.code_copyright              =*/ "G. C. Jones",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "MATLAB",
    /*.url                         =*/ "https://www.researchgate.net/publication/225462506_New_solutions_for_the_geodetic_coordinate_transformation",
    /*.citation                    =*/ R"(C. Jones, G. (2002). New solutions for the geodetic coordinate transformation. Journal of Geodesy. 76. 437-446. 10.1007/s00190-002-0267-4.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace jones_2002_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The MATLAB handles z = 0 and rho = 0 in branches of its own, which give the same
    // results as the prologue.

    constexpr auto rhostar = ell.a * ell.f * (2 - ell.f); // the rightmost point of the evolute

    // The regions hold only in the northern hemisphere, so the MATLAB solves for |z| and
    // restores the sign of the latitude at the end.
    const auto z_abs = std::abs(z);

    double t = 0; // reduced latitude

    if (w2 + z2 / SQ(1 - ell.f) >= ell.a2)
    {
        // region 1: the point lies on or outside the ellipse
        t = std::atan(z_abs / (w * (1 - ell.f)));
    }
    else if (w <= rhostar + z_abs / (1 - ell.f))
    {
        // region 2: the point lies inside the ellipse with high latitude, on or above the line
        // through the evolute's vertex on the W axis
        t = std::atan((z_abs * (1 - ell.f) + rhostar) / w);
    }
    else // w > rhostar + z_abs / (1 - ell.f)
    {
        // region 3: the point lies inside the ellipse with low latitude, below the line
        // through the evolute's vertex on the W axis
        t = std::atan(z_abs * (1 - ell.f) / (w - rhostar));
    }

    // SDW: The MATLAB iterates until successive values of t differ by at most eps.
    for (int i = 1; i <= max_iterations; ++i)
    {
        // Newton's method on F(t) = f(t) - t
        const auto A = ((1 - ell.f) * z_abs + rhostar * std::sin(t)) / w;
        const auto f = std::atan(A);
        const auto fprime = rhostar * std::cos(t) / (w * (1 + A * A));
        t = t - (f - t) / (fprime - 1);
    }

    lat_rad = std::atan(std::tan(t) / (1 - ell.f));

#ifdef USE_CUSTOM_HT
    const auto sin_lat = std::sin(lat_rad);
    ht = w * std::cos(lat_rad) + z_abs * sin_lat -
         ell.a * std::sqrt(1 - ell.f * (2 - ell.f) * SQ(sin_lat));
#endif

    if (z < 0)
        lat_rad = -lat_rad;

#if !defined(USE_CUSTOM_HT)
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Jones 2002 (c.h.) (x2)",
    /*.algo_author                 =*/ "G. C. Jones",
    /*.code_copyright              =*/ "G. C. Jones",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "MATLAB",
    /*.url                         =*/ "https://www.researchgate.net/publication/225462506_New_solutions_for_the_geodetic_coordinate_transformation",
    /*.citation                    =*/ R"(C. Jones, G. (2002). New solutions for the geodetic coordinate transformation. Journal of Geodesy. 76. 437-446. 10.1007/s00190-002-0267-4.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace ligas_2011_I_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    double J[2][2];
    double J_inv[2][2];
    double f_X[2];
    double X_delta[2];

    auto we = w * ell.a / r;
    auto ze = z * ell.b / r;

    for (int i = 1; i <= max_iterations; ++i)
    {
        f_X[0] = ligas_f1(w, we, z, ze);
        f_X[1] = ligas_f2(we, ze);
        ligas_Jacobian(w, we, z, ze, J);
        inv(J, J_inv);
        mul(J_inv, f_X, X_delta);
        we -= X_delta[0];
        ze -= X_delta[1];
    }

    auto sin_lat = ze;
    auto cos_lat = we * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    // SDW: This is not accurate
    ht = fast_hypot(w - we, z - ze);

    if (w + std::abs(z) < we + std::abs(ze))
        ht = -ht;
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_ligas_util;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Ligas 2011 I (x1)",
    /*.algo_author                 =*/ "M. Ligas, P. Banasik",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/258491472_Conversion_between_Cartesian_and_geodetic_coordinates_on_a_rotational_ellipsoid_by_solving_a_system_of_nonlinear_equations",
    /*.citation                    =*/ R"(Ligas, Marcin & Banasik, Piotr. (2011). Conversion between Cartesian and geodetic coordinates on a rotational ellipsoid by solving a system of nonlinear equations. Geodesy and Cartography. 60. 145-159. 10.2478/v10277-012-0013-x.)"
);

}
// }}}

namespace ligas_2011_I_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    double J[2][2];
    double J_inv[2][2];
    double f_X[2];
    double X_delta[2];

    auto we = w * ell.a / r;
    auto ze = z * ell.b / r;

    for (int i = 1; i <= max_iterations; ++i)
    {
        f_X[0] = ligas_f1(w, we, z, ze);
        f_X[1] = ligas_f2(we, ze);
        ligas_Jacobian(w, we, z, ze, J);
        inv(J, J_inv);
        mul(J_inv, f_X, X_delta);
        we -= X_delta[0];
        ze -= X_delta[1];
    }

    auto sin_lat = ze;
    auto cos_lat = we * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    // SDW: This is not accurate
    ht = fast_hypot(w - we, z - ze);

    if (w + std::abs(z) < we + std::abs(ze))
        ht = -ht;
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_ligas_util;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -8,
    /*.display_name                =*/ "Ligas 2011 I (x2)",
    /*.algo_author                 =*/ "M. Ligas, P. Banasik",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/258491472_Conversion_between_Cartesian_and_geodetic_coordinates_on_a_rotational_ellipsoid_by_solving_a_system_of_nonlinear_equations",
    /*.citation                    =*/ R"(Ligas, Marcin & Banasik, Piotr. (2011). Conversion between Cartesian and geodetic coordinates on a rotational ellipsoid by solving a system of nonlinear equations. Geodesy and Cartography. 60. 145-159. 10.2478/v10277-012-0013-x.)"
);

}
// }}}

namespace lin_wang_1995_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

#if 0
    const auto tmp_a = ell.a2 * z2 + ell.b2 * w2;
    const auto tmp_b = 2 * (ell.a2 * ell.a2 * z2 + ell.b2 * ell.b2 * w2);

    auto m = (ell.a * ell.b * CB(std::sqrt(tmp_a)) - ell.a2 * ell.b2 * tmp_a) / tmp_b;
#else
    const auto tmp = z2 / ell.b2 + w2 / ell.a2;

    auto m = 0.5 * ell.a2 * ell.b2 * tmp * (std::sqrt(tmp) - 1) /
             (z2 / (1 - ell.e2) + w2 * (1 - ell.e2));
#endif

    for (int i = 1; i <= max_iterations; ++i)
    {
        m -= lin_wang_1995_delta_m(w2, z2, m);
    }

    const auto we = std::abs(w / (1 + 2 * m / ell.a2));
    const auto ze =         (z / (1 + 2 * m / ell.b2));

    auto sin_lat = ze;
    auto cos_lat = we * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = fast_hypot(w - we, z - ze);

    if (w + std::abs(z) < we + std::abs(ze))
        ht = -ht;
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_lin_wang_1995_delta_m;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -7,
    /*.display_name                =*/ "Lin-Wang 1995 (x1)",
    /*.algo_author                 =*/ "Kuo-Chi Lin, Jie Wang",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/BF00806742",
    /*.citation                    =*/ R"(Lin, KC. & Wang, J. Bulletin Géodésique (1995) 69: 300. https://doi.org/10.1007/BF00806742)"
);

}
// }}}

namespace lin_wang_1995_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

#if 0
    const auto tmp_a = ell.a2 * z2 + ell.b2 * w2;
    const auto tmp_b = 2 * (ell.a2 * ell.a2 * z2 + ell.b2 * ell.b2 * w2);

    auto m = (ell.a * ell.b * CB(std::sqrt(tmp_a)) - ell.a2 * ell.b2 * tmp_a) / tmp_b;
#else
    const auto tmp = z2 / ell.b2 + w2 / ell.a2;

    auto m = 0.5 * ell.a2 * ell.b2 * tmp * (std::sqrt(tmp) - 1) /
             (z2 / (1 - ell.e2) + w2 * (1 - ell.e2));
#endif

    for (int i = 1; i <= max_iterations; ++i)
    {
        m -= lin_wang_1995_delta_m(w2, z2, m);
    }

    const auto we = std::abs(w / (1 + 2 * m / ell.a2));
    const auto ze =         (z / (1 + 2 * m / ell.b2));

    auto sin_lat = ze;
    auto cos_lat = we * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = fast_hypot(w - we, z - ze);

    if (w + std::abs(z) < we + std::abs(ze))
        ht = -ht;
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_lin_wang_1995_delta_m;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Lin-Wang 1995 (x2)",
    /*.algo_author                 =*/ "Kuo-Chi Lin, Jie Wang",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/BF00806742",
    /*.citation                    =*/ R"(Lin, KC. & Wang, J. Bulletin Géodésique (1995) 69: 300. https://doi.org/10.1007/BF00806742)"
);

}
// }}}

namespace lin_wang_1995_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

#if 0
    const auto tmp_a = ell.a2 * z2 + ell.b2 * w2;
    const auto tmp_b = 2 * (ell.a2 * ell.a2 * z2 + ell.b2 * ell.b2 * w2);

    auto m = (ell.a * ell.b * CB(std::sqrt(tmp_a)) - ell.a2 * ell.b2 * tmp_a) / tmp_b;
#else
    const auto tmp = z2 / ell.b2 + w2 / ell.a2;

    auto m = 0.5 * ell.a2 * ell.b2 * tmp * (std::sqrt(tmp) - 1) /
             (z2 / (1 - ell.e2) + w2 * (1 - ell.e2));
#endif

    for (int i = 1; i <= max_iterations; ++i)
    {
        m -= lin_wang_1995_delta_m(w2, z2, m);
    }

    const auto we = std::abs(w / (1 + 2 * m / ell.a2));
    const auto ze =         (z / (1 + 2 * m / ell.b2));

    auto sin_lat = ze;
    auto cos_lat = we * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = fast_hypot(w - we, z - ze);

    if (w + std::abs(z) < we + std::abs(ze))
        ht = -ht;
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_lin_wang_1995_delta_m;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -4,
    /*.display_name                =*/ "Lin-Wang 1995 (c.h.) (x1)",
    /*.algo_author                 =*/ "Kuo-Chi Lin, Jie Wang",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/BF00806742",
    /*.citation                    =*/ R"(Lin, KC. & Wang, J. Bulletin Géodésique (1995) 69: 300. https://doi.org/10.1007/BF00806742)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace lin_wang_1995_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

#if 0
    const auto tmp_a = ell.a2 * z2 + ell.b2 * w2;
    const auto tmp_b = 2 * (ell.a2 * ell.a2 * z2 + ell.b2 * ell.b2 * w2);

    auto m = (ell.a * ell.b * CB(std::sqrt(tmp_a)) - ell.a2 * ell.b2 * tmp_a) / tmp_b;
#else
    const auto tmp = z2 / ell.b2 + w2 / ell.a2;

    auto m = 0.5 * ell.a2 * ell.b2 * tmp * (std::sqrt(tmp) - 1) /
             (z2 / (1 - ell.e2) + w2 * (1 - ell.e2));
#endif

    for (int i = 1; i <= max_iterations; ++i)
    {
        m -= lin_wang_1995_delta_m(w2, z2, m);
    }

    const auto we = std::abs(w / (1 + 2 * m / ell.a2));
    const auto ze =         (z / (1 + 2 * m / ell.b2));

    auto sin_lat = ze;
    auto cos_lat = we * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = fast_hypot(w - we, z - ze);

    if (w + std::abs(z) < we + std::abs(ze))
        ht = -ht;
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_lin_wang_1995_delta_m;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Lin-Wang 1995 (c.h.) (x2)",
    /*.algo_author                 =*/ "Kuo-Chi Lin, Jie Wang",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/BF00806742",
    /*.citation                    =*/ R"(Lin, KC. & Wang, J. Bulletin Géodésique (1995) 69: 300. https://doi.org/10.1007/BF00806742)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace long_1974
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2) / ell.a; // geocentric distance, units of a
    const auto r2 = r * r;
    const auto lat_c = std::atan2(z, w); // geocentric latitude

    lat_rad = lat_c + ell.f * std::sin(2 * lat_c) / r + ell.f * ell.f *
              ((1 / r2 - 1 / (4 * r)) * std::sin(4 * lat_c)); // equation (36)

#ifdef USE_CUSTOM_HT
    ht = ell.a * ((r - 1) + ell.f * (1 - std::cos(2 * lat_c)) / 2 + ell.f * ell.f *
         (1 / (4 * r) - 1 / 16.0) * (1 - std::cos(4 * lat_c))); // equation (46)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Long 1974",
    /*.algo_author                 =*/ "S. Long",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://ntrs.nasa.gov/citations/19740021140",
    /*.citation                    =*/ R"(Derivation of Transformation Formulas Between Geocentric and Geodetic Coordinates for Nonzero Altitudes
By Sheila Ann T. Long
Langley Research Center
NASA Technical Note TN D-7522)"
);

}
// }}}

namespace long_1974_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2) / ell.a; // geocentric distance, units of a
    const auto r2 = r * r;
    const auto lat_c = std::atan2(z, w); // geocentric latitude

    lat_rad = lat_c + ell.f * std::sin(2 * lat_c) / r + ell.f * ell.f *
              ((1 / r2 - 1 / (4 * r)) * std::sin(4 * lat_c)); // equation (36)

#ifdef USE_CUSTOM_HT
    ht = ell.a * ((r - 1) + ell.f * (1 - std::cos(2 * lat_c)) / 2 + ell.f * ell.f *
         (1 / (4 * r) - 1 / 16.0) * (1 - std::cos(4 * lat_c))); // equation (46)
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Long 1974 (c.h.)",
    /*.algo_author                 =*/ "S. Long",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://ntrs.nasa.gov/citations/19740021140",
    /*.citation                    =*/ R"(Derivation of Transformation Formulas Between Geocentric and Geodetic Coordinates for Nonzero Altitudes
By Sheila Ann T. Long
Langley Research Center
NASA Technical Note TN D-7522)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace naive_I_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    ht = 0;
    double Rn = 1;

    auto sin_lat = z * (Rn + ht);
    auto cos_lat = w * (Rn * (1 - ell.e2) + ht);

    for (int i = 1; i <= max_iterations; ++i)
    {
        normalize(cos_lat, sin_lat);
        Rn = ell.get_Rn(sin_lat);
        // SDW: this is the only call to the ell.get_ht with extra Rn arg
        ht = ell.get_ht(w, z, sin_lat, cos_lat, Rn);

        sin_lat = z * (Rn + ht);
        cos_lat = w * (Rn * (1 - ell.e2) + ht);
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 0,
    /*.display_name                =*/ "Naive I (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "http://clynchg3c.com/Technote/geodesy/coordcvt.pdf",
    /*.citation                    =*/ R"(Naive iteration: must guess initial lat and ht)"
);

}
// }}}

namespace naive_I_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    ht = 0;
    double Rn = 1;

    auto sin_lat = z * (Rn + ht);
    auto cos_lat = w * (Rn * (1 - ell.e2) + ht);

    for (int i = 1; i <= max_iterations; ++i)
    {
        normalize(cos_lat, sin_lat);
        Rn = ell.get_Rn(sin_lat);
        // SDW: this is the only call to the ell.get_ht with extra Rn arg
        ht = ell.get_ht(w, z, sin_lat, cos_lat, Rn);

        sin_lat = z * (Rn + ht);
        cos_lat = w * (Rn * (1 - ell.e2) + ht);
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "Naive I (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "http://clynchg3c.com/Technote/geodesy/coordcvt.pdf",
    /*.citation                    =*/ R"(Naive iteration: must guess initial lat and ht)"
);

}
// }}}

namespace naive_II_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);

    for (int i = 1; i <= max_iterations; ++i)
    {
        normalize(cos_lat, sin_lat);
        const auto Rn = ell.get_Rn(sin_lat);
        sin_lat = z + Rn * sin_lat * ell.e2 / 2;
        cos_lat = w - Rn * cos_lat * ell.e2 / 2;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 0,
    /*.display_name                =*/ "Naive II (x1)",
    /*.algo_author                 =*/ "R. Hirvonen, H. Moritz",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://web.archive.org/web/20180602235803/http://www.dtic.mil/docs/citations/AD0420541",
    /*.citation                    =*/ R"(Naive iteration: must guess initial lat
Hirvonen, R., and H. Moritz
Practical Computations of Gravity at High Altitudes
Report No. 27
Institute of Geodesy, Photogrammetry and Cartography
The Ohio State University
Columbus, 1963)"
);

}
// }}}

namespace naive_II_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);

    for (int i = 1; i <= max_iterations; ++i)
    {
        normalize(cos_lat, sin_lat);
        const auto Rn = ell.get_Rn(sin_lat);
        sin_lat = z + Rn * sin_lat * ell.e2 / 2;
        cos_lat = w - Rn * cos_lat * ell.e2 / 2;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "Naive II (x2)",
    /*.algo_author                 =*/ "R. Hirvonen, H. Moritz",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://web.archive.org/web/20180602235803/http://www.dtic.mil/docs/citations/AD0420541",
    /*.citation                    =*/ R"(Naive iteration: must guess initial lat
Hirvonen, R., and H. Moritz
Practical Computations of Gravity at High Altitudes
Report No. 27
Institute of Geodesy, Photogrammetry and Cartography
The Ohio State University
Columbus, 1963)"
);

}
// }}}

namespace newton_raphson_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= newton_raphson_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_newton_raphson_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Newton-Raphson (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/NewtonsMethod.html",
    /*.citation                    =*/ R"(Newton-Raphson Method: Δφ = f / f′)"
);

}
// }}}

namespace newton_raphson_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= newton_raphson_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_newton_raphson_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Newton-Raphson (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/NewtonsMethod.html",
    /*.citation                    =*/ R"(Newton-Raphson Method: Δφ = f / f′)"
);

}
// }}}

namespace newton_raphson_quick_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = newton_raphson_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_newton_raphson_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Newton-Raphson quick (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/NewtonsMethod.html",
    /*.citation                    =*/ R"(Newton-Raphson Method: Δφ = f / f′)"
);

}
// }}}

namespace newton_raphson_quick_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = newton_raphson_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_newton_raphson_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Newton-Raphson quick (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/NewtonsMethod.html",
    /*.citation                    =*/ R"(Newton-Raphson Method: Δφ = f / f′)"
);

}
// }}}

namespace olson_1996
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto a1 = ell.a * ell.e2;
    constexpr auto a2 = a1 * a1;
    constexpr auto a3 = a1 * ell.e2 / 2;
    constexpr auto a4 = 2.5 * a2;
    constexpr auto a5 = a1 + a3;
    //constexpr auto a6 = (1 - ell.e2);

    const auto r2 = w2 + z2;
    const auto r = std::sqrt(r2);

    const auto s2 = z2 / r2;
    const auto c2 = w2 / r2;
    auto u = a2 / r;
    auto v = a3 - a4 / r;

    double s{};
    double c{};
    double ss{};

    // cos(45 deg)^2 == 0.5
    if (c2 > 0.5) // Equatorial
    {
        s = (z / r) * (1 + c2 * (a1 + u + s2 * v) / r);
        lat_rad = std::asin(s);
        ss = s * s;
        c = std::sqrt(1 - ss);
    }
    else // Polar
    {
        c = (w / r) * (1 - s2 * (a5 - u - c2 * v) / r);
        lat_rad = std::acos(c);
        ss = 1 - c * c;
        s = std::sqrt(ss);

        if (z < 0)
        {
            lat_rad = -lat_rad;
            s = -s;
        }
    }

    const auto d2 = 1 - ell.e2 * ss;
    const auto Rn = ell.a / std::sqrt(d2);
    const auto Rm = (1 - ell.e2) * Rn / d2;
    const auto rf = (1 - ell.e2) * Rn;
    u = w - Rn * c;
    v = z - rf * s;
    const auto f = c * u + s * v;
    const auto m = c * v - s * u;
    const auto p = m / (Rm + f);

    lat_rad += p;

#ifdef USE_CUSTOM_HT
    ht = f + m * p / 2;
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Olson 1996",
    /*.algo_author                 =*/ "D.K. Olson",
    /*.code_copyright              =*/ "\"U.S. Government work, U.S. copyright does not apply.\"",
    /*.license                     =*/ "Public Domain",
    /*.orig_impl_lang              =*/ "C",
    /*.url                         =*/ "https://www.researchgate.net/publication/3002552_Converting_Earth-Centered_Earth-Fixed_Coordinates_to_Geodetic_Coordinates",
    /*.citation                    =*/ R"(Olson, D. K. (1996). Converting Earth-Centered, Earth-Fixed Coordinates to Geodetic Coordinates. IEEE Transactions on Aerospace and Electronic Systems, 32(1), 473–476. https://doi.org/10.1109/7.481290
Converted to C++ and modified by Steven Ward.  No rights reserved.)"
);

}
// }}}

namespace olson_1996_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto a1 = ell.a * ell.e2;
    constexpr auto a2 = a1 * a1;
    constexpr auto a3 = a1 * ell.e2 / 2;
    constexpr auto a4 = 2.5 * a2;
    constexpr auto a5 = a1 + a3;
    //constexpr auto a6 = (1 - ell.e2);

    const auto r2 = w2 + z2;
    const auto r = std::sqrt(r2);

    const auto s2 = z2 / r2;
    const auto c2 = w2 / r2;
    auto u = a2 / r;
    auto v = a3 - a4 / r;

    double s{};
    double c{};
    double ss{};

    // cos(45 deg)^2 == 0.5
    if (c2 > 0.5) // Equatorial
    {
        s = (z / r) * (1 + c2 * (a1 + u + s2 * v) / r);
        lat_rad = std::asin(s);
        ss = s * s;
        c = std::sqrt(1 - ss);
    }
    else // Polar
    {
        c = (w / r) * (1 - s2 * (a5 - u - c2 * v) / r);
        lat_rad = std::acos(c);
        ss = 1 - c * c;
        s = std::sqrt(ss);

        if (z < 0)
        {
            lat_rad = -lat_rad;
            s = -s;
        }
    }

    const auto d2 = 1 - ell.e2 * ss;
    const auto Rn = ell.a / std::sqrt(d2);
    const auto Rm = (1 - ell.e2) * Rn / d2;
    const auto rf = (1 - ell.e2) * Rn;
    u = w - Rn * c;
    v = z - rf * s;
    const auto f = c * u + s * v;
    const auto m = c * v - s * u;
    const auto p = m / (Rm + f);

    lat_rad += p;

#ifdef USE_CUSTOM_HT
    ht = f + m * p / 2;
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Olson 1996 (c.h.)",
    /*.algo_author                 =*/ "D.K. Olson",
    /*.code_copyright              =*/ "\"U.S. Government work, U.S. copyright does not apply.\"",
    /*.license                     =*/ "Public Domain",
    /*.orig_impl_lang              =*/ "C",
    /*.url                         =*/ "https://www.researchgate.net/publication/3002552_Converting_Earth-Centered_Earth-Fixed_Coordinates_to_Geodetic_Coordinates",
    /*.citation                    =*/ R"(Olson, D. K. (1996). Converting Earth-Centered, Earth-Fixed Coordinates to Geodetic Coordinates. IEEE Transactions on Aerospace and Electronic Systems, 32(1), 473–476. https://doi.org/10.1109/7.481290
Converted to C++ and modified by Steven Ward.  No rights reserved.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace openglobe
// {{{
{

constexpr int line_begin = __LINE__;
template <std::floating_point T>
struct Vector3D
{
    T x{};
    T y{};
    T z{};

    Vector3D() = default;

    Vector3D(const T _x, const T _y, const T _z) noexcept: x(_x), y(_y), z(_z) {}

    [[nodiscard]] auto length_sq() const noexcept { return x * x + y * y + z * z; }

    [[nodiscard]] auto length() const noexcept { return std::sqrt(length_sq()); }

    [[nodiscard]] auto normalize() const noexcept
    {
        const auto l = length();

        if (l == 0)
            return Vector3D<T>{};

        return this->scale(1 / l);
    }

    [[nodiscard]] auto scale(const T s) const noexcept { return Vector3D{x * s, y * s, z * s}; }

    [[nodiscard]] auto dot(const Vector3D<T>& that) const noexcept
    {
        return this->x * that.x + this->y * that.y + this->z * that.z;
    }

    [[nodiscard]] auto subtract(const Vector3D<T>& that) const noexcept
    {
        return Vector3D<T>{this->x - that.x, this->y - that.y, this->z - that.z};
    }

    [[nodiscard]] auto multiply(const Vector3D<T>& that) const noexcept
    {
        return Vector3D<T>{this->x * that.x, this->y * that.y, this->z * that.z};
    }
};

template <std::floating_point T>
struct Geodetic2D
{
    T lat_rad{};
    T lon_rad{};

    Geodetic2D() = default;

    Geodetic2D(const T _lat_rad, const T _lon_rad) noexcept:
    lat_rad(_lat_rad), lon_rad(_lon_rad)
    {}
};

template <std::floating_point T>
struct Geodetic3D
{
    T lat_rad{};
    T lon_rad{};
    T ht{};

    Geodetic3D() = default;

    Geodetic3D(const T _lat_rad, const T _lon_rad, const T _ht) noexcept:
    lat_rad(_lat_rad), lon_rad(_lon_rad), ht(_ht)
    {}

    explicit Geodetic3D(const Geodetic2D<T>& g, T _ht = 0) noexcept:
    lat_rad(g.lat_rad), lon_rad(g.lon_rad), ht(_ht)
    {}
};

template <std::floating_point T>
auto ScaleToGeodeticSurface(const Vector3D<T>& position) noexcept
{
    const auto x = position.x;
    const auto y = position.y;
    const auto z = position.z;

    const auto x2 = x * x;
    const auto y2 = y * y;
    const auto z2 = z * z;

    auto beta = 1 / std::sqrt(
            x2 / ell.a2 +
            y2 / ell.a2 +
            z2 / ell.b2);
    auto n = Vector3D<T>(
            beta * x / ell.a2,
            beta * y / ell.a2,
            beta * z / ell.b2).length();
    auto alpha = (1 - beta) * (position.length() / n);

    T da = 0;
    T db = 0;

    T s = 0;
    T dSdA = 1;

    constexpr T dist_threshold = 1E-10;

    do
    {
        alpha -= s / dSdA;

        da = 1 + alpha / ell.a2;
        db = 1 + alpha / ell.b2;

        auto da2 = da * da;
        auto db2 = db * db;

        auto da3 = da * da2;
        auto db3 = db * db2;

        s = x2 / (ell.a2 * da2) +
            y2 / (ell.a2 * da2) +
            z2 / (ell.b2 * db2) - 1;

        dSdA = -2 * (x2 / (ell.a2 * ell.a2 * da3) +
                     y2 / (ell.a2 * ell.a2 * da3) +
                     z2 / (ell.b2 * ell.b2 * db3));
    }
    while (std::abs(s) > dist_threshold);

    return Vector3D<T>{x / da, y / da, z / db};
}

template <std::floating_point T>
auto GeodeticSurfaceNormal(const Vector3D<T>& positionOnEllipsoid) noexcept
{
    return positionOnEllipsoid.multiply(Vector3D<T>(
                1 / ell.a2,
                1 / ell.a2,
                1 / ell.b2)).normalize();
}

template <std::floating_point T>
auto ToGeodetic2D(const Vector3D<T>& positionOnEllipsoid) noexcept
{
    auto n = GeodeticSurfaceNormal(positionOnEllipsoid);
    return Geodetic2D<T>(
            std::asin(n.z / n.length()), // lat_rad
            std::atan2(n.y, n.x) // lon_rad
        );
}

template <std::floating_point T>
auto ToGeodetic3D(const Vector3D<T>& position) noexcept
{
    const auto p = ScaleToGeodeticSurface(position);
    const auto h = position.subtract(p);
    // auto height = Math.sign(h.Dot(position)) * h.length();
    const auto height = std::copysign(h.length(), h.dot(position));
    const auto g2d = ToGeodetic2D(p);
    return Geodetic3D<T>{g2d, height};
}

inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
    const Vector3D<double> position{x, y, z};
    const auto result = ToGeodetic3D(position);
    lat_rad = result.lat_rad;
    lon_rad = result.lon_rad;
    ht = result.ht;
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

// this algorithm does not include the common declarations
const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra - lines_common_first_decls,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -5,
    /*.display_name                =*/ "OpenGlobe",
    /*.algo_author                 =*/ "Cozzi and Ohlarik",
    /*.code_copyright              =*/ "Cozzi and Ohlarik",
    /*.license                     =*/ "MIT",
    /*.orig_impl_lang              =*/ "C#",
    /*.url                         =*/ "https://github.com/virtualglobebook/OpenGlobe/blob/master/Source/Core/Geometry/Ellipsoid.cs",
    /*.citation                    =*/ R"(OpenGlobe file:Source/Core/Geometry/Ellipsoid.cs)"
);

}
// }}}

namespace ozone_1985
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // a2 - b2 = a2 * e2
    // SDW: NaNs at the equator
    //const auto M = 0.5 * (ell.a * w - ell.a2 * ell.e2) / (ell.b * std::abs(z));
    //const auto N = 0.5 * (ell.a * w + ell.a2 * ell.e2) / (ell.b * std::abs(z));
    //const auto M = 0.5 * ell.a * (w - ell.a * ell.e2) / (ell.b * std::abs(z));
    //const auto N = 0.5 * ell.a * (w + ell.a * ell.e2) / (ell.b * std::abs(z));
    const auto M = 0.5 * (w - ell.a * ell.e2) / ((1 - ell.f) * std::abs(z));
    const auto N = 0.5 * (w + ell.a * ell.e2) / ((1 - ell.f) * std::abs(z));

    const auto V = 4 * M * N + 1;
    const auto W = 2 * (N * N - M * M);
    const auto tmp1 = std::sqrt(CB(V / 3) + W * W / 4);
    const auto I = std::cbrt(tmp1 + W / 2) - std::cbrt(tmp1 - W / 2);
    const auto J = std::sqrt(2 * I + 4 * M * M);
    const auto K = 2 * (N - M * I) / J;
    const auto tmp2 = 2 * M + J;
    const auto G = tmp2 * tmp2 - 4 * (I - K);
    const auto u = (tmp2 + std::sqrt(G)) / 2;

    // tangent half-angle formula, but this is u² - 1 instead of 1 - u²
    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    auto sin_lat = 2 * u;
    auto cos_lat = (u * u - 1) * (1 - ell.f);

    if (z < 0)
        sin_lat = -sin_lat;

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -8,
    /*.display_name                =*/ "Ozone 1985",
    /*.algo_author                 =*/ "M. Ozone",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/237622491_A_Comparative_Analysis_of_the_Performance_of_Iterative_and_Non-iterative_Solutions_to_the_Cartesian_to_Geodetic_Coordinate_Transformation",
    /*.citation                    =*/ R"(Ozone, M. I, (1985). Non-Iterative Solution of the φ Equation, Surveying and Mapping, Vol. 45, No. 2, pp.  169-171.
Copied from George P. Gerdan and Rodney E. Deakin)"
);

}
// }}}

namespace paul_1973
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto alpha = (w2 + ell.a2 * e4) / (1 - ell.e2); // (5)
    const auto beta = (w2 - ell.a2 * e4) / (1 - ell.e2); // (6)

    // sin_lat and cos_lat are p tan(lat) and p, unnormalized
    double sin_lat{};
    auto cos_lat = w;

    // SDW: The paper uses (9') "when z/a is sufficiently small" and gives no threshold.  A
    // threshold of 200 km gave the smallest mean error on geod.2d.region-all.txt.
    if (std::abs(z) < 200'000)
    {
        const auto r = std::sqrt(SQ(alpha) - SQ(beta));
        sin_lat = (alpha + beta + r) * z / (2 * beta) -
                  r * SQ(alpha + r) * z2 * z / (4 * SQ(SQ(beta))); // (9')
    }
    else
    {
        const auto q = 1 + 13.5 * z2 * (SQ(alpha) - SQ(beta)) / CB(z2 + beta); // (7)
        const auto c = std::cbrt(q + std::sqrt(SQ(q) - 1));
        const auto t1 = (z2 + beta) / 12 * (c + 1 / c) - beta / 6 + z2 / 12; // (8)

        // All three square roots in (9) have the same sign as z.
        const auto sqrt_t1 = std::copysign(std::sqrt(t1), z);
        const auto rad = z2 / 4 - beta / 2 - t1 + alpha * z / (4 * sqrt_t1);
        sin_lat = z / 2 + sqrt_t1 + std::copysign(std::sqrt(rad), z); // (9)
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -3,
    /*.display_name                =*/ "Paul 1973",
    /*.algo_author                 =*/ "M.K. Paul",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/BF02522075",
    /*.citation                    =*/ R"(Paul, M.K. A note on computation of Geodetic coordinates from geocentric (Cartesian) coordinates. Bull. Geodesique 108, 135–139 (1973). https://doi.org/10.1007/BF02522075)");

}
// }}}

namespace pollard_2002_ht_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    double ze = ell.b * z / r;

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto we_N = fast_hypot(w, z + ell.ep2 * ze);
        const auto m = w / we_N;
        const auto n = (z + ell.ep2 * ze) / we_N;
        const auto r_ = m * m + n * n / (1 - ell.e2);
        const auto s = m * w + n * z / (1 - ell.e2);
        const auto t = w2 + z2 / (1 - ell.e2) - ell.a2;
        ht = (s - std::sqrt(s * s - r_ * t)) / r_;
        ze = z - n * ht;
    }

    const auto sin_lat = z + ell.ep2 * ze;
    const auto cos_lat = w;

    lat_rad = std::atan2(sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Pollard 2002 height (x1)",
    /*.algo_author                 =*/ "J. Pollard",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/s001900100220",
    /*.citation                    =*/ R"(Pollard, J. Iterative vector methods for computing geodetic latitude and height from rectangular coordinates. Journal of Geodesy 76, 36–40 (2002). https://doi.org/10.1007/s001900100220)"
);

}
// }}}

namespace pollard_2002_ht_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    double ze = ell.b * z / r;

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto we_N = fast_hypot(w, z + ell.ep2 * ze);
        const auto m = w / we_N;
        const auto n = (z + ell.ep2 * ze) / we_N;
        const auto r_ = m * m + n * n / (1 - ell.e2);
        const auto s = m * w + n * z / (1 - ell.e2);
        const auto t = w2 + z2 / (1 - ell.e2) - ell.a2;
        ht = (s - std::sqrt(s * s - r_ * t)) / r_;
        ze = z - n * ht;
    }

    const auto sin_lat = z + ell.ep2 * ze;
    const auto cos_lat = w;

    lat_rad = std::atan2(sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -5,
    /*.display_name                =*/ "Pollard 2002 height (x2)",
    /*.algo_author                 =*/ "J. Pollard",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/s001900100220",
    /*.citation                    =*/ R"(Pollard, J. Iterative vector methods for computing geodetic latitude and height from rectangular coordinates. Journal of Geodesy 76, 36–40 (2002). https://doi.org/10.1007/s001900100220)"
);

}
// }}}

namespace pollard_2002_naive_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    double ze = 0;
    double sin_lat = z / r;
    double cos_lat = 0;

    ze = ell.b * sin_lat;
    sin_lat = z + ell.ep2 * ze;
    cos_lat = w;

    for (int i = 1; i <= max_iterations; ++i)
    {
        sin_lat *= (1 - ell.f);
        normalize(cos_lat, sin_lat);
        ze = ell.b * sin_lat;
        sin_lat = z + ell.ep2 * ze;
        cos_lat = w;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Pollard 2002 naive (x1)",
    /*.algo_author                 =*/ "J. Pollard",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/s001900100220",
    /*.citation                    =*/ R"(Pollard, J. Iterative vector methods for computing geodetic latitude and height from rectangular coordinates. Journal of Geodesy 76, 36–40 (2002). https://doi.org/10.1007/s001900100220)"
);

}
// }}}

namespace pollard_2002_naive_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto r = std::sqrt(w2 + z2);

    double ze = 0;
    double sin_lat = z / r;
    double cos_lat = 0;

    ze = ell.b * sin_lat;
    sin_lat = z + ell.ep2 * ze;
    cos_lat = w;

    for (int i = 1; i <= max_iterations; ++i)
    {
        sin_lat *= (1 - ell.f);
        normalize(cos_lat, sin_lat);
        ze = ell.b * sin_lat;
        sin_lat = z + ell.ep2 * ze;
        cos_lat = w;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -4,
    /*.display_name                =*/ "Pollard 2002 naive (x2)",
    /*.algo_author                 =*/ "J. Pollard",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/s001900100220",
    /*.citation                    =*/ R"(Pollard, J. Iterative vector methods for computing geodetic latitude and height from rectangular coordinates. Journal of Geodesy 76, 36–40 (2002). https://doi.org/10.1007/s001900100220)"
);

}
// }}}

namespace pollard_2002_newton_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    const auto r = std::sqrt(w2 + z2);

    double ze = 0;
    double sin_lat = z / r;
    double cos_lat = 0;
    double tmp = 0;

    ze = ell.b * sin_lat;

    sin_lat = z + ell.ep2 * ze;
    cos_lat = w;

    for (int i = 1; i <= max_iterations; ++i)
    {
        sin_lat *= (1 - ell.f);
        normalize(cos_lat, sin_lat);
#if 0
        tmp = ell.a * ell.e2 * CB(cos_lat) / w;
        ze = (ell.b * sin_lat - ze * tmp) / (1 - tmp);
#else
        tmp = ell.a * ell.e2 * CB(cos_lat);
        ze = (ell.b * sin_lat * w - ze * tmp) / (w - tmp);
#endif
        sin_lat = z + ell.ep2 * ze;
        cos_lat = w;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -7,
    /*.display_name                =*/ "Pollard 2002 Newton (x1)",
    /*.algo_author                 =*/ "J. Pollard",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/s001900100220",
    /*.citation                    =*/ R"(Pollard, J. Iterative vector methods for computing geodetic latitude and height from rectangular coordinates. Journal of Geodesy 76, 36–40 (2002). https://doi.org/10.1007/s001900100220)"
);

}
// }}}

namespace pollard_2002_newton_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    const auto r = std::sqrt(w2 + z2);

    double ze = 0;
    double sin_lat = z / r;
    double cos_lat = 0;
    double tmp = 0;

    ze = ell.b * sin_lat;

    sin_lat = z + ell.ep2 * ze;
    cos_lat = w;

    for (int i = 1; i <= max_iterations; ++i)
    {
        sin_lat *= (1 - ell.f);
        normalize(cos_lat, sin_lat);
#if 0
        tmp = ell.a * ell.e2 * CB(cos_lat) / w;
        ze = (ell.b * sin_lat - ze * tmp) / (1 - tmp);
#else
        tmp = ell.a * ell.e2 * CB(cos_lat);
        ze = (ell.b * sin_lat * w - ze * tmp) / (w - tmp);
#endif
        sin_lat = z + ell.ep2 * ze;
        cos_lat = w;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Pollard 2002 Newton (x2)",
    /*.algo_author                 =*/ "J. Pollard",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1007/s001900100220",
    /*.citation                    =*/ R"(Pollard, J. Iterative vector methods for computing geodetic latitude and height from rectangular coordinates. Journal of Geodesy 76, 36–40 (2002). https://doi.org/10.1007/s001900100220)"
);

}
// }}}

namespace schroder_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= schroder_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_schroder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Schroder (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/SchroedersMethod.html",
    /*.citation                    =*/ R"(Schroeder's Method: Δφ = (f * f′) / (f′ * f′ - f * f″))"
);

}
// }}}

namespace schroder_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    lat_rad = std::atan2(sin_lat, cos_lat);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        lat_rad -= schroder_delta_lat(w, z, sin_lat, cos_lat);
        sin_lat = std::sin(lat_rad);
        cos_lat = std::cos(lat_rad);
    }

    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_schroder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Schroder (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/SchroedersMethod.html",
    /*.citation                    =*/ R"(Schroeder's Method: Δφ = (f * f′) / (f′ * f′ - f * f″))"
);

}
// }}}

namespace schroder_quick_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = schroder_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_schroder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -1,
    /*.display_name                =*/ "Schroder quick (x1)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/SchroedersMethod.html",
    /*.citation                    =*/ R"(Schroeder's Method: Δφ = (f * f′) / (f′ * f′ - f * f″))"
);

}
// }}}

namespace schroder_quick_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.e2);
    normalize(sin_lat, cos_lat);

    for (int i = 1; i <= max_iterations; ++i)
    {
        const auto delta_lat_rad = schroder_delta_lat(w, z, sin_lat, cos_lat);
        const auto sin_delta_lat = std::sin(delta_lat_rad);
        const auto cos_delta_lat = std::cos(delta_lat_rad);
        const auto next_sin_lat = sin_lat * cos_delta_lat - cos_lat * sin_delta_lat;
        const auto next_cos_lat = cos_lat * cos_delta_lat + sin_lat * sin_delta_lat;
        sin_lat = next_sin_lat;
        cos_lat = next_cos_lat;
    }

    lat_rad = std::atan2(sin_lat, cos_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_schroder_delta_lat;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Schroder quick (x2)",
    /*.algo_author                 =*/ "Steven Ward",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://mathworld.wolfram.com/SchroedersMethod.html",
    /*.citation                    =*/ R"(Schroeder's Method: Δφ = (f * f′) / (f′ * f′ - f * f″))"
);

}
// }}}

namespace sedris
// {{{
{

constexpr int line_begin = __LINE__;
template <std::floating_point T>
auto gee(const T h, const T rn) noexcept
{
    return (rn + h) / ((1 - ell.e2) * rn + h);
}

/*
 * STRUCT: SRM_GC_GD_Specific_Constants
 *
 *   Used to hold precomputed constants specific to a GC to GD transformation
 */
template <std::floating_point T>
struct SRM_GC_GD_Specific_Constants
{
    T b1[5]{};
    T b2[5]{};
    T b3[5]{};
    T b4[5]{};
    T b5[5]{};
    T u[5]{};
    T v[5]{};
};

template <std::floating_point T>
void set_gc_to_gd_constants(SRM_GC_GD_Specific_Constants<T>& gc_gd_spec) noexcept
{
    /*old function prototype
    void tf_set_gc_to_gd_constants
    (
    const SE_ERM_DATA                  *e_constants,
    const SE_SRF_PARAMETERS            *srf,
    TF_GC_GD_SPECIFIC_CONSTANTS *gc_gd_spec
    )
*/

    constexpr T nan = std::numeric_limits<T>::quiet_NaN();
    T del[5] = {nan, nan, nan, nan, nan};
    T hmn = nan;
    T hmx = nan;
    T g1 = nan;
    T g2 = nan;
    T g3 = nan;
    T g4 = nan;
    T gm = nan;
    T hm = nan;
    T d1 = nan;
    T d2 = nan;
    T d3 = nan;
    T d4 = nan;
    T d5 = nan;
    T d6 = nan;
    T sm = nan;
    T rnm = nan;
    T zm = nan;
    T wm = nan;
    T z2 = nan;
    T w2 = nan;
    T d7 = nan;
    T d8 = nan;
    T d9 = nan;
    T d10 = nan;
    T a1 = nan;
    T a2 = nan;
    T a3 = nan;
    T a4 = nan;
    T a5 = nan;
    T f1 = nan;
    T f2 = nan;

    //if (ell.e > 1E-12)
    if (ell.e2 > 1E-24)
    {
        del[0] = 3E4;
        del[1] = 5E4;
        del[2] = 2.2E7 - 5E4;
        del[3] = 4.5E8 - 2.2E7;
        del[4] = 1E10;

        hmn = -30'000;

        for (int i = 0; i < 5; i++)
        {
            hmx = hmn + del[i];

            g1 = gee(hmn, ell.a); /* changed 0 to 1E-14 */
            g2 = gee(hmx, ell.a);

            g3 = gee(hmx, ell.a / (1 - ell.f));
            g4 = gee(hmn, ell.a / (1 - ell.f));

            hm = (hmx - hmn) * 0.5;

            gm = gee(hm, ell.a / std::sqrt(1 - ell.e2 / 2));

            d1 = SQ(ell.b + hmx) * g3 - SQ(ell.b + hmn) * g4;
            d1 = d1 / (SQ(ell.b + hmx) - SQ(ell.b + hmn));

            d2 = -(g4 - g3) / (SQ(ell.b + hmx) - SQ(ell.b + hmn));

            d3 = SQ(ell.b + hmx) * d2 - g3;

            d4 = SQ(ell.b + hmx) * (g3 - d1);

            d5 = (g1 + d3) / SQ(ell.a + hmn) -
                 (g2 + d3) / SQ(ell.a + hmx);

            d5 = d5 / (g2 - g1);

            d6 = 1 / SQ(ell.a + hmx) - 1 / SQ(ell.a + hmn);

            d6 = d6 * d4 / (g2 - g1);

            sm = std::numbers::sqrt2_v<T> / 2; /*sin(π/4) == 1/sqrt(2)*/

            //rnm = ell.a / std::sqrt(1 - ell.e2 * sm * sm);
            rnm = ell.get_Rn(sm);

            zm = ((1 - ell.e2) * rnm + hm) * sm;
            wm = (rnm + hm) * std::numbers::sqrt2_v<T> / 2; /*cos(π/4) == 1/sqrt(2)*/

            z2 = zm * zm;
            w2 = wm * wm;

            d7 = (z2 * d2 - d3 - gm - gm * w2 * d5) / w2;

            d8 = (z2 * gm - d4 - z2 * d1 + gm * w2 * d6) / w2;

            d9 = (g2 + d3) / SQ(ell.a + hmx) + g2 * d5;

            d10 = -d4 / SQ(ell.a + hmx) + d6 * g2;

            a4 = (d8 - d10) / (d9 + d7);
            a2 = d9 * a4 + d10;
            a5 = d5 * a4 + d6;
            a1 = d4 - d3 * a4;
            a3 = d1 + d2 * a4;

            gc_gd_spec.b1[i] = a3;
            gc_gd_spec.b2[i] = a1 - a3 * a4;
            gc_gd_spec.b3[i] = a2 - a3 * a5;
            gc_gd_spec.b4[i] = a4;
            gc_gd_spec.b5[i] = a5;

            f1 = SQ(ell.a + hmn - 1E-8);
            f2 = SQ(ell.b + hmn - 1E-8);

            gc_gd_spec.u[i] = f1 / f2;
            gc_gd_spec.v[i] = f1;
            hmn = hmx;
        }
    }
} /* end set_gc_to_gd_constants */

/*!This macro is from the AMIP codebase (CDK transplanted 8/19/2003)
It quickly computes the The Rn earth radius.  Implicit
in it are assumptions about the eccentricity of the
ellipsoids being less than that for Clark1880 ellipsoid.
The routine uses empirically optimized coefficients
whose derivation is not directly obvious from the code.
SDW: This was the macro COMPUTE_RN_FAST, and it is now
a function.  It takes the semi-major axis and the
eccentricity squared from ell, not from the variable
e_constants in the caller's scope.
Algorithm derived by Ralph Toms, SRI.
*/
[[nodiscard]] auto compute_rn_fast(const std::floating_point auto arg) noexcept
{
    const auto _alpha = 1.004244;
    const auto _d1 = -0.5 * ell.e2;
    const auto _x = _d1 * arg;
    const auto _ak = 0.5 + _x;
    const auto _z = 1 - _alpha * _x;
    return ell.a * _z * (1.5 - _ak * _z * _z);
}

//unsigned int SRM_ChangeGC_GD(
    //void                   *constants,
    //const double          source_generic_coord[4],
    //double          dest_generic_coord[4],
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    constexpr short int REGION_1 = 0;
    constexpr short int REGION_2 = 1;
    constexpr short int REGION_3 = 2;
    constexpr short int REGION_4 = 3;
    constexpr short int REGION_5 = 4;
    constexpr short int REGION_UNDEFINED = 5;
    constexpr short int REGION_SPHERICAL = 6;

    /*
    The old amip prototype:

    SE_COORD_STATUS_CODE_ENUM
    tf_gc_gd_conversion(const TF_CONVERT_COORD_SYSTEM_PAIR  convert_params_ptr,
    const SE_COORD* src_coord_ptr,
    SE_COORD* dest_coord_ptr)
    */

    double arg = 0;
    double p = 0;
    double s1 = 0;
    [[maybe_unused]] double s12 = 0;

    double alpha = 0;
    double arg2 = 0;
    double cf = 0;
    double cl = 0;
    double q = 0;
    double r_1 = 0;
    double r_2 = 0;
    double ro = 0;
    double roe = 0;
    double rr = 0;
    double s = 0;
    double top = 0;
    double top2 = 0;
    double v = 0;
    double xarg = 0;
    double zo = 0;

    double lowerBound = 0;
    double upperBound = 0;
    double ga = 0;
    double bot = 0;

    short int region = REGION_UNDEFINED;

    static SRM_GC_GD_Specific_Constants<double> gc_gd_spec;

    static bool first_run = true;

    if (first_run)
    {
        set_gc_to_gd_constants(gc_gd_spec);
        first_run = false;
    }

    //unsigned int status = 0;

    bool done_by_special_case = false;

    //if (std::abs(ell.e) <= 1E-12)
    if (ell.e2 <= 1E-24)
    {
        const auto r = std::sqrt(w2 + z2);

        /*This is the spherical special case*/
        /*lon_rad=std::atan2(y, x);*/
        /*This is done below at the end to avoid duplicating the code*/
        lat_rad = std::atan2(z /*z*/, w);
        //ht = std::sqrt(w2 + z2) - ell.a;
        ht = r - ell.a;
        region = REGION_SPHERICAL;
        goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
    }
    else
    {
        /* Check for special cases */
        if (std::abs(x) <= 1E-12)
        {
            if (y > 0)
            {
                //lon_rad = std::numbers::pi / 2;
            }
            else
            {
                if (y < 0)
                {
                    //lon_rad = -std::numbers::pi / 2;
                }
                else /* y == 0 */
                {
                    if (z >= 0)
                    {
                        lat_rad = std::numbers::pi / 2;
                        //lon_rad = 0;
                        ht = z - ell.b;

                        done_by_special_case = true;

                    } /* end if z> 0 */
                    else if (z <= 0)
                    {
                        lat_rad = -std::numbers::pi / 2;
                        //lon_rad =  0;
                        ht = -(z + ell.b);

                        done_by_special_case = true;

                    } /* end if z < 0 */
                    else
                    {
                        /* at origin */

                        //return 32;
                        return;

                    } /* end else at origin */
                } /* end else y == 0 */
            } /* end else y < 0 */
        } /* end if x == 0 */
    }
    /* end of special cases */

    if (!done_by_special_case)
    {
        /* region 2      0-50 kilometers*/

        lowerBound = w2 + gc_gd_spec.u[REGION_2] * z2;
        upperBound = w2 + gc_gd_spec.u[REGION_3] * z2;
        if ((lowerBound >= gc_gd_spec.v[REGION_2]) &&
            (upperBound <= gc_gd_spec.v[REGION_3]))
        {
            region = REGION_2;
            goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
        }
        else
        {
            /* region 3  50 - 23000 kilometers*/
            lowerBound = upperBound;
            upperBound = w2 + z2 * gc_gd_spec.u[REGION_4];
            if ((lowerBound >= gc_gd_spec.v[REGION_3]) &&
                (upperBound <= gc_gd_spec.v[REGION_4]))
            {
                region = REGION_3;
                goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
            }
            else
            {
                /* region 1 -30 to 0 kilometers */
                lowerBound = w2 + z2 * gc_gd_spec.u[REGION_1];
                upperBound = w2 + z2 * gc_gd_spec.u[REGION_2];
                if ((lowerBound >= gc_gd_spec.v[REGION_1]) &&
                    (upperBound <= gc_gd_spec.v[REGION_2]))
                {
                    region = REGION_1;
                    goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
                }
                else
                {
                    /* region 4  23000 to 10e6 kilometers */
                    lowerBound = upperBound;
                    upperBound = w2 + z2 * gc_gd_spec.u[REGION_5];
                    if ((lowerBound >= gc_gd_spec.v[REGION_4]) &&
                        (upperBound <= gc_gd_spec.v[REGION_5]))
                    {
                        region = REGION_4;
                        goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
                    }
                    else
                    {
                        /*Declare region 5 unless the following test fails*/
                        region = REGION_5;
                        /* region 5 < -30 or > 10e6 kilometers*/
                    }
                }
            }
        }

END_REGION_CHECK:

        /* Approximation to g function*/

        ga = gc_gd_spec.b1[region] +
            (gc_gd_spec.b2[region] + gc_gd_spec.b3[region] * w2) /
            (gc_gd_spec.b4[region] + gc_gd_spec.b5[region] * w2 + z2);

        /*
        GA=B1(II)+(B2(II)+B3(II)*W2)/(B4(II)+B5(II)*W2+Z2)
        */

        switch (region)
        {
        case REGION_1:
        case REGION_2:
            {
                top = z * ga;
                lat_rad = std::atan2(top, w);
                top2 = top * top;
                rr = top2 + w2;
                q = std::sqrt(rr);

#ifdef USE_CUSTOM_HT
                s12 = top2 / rr;
#if 1
                double Rn = 0;
                /*uses a Newton-Raphson single iteration with
                excellent first guess usin only multiplications*/
                Rn = compute_rn_fast(s12);
#if 0
                fprintf(stderr,"rn fast is %.15f\n",Rn);
#endif
#endif
                if (s12 <= 0.5) /* If between +- 45 degrees lattitude */
                    ht = q - Rn;
                else
                    //ht = q / ga + ell.a * (-(1 - ell.e2)) * Rn / ell.a;
                    ht = q / ga - (1 - ell.e2) * Rn;
#endif
                /******************************************************************
                Done below at end of function as optimization
                lon_rad = std::atan2(src.source_y, src.source_x);
                ****************************************************************/
            }
            break;

        case REGION_3:
        case REGION_4:
            {
                /* correct g by using it as a first guess into the bowring formula*/
                top = z * ga * (1 - ell.f);
                top2 = top * top;

                rr = top2 + w2;
                q = std::sqrt(rr);

                {
                    double sn = 0;
                    double cn = 0;
                    double s3 = 0;
                    double c3 = 0;
                    sn = top / q;
                    cn = w / q;
                    s3 = CB(sn);
                    c3 = CB(cn);
                    top = z + ell.b * ell.ep2 * s3;
                    bot = w - ell.e2 * ell.a * c3;
                }
                top2 = top * top;

                rr = top2 + bot * bot;
                q = std::sqrt(rr);

#ifdef USE_CUSTOM_HT
                s12 = top2 / rr;

                /*Fast Rn computation*/
                {
                    double Rn = 0;
                    Rn = compute_rn_fast(s12);
                    /*Fast Computation of Rn = a/std::sqrt(1-Eps2*sin_squared(latitude))*/

                    if (s12 <= 0.5)
                        ht = w * q / bot - Rn;
                    else
                        ht = z * q / top - (1 - ell.e2) * Rn;
                }
#endif
                lat_rad = std::atan2(top, bot);
            }
            break;

        case REGION_5:
            {
                double gee = 0;
#if 0
                /*!\note This check has been replaced by a higer level check stipulating
                that we are at no lesser altitude than negative b.
                */

                /*
                 * we are not allowed to be within 50 Kilometers of
                 * the center of the earth
                 */

                if (w2 + z2 < 50'000)
                {
#ifdef CONV_DEBUG
                    fprintf(f_ptr, "[SEDRIS CONVERSIONS] Point within 50 "\
                            "kilometers of the earth's center.  Outside "\
                            "SEDRIS requirement range\n");
#endif
                    return 32;
                }
#endif
                cf = 54 * ell.b2 * z2;
                gee = w2 + (1 - ell.e2) * z2 - ell.a2 * e4;
                {
                    alpha = cf / (gee * gee);
                    cl = e4 * w2 * alpha / gee;
                }
                arg2 = cl * (cl + 2);
                s1 = 1 + cl + std::sqrt(arg2);

                //s = pow(s1, .333333333333333333333333333333);
                s = std::cbrt(s1);

                {
                    auto temp = s / (s * s + 1 + s);
                    p = alpha * temp * temp / 3;
                }

                xarg = 1 + (2 * e4 * p);
                q = std::sqrt(xarg);

                {
                    r_2 = -p * (2 * (1 - ell.e2) * z2 / (q * (1 + q)) + w2);
                    r_1 = 1 + 1 / q;
                    r_2 /= ell.a2;
                    /*
                     * DUE TO PRECISION ERRORS THE ARGUMENT MAY BECOME
                     * NEGATIVE. IF SO SET THE ARGUMENT TO ZERO.
                     */
                    if (r_1 + r_2 > 0)
                        ro = ell.a * std::sqrt(0.5 * (r_1 + r_2));
                    else
                        ro = 0;
                    ro -= p * ell.e2 * w / (1 + q);
                }

                roe = ell.e2 * ro;
                arg = SQ(w - roe) + z2;
                v = std::sqrt(arg - ell.e2 * z2);
                {
                    zo = ell.a * (1 - ell.e2) * z / v;
#ifdef USE_CUSTOM_HT
                    ht = std::sqrt(arg) * (1 - ell.a * (1 - ell.e2) / v);
#endif
                }

                top = z + ell.ep2 * zo;
                lat_rad = std::atan2(top, w);

                /************************************************************

                As an optimization, this is done below
                 lon_rad = std::atan2(src.source_y, src.source_x);
                ************************************************************/

                /* end of Exact solution */
            }
            break;

        case REGION_SPHERICAL: // NOLINT(bugprone-branch-clone)
            /*This case gets out of the switch statement and lets the longitude
             *be computed at the end of the routine with a single return statement
             *Conclusion:  Don't Remove this case or there won't be a good way
             *to skip the region test and this won't work very well.
             */
            break;

        default:
            //status = 32;
#if 0
            fprintf(stderr,"GC to GD: region error, region = %i line %d \n",region,__LINE__);
#endif
            break;
        }

        /*Since logitude calculation is common to all regions and requires lots of time,
        we'll just do it here to break interlock and hopefully have it occur
        during some of the function return bureaucracy*/

        //lon_rad = std::atan2(y, x);
    }

    //return status;

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -5,
    /*.display_name                =*/ "SEDRIS",
    /*.algo_author                 =*/ "Cameron Kellough?",
    /*.code_copyright              =*/ "SEDRIS",
    /*.license                     =*/ "\"This software was developed for use by the United States Government with unlimited rights.\"",
    /*.orig_impl_lang              =*/ "C++",
    /*.url                         =*/ "http://www.sedris.org/sdk_4.0.1/sdk_c.htm",
    /*.citation                    =*/ R"(sedris_c_sdk_4.1.0
file:src/lib/srm/src/lib/cpp_impl/srf_impl/srm_gc.cpp)"
);

}
// }}}

namespace sedris_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
template <std::floating_point T>
auto gee(const T h, const T rn) noexcept
{
    return (rn + h) / ((1 - ell.e2) * rn + h);
}

/*
 * STRUCT: SRM_GC_GD_Specific_Constants
 *
 *   Used to hold precomputed constants specific to a GC to GD transformation
 */
template <std::floating_point T>
struct SRM_GC_GD_Specific_Constants
{
    T b1[5]{};
    T b2[5]{};
    T b3[5]{};
    T b4[5]{};
    T b5[5]{};
    T u[5]{};
    T v[5]{};
};

template <std::floating_point T>
void set_gc_to_gd_constants(SRM_GC_GD_Specific_Constants<T>& gc_gd_spec) noexcept
{
    /*old function prototype
    void tf_set_gc_to_gd_constants
    (
    const SE_ERM_DATA                  *e_constants,
    const SE_SRF_PARAMETERS            *srf,
    TF_GC_GD_SPECIFIC_CONSTANTS *gc_gd_spec
    )
*/

    constexpr T nan = std::numeric_limits<T>::quiet_NaN();
    T del[5] = {nan, nan, nan, nan, nan};
    T hmn = nan;
    T hmx = nan;
    T g1 = nan;
    T g2 = nan;
    T g3 = nan;
    T g4 = nan;
    T gm = nan;
    T hm = nan;
    T d1 = nan;
    T d2 = nan;
    T d3 = nan;
    T d4 = nan;
    T d5 = nan;
    T d6 = nan;
    T sm = nan;
    T rnm = nan;
    T zm = nan;
    T wm = nan;
    T z2 = nan;
    T w2 = nan;
    T d7 = nan;
    T d8 = nan;
    T d9 = nan;
    T d10 = nan;
    T a1 = nan;
    T a2 = nan;
    T a3 = nan;
    T a4 = nan;
    T a5 = nan;
    T f1 = nan;
    T f2 = nan;

    //if (ell.e > 1E-12)
    if (ell.e2 > 1E-24)
    {
        del[0] = 3E4;
        del[1] = 5E4;
        del[2] = 2.2E7 - 5E4;
        del[3] = 4.5E8 - 2.2E7;
        del[4] = 1E10;

        hmn = -30'000;

        for (int i = 0; i < 5; i++)
        {
            hmx = hmn + del[i];

            g1 = gee(hmn, ell.a); /* changed 0 to 1E-14 */
            g2 = gee(hmx, ell.a);

            g3 = gee(hmx, ell.a / (1 - ell.f));
            g4 = gee(hmn, ell.a / (1 - ell.f));

            hm = (hmx - hmn) * 0.5;

            gm = gee(hm, ell.a / std::sqrt(1 - ell.e2 / 2));

            d1 = SQ(ell.b + hmx) * g3 - SQ(ell.b + hmn) * g4;
            d1 = d1 / (SQ(ell.b + hmx) - SQ(ell.b + hmn));

            d2 = -(g4 - g3) / (SQ(ell.b + hmx) - SQ(ell.b + hmn));

            d3 = SQ(ell.b + hmx) * d2 - g3;

            d4 = SQ(ell.b + hmx) * (g3 - d1);

            d5 = (g1 + d3) / SQ(ell.a + hmn) -
                 (g2 + d3) / SQ(ell.a + hmx);

            d5 = d5 / (g2 - g1);

            d6 = 1 / SQ(ell.a + hmx) - 1 / SQ(ell.a + hmn);

            d6 = d6 * d4 / (g2 - g1);

            sm = std::numbers::sqrt2_v<T> / 2; /*sin(π/4) == 1/sqrt(2)*/

            //rnm = ell.a / std::sqrt(1 - ell.e2 * sm * sm);
            rnm = ell.get_Rn(sm);

            zm = ((1 - ell.e2) * rnm + hm) * sm;
            wm = (rnm + hm) * std::numbers::sqrt2_v<T> / 2; /*cos(π/4) == 1/sqrt(2)*/

            z2 = zm * zm;
            w2 = wm * wm;

            d7 = (z2 * d2 - d3 - gm - gm * w2 * d5) / w2;

            d8 = (z2 * gm - d4 - z2 * d1 + gm * w2 * d6) / w2;

            d9 = (g2 + d3) / SQ(ell.a + hmx) + g2 * d5;

            d10 = -d4 / SQ(ell.a + hmx) + d6 * g2;

            a4 = (d8 - d10) / (d9 + d7);
            a2 = d9 * a4 + d10;
            a5 = d5 * a4 + d6;
            a1 = d4 - d3 * a4;
            a3 = d1 + d2 * a4;

            gc_gd_spec.b1[i] = a3;
            gc_gd_spec.b2[i] = a1 - a3 * a4;
            gc_gd_spec.b3[i] = a2 - a3 * a5;
            gc_gd_spec.b4[i] = a4;
            gc_gd_spec.b5[i] = a5;

            f1 = SQ(ell.a + hmn - 1E-8);
            f2 = SQ(ell.b + hmn - 1E-8);

            gc_gd_spec.u[i] = f1 / f2;
            gc_gd_spec.v[i] = f1;
            hmn = hmx;
        }
    }
} /* end set_gc_to_gd_constants */

/*!This macro is from the AMIP codebase (CDK transplanted 8/19/2003)
It quickly computes the The Rn earth radius.  Implicit
in it are assumptions about the eccentricity of the
ellipsoids being less than that for Clark1880 ellipsoid.
The routine uses empirically optimized coefficients
whose derivation is not directly obvious from the code.
SDW: This was the macro COMPUTE_RN_FAST, and it is now
a function.  It takes the semi-major axis and the
eccentricity squared from ell, not from the variable
e_constants in the caller's scope.
Algorithm derived by Ralph Toms, SRI.
*/
[[nodiscard]] auto compute_rn_fast(const std::floating_point auto arg) noexcept
{
    const auto _alpha = 1.004244;
    const auto _d1 = -0.5 * ell.e2;
    const auto _x = _d1 * arg;
    const auto _ak = 0.5 + _x;
    const auto _z = 1 - _alpha * _x;
    return ell.a * _z * (1.5 - _ak * _z * _z);
}

//unsigned int SRM_ChangeGC_GD(
    //void                   *constants,
    //const double          source_generic_coord[4],
    //double          dest_generic_coord[4],
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    constexpr short int REGION_1 = 0;
    constexpr short int REGION_2 = 1;
    constexpr short int REGION_3 = 2;
    constexpr short int REGION_4 = 3;
    constexpr short int REGION_5 = 4;
    constexpr short int REGION_UNDEFINED = 5;
    constexpr short int REGION_SPHERICAL = 6;

    /*
    The old amip prototype:

    SE_COORD_STATUS_CODE_ENUM
    tf_gc_gd_conversion(const TF_CONVERT_COORD_SYSTEM_PAIR  convert_params_ptr,
    const SE_COORD* src_coord_ptr,
    SE_COORD* dest_coord_ptr)
    */

    double arg = 0;
    double p = 0;
    double s1 = 0;
    [[maybe_unused]] double s12 = 0;

    double alpha = 0;
    double arg2 = 0;
    double cf = 0;
    double cl = 0;
    double q = 0;
    double r_1 = 0;
    double r_2 = 0;
    double ro = 0;
    double roe = 0;
    double rr = 0;
    double s = 0;
    double top = 0;
    double top2 = 0;
    double v = 0;
    double xarg = 0;
    double zo = 0;

    double lowerBound = 0;
    double upperBound = 0;
    double ga = 0;
    double bot = 0;

    short int region = REGION_UNDEFINED;

    static SRM_GC_GD_Specific_Constants<double> gc_gd_spec;

    static bool first_run = true;

    if (first_run)
    {
        set_gc_to_gd_constants(gc_gd_spec);
        first_run = false;
    }

    //unsigned int status = 0;

    bool done_by_special_case = false;

    //if (std::abs(ell.e) <= 1E-12)
    if (ell.e2 <= 1E-24)
    {
        const auto r = std::sqrt(w2 + z2);

        /*This is the spherical special case*/
        /*lon_rad=std::atan2(y, x);*/
        /*This is done below at the end to avoid duplicating the code*/
        lat_rad = std::atan2(z /*z*/, w);
        //ht = std::sqrt(w2 + z2) - ell.a;
        ht = r - ell.a;
        region = REGION_SPHERICAL;
        goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
    }
    else
    {
        /* Check for special cases */
        if (std::abs(x) <= 1E-12)
        {
            if (y > 0)
            {
                //lon_rad = std::numbers::pi / 2;
            }
            else
            {
                if (y < 0)
                {
                    //lon_rad = -std::numbers::pi / 2;
                }
                else /* y == 0 */
                {
                    if (z >= 0)
                    {
                        lat_rad = std::numbers::pi / 2;
                        //lon_rad = 0;
                        ht = z - ell.b;

                        done_by_special_case = true;

                    } /* end if z> 0 */
                    else if (z <= 0)
                    {
                        lat_rad = -std::numbers::pi / 2;
                        //lon_rad =  0;
                        ht = -(z + ell.b);

                        done_by_special_case = true;

                    } /* end if z < 0 */
                    else
                    {
                        /* at origin */

                        //return 32;
                        return;

                    } /* end else at origin */
                } /* end else y == 0 */
            } /* end else y < 0 */
        } /* end if x == 0 */
    }
    /* end of special cases */

    if (!done_by_special_case)
    {
        /* region 2      0-50 kilometers*/

        lowerBound = w2 + gc_gd_spec.u[REGION_2] * z2;
        upperBound = w2 + gc_gd_spec.u[REGION_3] * z2;
        if ((lowerBound >= gc_gd_spec.v[REGION_2]) &&
            (upperBound <= gc_gd_spec.v[REGION_3]))
        {
            region = REGION_2;
            goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
        }
        else
        {
            /* region 3  50 - 23000 kilometers*/
            lowerBound = upperBound;
            upperBound = w2 + z2 * gc_gd_spec.u[REGION_4];
            if ((lowerBound >= gc_gd_spec.v[REGION_3]) &&
                (upperBound <= gc_gd_spec.v[REGION_4]))
            {
                region = REGION_3;
                goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
            }
            else
            {
                /* region 1 -30 to 0 kilometers */
                lowerBound = w2 + z2 * gc_gd_spec.u[REGION_1];
                upperBound = w2 + z2 * gc_gd_spec.u[REGION_2];
                if ((lowerBound >= gc_gd_spec.v[REGION_1]) &&
                    (upperBound <= gc_gd_spec.v[REGION_2]))
                {
                    region = REGION_1;
                    goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
                }
                else
                {
                    /* region 4  23000 to 10e6 kilometers */
                    lowerBound = upperBound;
                    upperBound = w2 + z2 * gc_gd_spec.u[REGION_5];
                    if ((lowerBound >= gc_gd_spec.v[REGION_4]) &&
                        (upperBound <= gc_gd_spec.v[REGION_5]))
                    {
                        region = REGION_4;
                        goto END_REGION_CHECK; // NOLINT(cppcoreguidelines-avoid-goto)
                    }
                    else
                    {
                        /*Declare region 5 unless the following test fails*/
                        region = REGION_5;
                        /* region 5 < -30 or > 10e6 kilometers*/
                    }
                }
            }
        }

END_REGION_CHECK:

        /* Approximation to g function*/

        ga = gc_gd_spec.b1[region] +
            (gc_gd_spec.b2[region] + gc_gd_spec.b3[region] * w2) /
            (gc_gd_spec.b4[region] + gc_gd_spec.b5[region] * w2 + z2);

        /*
        GA=B1(II)+(B2(II)+B3(II)*W2)/(B4(II)+B5(II)*W2+Z2)
        */

        switch (region)
        {
        case REGION_1:
        case REGION_2:
            {
                top = z * ga;
                lat_rad = std::atan2(top, w);
                top2 = top * top;
                rr = top2 + w2;
                q = std::sqrt(rr);

#ifdef USE_CUSTOM_HT
                s12 = top2 / rr;
#if 1
                double Rn = 0;
                /*uses a Newton-Raphson single iteration with
                excellent first guess usin only multiplications*/
                Rn = compute_rn_fast(s12);
#if 0
                fprintf(stderr,"rn fast is %.15f\n",Rn);
#endif
#endif
                if (s12 <= 0.5) /* If between +- 45 degrees lattitude */
                    ht = q - Rn;
                else
                    //ht = q / ga + ell.a * (-(1 - ell.e2)) * Rn / ell.a;
                    ht = q / ga - (1 - ell.e2) * Rn;
#endif
                /******************************************************************
                Done below at end of function as optimization
                lon_rad = std::atan2(src.source_y, src.source_x);
                ****************************************************************/
            }
            break;

        case REGION_3:
        case REGION_4:
            {
                /* correct g by using it as a first guess into the bowring formula*/
                top = z * ga * (1 - ell.f);
                top2 = top * top;

                rr = top2 + w2;
                q = std::sqrt(rr);

                {
                    double sn = 0;
                    double cn = 0;
                    double s3 = 0;
                    double c3 = 0;
                    sn = top / q;
                    cn = w / q;
                    s3 = CB(sn);
                    c3 = CB(cn);
                    top = z + ell.b * ell.ep2 * s3;
                    bot = w - ell.e2 * ell.a * c3;
                }
                top2 = top * top;

                rr = top2 + bot * bot;
                q = std::sqrt(rr);

#ifdef USE_CUSTOM_HT
                s12 = top2 / rr;

                /*Fast Rn computation*/
                {
                    double Rn = 0;
                    Rn = compute_rn_fast(s12);
                    /*Fast Computation of Rn = a/std::sqrt(1-Eps2*sin_squared(latitude))*/

                    if (s12 <= 0.5)
                        ht = w * q / bot - Rn;
                    else
                        ht = z * q / top - (1 - ell.e2) * Rn;
                }
#endif
                lat_rad = std::atan2(top, bot);
            }
            break;

        case REGION_5:
            {
                double gee = 0;
#if 0
                /*!\note This check has been replaced by a higer level check stipulating
                that we are at no lesser altitude than negative b.
                */

                /*
                 * we are not allowed to be within 50 Kilometers of
                 * the center of the earth
                 */

                if (w2 + z2 < 50'000)
                {
#ifdef CONV_DEBUG
                    fprintf(f_ptr, "[SEDRIS CONVERSIONS] Point within 50 "\
                            "kilometers of the earth's center.  Outside "\
                            "SEDRIS requirement range\n");
#endif
                    return 32;
                }
#endif
                cf = 54 * ell.b2 * z2;
                gee = w2 + (1 - ell.e2) * z2 - ell.a2 * e4;
                {
                    alpha = cf / (gee * gee);
                    cl = e4 * w2 * alpha / gee;
                }
                arg2 = cl * (cl + 2);
                s1 = 1 + cl + std::sqrt(arg2);

                //s = pow(s1, .333333333333333333333333333333);
                s = std::cbrt(s1);

                {
                    auto temp = s / (s * s + 1 + s);
                    p = alpha * temp * temp / 3;
                }

                xarg = 1 + (2 * e4 * p);
                q = std::sqrt(xarg);

                {
                    r_2 = -p * (2 * (1 - ell.e2) * z2 / (q * (1 + q)) + w2);
                    r_1 = 1 + 1 / q;
                    r_2 /= ell.a2;
                    /*
                     * DUE TO PRECISION ERRORS THE ARGUMENT MAY BECOME
                     * NEGATIVE. IF SO SET THE ARGUMENT TO ZERO.
                     */
                    if (r_1 + r_2 > 0)
                        ro = ell.a * std::sqrt(0.5 * (r_1 + r_2));
                    else
                        ro = 0;
                    ro -= p * ell.e2 * w / (1 + q);
                }

                roe = ell.e2 * ro;
                arg = SQ(w - roe) + z2;
                v = std::sqrt(arg - ell.e2 * z2);
                {
                    zo = ell.a * (1 - ell.e2) * z / v;
#ifdef USE_CUSTOM_HT
                    ht = std::sqrt(arg) * (1 - ell.a * (1 - ell.e2) / v);
#endif
                }

                top = z + ell.ep2 * zo;
                lat_rad = std::atan2(top, w);

                /************************************************************

                As an optimization, this is done below
                 lon_rad = std::atan2(src.source_y, src.source_x);
                ************************************************************/

                /* end of Exact solution */
            }
            break;

        case REGION_SPHERICAL: // NOLINT(bugprone-branch-clone)
            /*This case gets out of the switch statement and lets the longitude
             *be computed at the end of the routine with a single return statement
             *Conclusion:  Don't Remove this case or there won't be a good way
             *to skip the region test and this won't work very well.
             */
            break;

        default:
            //status = 32;
#if 0
            fprintf(stderr,"GC to GD: region error, region = %i line %d \n",region,__LINE__);
#endif
            break;
        }

        /*Since logitude calculation is common to all regions and requires lots of time,
        we'll just do it here to break interlock and hopefully have it occur
        during some of the function return bureaucracy*/

        //lon_rad = std::atan2(y, x);
    }

    //return status;

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -4,
    /*.display_name                =*/ "SEDRIS (c.h.)",
    /*.algo_author                 =*/ "Cameron Kellough?",
    /*.code_copyright              =*/ "SEDRIS",
    /*.license                     =*/ "\"This software was developed for use by the United States Government with unlimited rights.\"",
    /*.orig_impl_lang              =*/ "C++",
    /*.url                         =*/ "http://www.sedris.org/sdk_4.0.1/sdk_c.htm",
    /*.citation                    =*/ R"(sedris_c_sdk_4.1.0
file:src/lib/srm/src/lib/cpp_impl/srf_impl/srm_gc.cpp)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace shu_2010_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto tmp = ell.a2 * z2 + ell.b2 * w2;
    auto k = (w2 + z2) * (std::sqrt(tmp) - ell.a * ell.b) / tmp;

    for (int i = 1; i <= max_iterations; ++i)
    {
        k -= shu_2010_delta_k(w2, z2, k);
    }

    const auto p = ell.a + ell.b * k;
    const auto q = ell.b + ell.a * k;

    auto sin_lat = z * p;
    auto cos_lat = w * q * (1 - ell.f);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = k * fast_hypot(w * ell.b / p, z * ell.a / q);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_shu_2010_delta_k;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -7,
    /*.display_name                =*/ "Shu 2010 (x1)",
    /*.algo_author                 =*/ "C. Shu, et al.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.academia.edu/10319914/An_iterative_algorithm_to_compute_geodetic_coordinates",
    /*.citation                    =*/ R"(Chanfang Shu, Fei Li, An iterative algorithm to compute geodetic coordinates, Computers & Geosciences, Volume 36, Issue 9, 2010, Pages 1145-1149, ISSN 0098-3004, https://doi.org/10.1016/j.cageo.2010.02.004.)"
);

}
// }}}

namespace shu_2010_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto tmp = ell.a2 * z2 + ell.b2 * w2;
    auto k = (w2 + z2) * (std::sqrt(tmp) - ell.a * ell.b) / tmp;

    for (int i = 1; i <= max_iterations; ++i)
    {
        k -= shu_2010_delta_k(w2, z2, k);
    }

    const auto p = ell.a + ell.b * k;
    const auto q = ell.b + ell.a * k;

    auto sin_lat = z * p;
    auto cos_lat = w * q * (1 - ell.f);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = k * fast_hypot(w * ell.b / p, z * ell.a / q);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_shu_2010_delta_k;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Shu 2010 (x2)",
    /*.algo_author                 =*/ "C. Shu, et al.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.academia.edu/10319914/An_iterative_algorithm_to_compute_geodetic_coordinates",
    /*.citation                    =*/ R"(Chanfang Shu, Fei Li, An iterative algorithm to compute geodetic coordinates, Computers & Geosciences, Volume 36, Issue 9, 2010, Pages 1145-1149, ISSN 0098-3004, https://doi.org/10.1016/j.cageo.2010.02.004.)"
);

}
// }}}

namespace shu_2010_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto tmp = ell.a2 * z2 + ell.b2 * w2;
    auto k = (w2 + z2) * (std::sqrt(tmp) - ell.a * ell.b) / tmp;

    for (int i = 1; i <= max_iterations; ++i)
    {
        k -= shu_2010_delta_k(w2, z2, k);
    }

    const auto p = ell.a + ell.b * k;
    const auto q = ell.b + ell.a * k;

    auto sin_lat = z * p;
    auto cos_lat = w * q * (1 - ell.f);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = k * fast_hypot(w * ell.b / p, z * ell.a / q);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_shu_2010_delta_k;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -5,
    /*.display_name                =*/ "Shu 2010 (c.h.) (x1)",
    /*.algo_author                 =*/ "C. Shu, et al.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.academia.edu/10319914/An_iterative_algorithm_to_compute_geodetic_coordinates",
    /*.citation                    =*/ R"(Chanfang Shu, Fei Li, An iterative algorithm to compute geodetic coordinates, Computers & Geosciences, Volume 36, Issue 9, 2010, Pages 1145-1149, ISSN 0098-3004, https://doi.org/10.1016/j.cageo.2010.02.004.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace shu_2010_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto tmp = ell.a2 * z2 + ell.b2 * w2;
    auto k = (w2 + z2) * (std::sqrt(tmp) - ell.a * ell.b) / tmp;

    for (int i = 1; i <= max_iterations; ++i)
    {
        k -= shu_2010_delta_k(w2, z2, k);
    }

    const auto p = ell.a + ell.b * k;
    const auto q = ell.b + ell.a * k;

    auto sin_lat = z * p;
    auto cos_lat = w * q * (1 - ell.f);

    lat_rad = std::atan2(sin_lat, cos_lat);

#ifdef USE_CUSTOM_HT
    ht = k * fast_hypot(w * ell.b / p, z * ell.a / q);
#else
    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_shu_2010_delta_k;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Shu 2010 (c.h.) (x2)",
    /*.algo_author                 =*/ "C. Shu, et al.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.academia.edu/10319914/An_iterative_algorithm_to_compute_geodetic_coordinates",
    /*.citation                    =*/ R"(Chanfang Shu, Fei Li, An iterative algorithm to compute geodetic coordinates, Computers & Geosciences, Volume 36, Issue 9, 2010, Pages 1145-1149, ISSN 0098-3004, https://doi.org/10.1016/j.cageo.2010.02.004.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace sofair_2000
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto p = std::abs(z) / ell.ep2;
    const auto s = w2 / (ell.e2 * ell.ep2);
    //const auto q = p * p - ell.b2 + w2 / (ell.e2 * ell.ep2);
    const auto q = p * p - ell.b2 + s;

    const auto u = p / std::sqrt(q);
    const auto v = ell.b2 * u * u / q;

    //const auto P = 27 * ell.a2 * (w2) * z2 / (ell.ep2 * ell.ep2 * ell.ep2 * ell.ep2);
    const auto P = 27 * v * s / q;
    const auto Q_ = std::sqrt(P + 1) + std::sqrt(P);
    //const auto Q = std::pow(std::sqrt(P + q * q * q) + std::sqrt(P), 2.0/3.0);
    //const auto Q = std::pow(Q_, 2.0/3.0);
    const auto Q = std::cbrt(Q_ * Q_);
    //const auto Qp = std::pow(std::sqrt(P + q * q * q) - std::sqrt(P), 2.0/3.0);
    //const auto t = (q + Q + Qp) / 6;
    const auto t = (1 + Q + 1 / Q) / 6;
    //const auto c = std::sqrt(p2 - q + 2 * t);
    const auto c = std::sqrt(u * u - 1 + 2 * t);
    const auto w_ = (c - u) / 2;

    //const auto Z = std::copysign((c - p + std::sqrt(2 * p2 - q - 2 * t - 2 * p * c + 4 * std::sqrt(t * t + p2 * b2))) / 2, z);
    //const auto Z = std::copysign(std::sqrt(q), z) * (w_ + std::sqrt(std::sqrt(t * t + v) - u * w_ - t / 2 - 0.25));
    auto Z = std::sqrt(q) *
             (w_ + std::sqrt(std::sqrt(t * t + v) - u * w_ - t / 2 - 0.25));
    if (z < 0)
        Z = -Z;

    const auto Ne = ell.a * std::sqrt(1 + Z * Z * ell.ep2 / ell.b2);

    auto sin_lat = (ell.ep2 + 1) * (Z / Ne);

    // clamp to valid range
    if (sin_lat < -1)
        sin_lat = -1;
    else if (sin_lat > 1)
        sin_lat = 1;

    lat_rad = std::asin(sin_lat);

    //ht = ell.get_ht(w, z, lat_rad);
    const auto cos_lat = cos_from_sin(sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 0,
    /*.display_name                =*/ "Sofair 2000",
    /*.algo_author                 =*/ "I. Sofair",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.2514/2.4534",
    /*.citation                    =*/ R"(Sofair, I. (2000). Improved Method for Calculating Exact Geodetic Latitude and Altitude Revisited. Journal of Guidance Control and Dynamics - J GUID CONTROL DYNAM. 23. 369-369. 10.2514/2.4534.)"
);

}
// }}}

// Sudano (1997) solves a quartic in sin^2(lat) with the general solution of the quartic,
// which loses most of its digits to cancellation in double.  Writing b_1^2 - 4 * b_2^3 in
// factored form removes most of the non-finite results, but the mean error stays near 100 m.
// The terms of b_4 and b_5 are about 1/e^4, and they cancel down to a root between 0 and 1.
// So sudano_1997 and sudano_1997_customht stay inaccurate, and the Newton method of
// Appendix A, in the sudano_1997_x2 functions, is the accurate form.

namespace sudano_1997
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto w4 = w2 * w2;
    const auto z4 = z2 * z2;

    const auto a2 = ell.a2;
    const auto e2 = ell.e2;
    const auto a4 = a2 * a2;

    const auto a_0 = z4;
    const auto a_1 = -2 * ell.a2 * SQ(e2) * z2 - 2 * w2 * z2 - 2 * z4 - 2 * e2 * z4;
    // SDW: The paper's a_2 has -2 * a2 * e2 * w2, which doesn't follow from (13).
    const auto a_2 = a4 * POW4(e2) - 2 * a2 * SQ(e2) * w2 + w4 + 4 * a2 * SQ(e2) * z2
        + 2 * a2 * CB(e2) * z2 + 2 * w2 * z2 + 4 * e2 * w2 * z2 + z4 + 4 * e2 * z4
        + SQ(e2) * z4;
    const auto a_3 = -2 * a4 * POW4(e2) + 2 * a2 * SQ(e2) * w2 + 2 * a2 * CB(e2) * w2 - 2 * e2 * w4
        -2 * a2 * SQ(e2) * z2 - 4 * a2 * CB(e2) * z2 - 4 * e2 * w2 * z2 - 2 * SQ(e2) * w2 * z2
        -2 * e2 * z4 - 2 * SQ(e2) * z4;
    const auto a_4 = a4 * POW4(e2) - 2 * a2 * CB(e2) * w2 + SQ(e2) * w4 + 2 * a2 * CB(e2) * z2
        + 2 * SQ(e2) * w2 * z2 + SQ(e2) * z4;

    const auto b_1 = 2 * CB(a_2) - 9 * a_1 * a_2 * a_3 + 27 * a_0 * SQ(a_3) + 27 * SQ(a_1) * a_4 - 72 * a_0 * a_2 * a_4;
    const auto b_2 = SQ(a_2) - 3 * a_1 * a_3 + 12 * a_0 * a_4;
    const auto b_3 = std::cbrt(b_1 + std::sqrt(SQ(b_1) - 4 * CB(b_2)));

    // SDW: In b_4 and b_5, the paper writes cbrt(2 * b_2) for cbrt(2) * b_2 and
    // 3 * cbrt(2 * a_4) for 3 * cbrt(2) * a_4.  It also gives the cbrt(2) * b_2 term of b_5 a
    // plus sign.  These follow the general solution of the quartic instead.
    constexpr auto cbrt2 = std::cbrt(2.0);
    const auto b_4 = std::sqrt(
            SQ(a_3) / (4 * SQ(a_4))
            - 2 * a_2 / (3 * a_4)
            + cbrt2 * b_2 / (3 * a_4 * b_3)
            + b_3 / (3 * cbrt2 * a_4));
    const auto b_5 = SQ(a_3) / (2 * SQ(a_4))
        - 4 * a_2 / (3 * a_4)
        - cbrt2 * b_2 / (3 * a_4 * b_3)
        - b_3 / (3 * cbrt2 * a_4)
        + (CB(a_3) - 4 * a_2 * a_3 * a_4 + 8 * a_1 * SQ(a_4)) / (4 * CB(a_4) * b_4);

    const auto s2 = std::sqrt(b_5) / 2 - a_3 / (4 * a_4) - b_4 / 2;
    auto sin_lat = std::sqrt(s2);

    if (z < 0)
        sin_lat = -sin_lat;

    lat_rad = std::asin(sin_lat);

    const auto cos_lat = cos_from_sin(sin_lat);
#ifdef USE_CUSTOM_HT
    const auto abs_sin_lat = std::abs(sin_lat);
    ht = (std::abs(z) + w - ell.get_Rn(sin_lat) * (cos_lat + (1 - ell.e2) * abs_sin_lat)) /
         (cos_lat + abs_sin_lat); // (7)
#else
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Sudano 1997",
    /*.algo_author                 =*/ "J. Sudano",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1109/NAECON.1997.622711",
    /*.citation                    =*/ R"(J. J. Sudano, "An exact conversion from an Earth-centered coordinate system to latitude, longitude and altitude," Proceedings of the IEEE 1997 National Aerospace and Electronics Conference. NAECON 1997, Dayton, OH, USA, 1997, pp. 646-650 vol.2, doi: 10.1109/NAECON.1997.622711.)"
);

}
// }}}

namespace sudano_1997_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    const auto w4 = w2 * w2;
    const auto z4 = z2 * z2;

    const auto a2 = ell.a2;
    const auto e2 = ell.e2;
    const auto a4 = a2 * a2;

    const auto a_0 = z4;
    const auto a_1 = -2 * ell.a2 * SQ(e2) * z2 - 2 * w2 * z2 - 2 * z4 - 2 * e2 * z4;
    // SDW: The paper's a_2 has -2 * a2 * e2 * w2, which doesn't follow from (13).
    const auto a_2 = a4 * POW4(e2) - 2 * a2 * SQ(e2) * w2 + w4 + 4 * a2 * SQ(e2) * z2
        + 2 * a2 * CB(e2) * z2 + 2 * w2 * z2 + 4 * e2 * w2 * z2 + z4 + 4 * e2 * z4
        + SQ(e2) * z4;
    const auto a_3 = -2 * a4 * POW4(e2) + 2 * a2 * SQ(e2) * w2 + 2 * a2 * CB(e2) * w2 - 2 * e2 * w4
        -2 * a2 * SQ(e2) * z2 - 4 * a2 * CB(e2) * z2 - 4 * e2 * w2 * z2 - 2 * SQ(e2) * w2 * z2
        -2 * e2 * z4 - 2 * SQ(e2) * z4;
    const auto a_4 = a4 * POW4(e2) - 2 * a2 * CB(e2) * w2 + SQ(e2) * w4 + 2 * a2 * CB(e2) * z2
        + 2 * SQ(e2) * w2 * z2 + SQ(e2) * z4;

    const auto b_1 = 2 * CB(a_2) - 9 * a_1 * a_2 * a_3 + 27 * a_0 * SQ(a_3) + 27 * SQ(a_1) * a_4 - 72 * a_0 * a_2 * a_4;
    const auto b_2 = SQ(a_2) - 3 * a_1 * a_3 + 12 * a_0 * a_4;
    const auto b_3 = std::cbrt(b_1 + std::sqrt(SQ(b_1) - 4 * CB(b_2)));

    // SDW: In b_4 and b_5, the paper writes cbrt(2 * b_2) for cbrt(2) * b_2 and
    // 3 * cbrt(2 * a_4) for 3 * cbrt(2) * a_4.  It also gives the cbrt(2) * b_2 term of b_5 a
    // plus sign.  These follow the general solution of the quartic instead.
    constexpr auto cbrt2 = std::cbrt(2.0);
    const auto b_4 = std::sqrt(
            SQ(a_3) / (4 * SQ(a_4))
            - 2 * a_2 / (3 * a_4)
            + cbrt2 * b_2 / (3 * a_4 * b_3)
            + b_3 / (3 * cbrt2 * a_4));
    const auto b_5 = SQ(a_3) / (2 * SQ(a_4))
        - 4 * a_2 / (3 * a_4)
        - cbrt2 * b_2 / (3 * a_4 * b_3)
        - b_3 / (3 * cbrt2 * a_4)
        + (CB(a_3) - 4 * a_2 * a_3 * a_4 + 8 * a_1 * SQ(a_4)) / (4 * CB(a_4) * b_4);

    const auto s2 = std::sqrt(b_5) / 2 - a_3 / (4 * a_4) - b_4 / 2;
    auto sin_lat = std::sqrt(s2);

    if (z < 0)
        sin_lat = -sin_lat;

    lat_rad = std::asin(sin_lat);

    const auto cos_lat = cos_from_sin(sin_lat);
#ifdef USE_CUSTOM_HT
    const auto abs_sin_lat = std::abs(sin_lat);
    ht = (std::abs(z) + w - ell.get_Rn(sin_lat) * (cos_lat + (1 - ell.e2) * abs_sin_lat)) /
         (cos_lat + abs_sin_lat); // (7)
#else
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ 99,
    /*.display_name                =*/ "Sudano 1997 (c.h.)",
    /*.algo_author                 =*/ "J. Sudano",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1109/NAECON.1997.622711",
    /*.citation                    =*/ R"(J. J. Sudano, "An exact conversion from an Earth-centered coordinate system to latitude, longitude and altitude," Proceedings of the IEEE 1997 National Aerospace and Electronics Conference. NAECON 1997, Dayton, OH, USA, 1997, pp. 646-650 vol.2, doi: 10.1109/NAECON.1997.622711.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace sudano_1997_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The checked prologue handles the axis of rotation, where (A-6) and (A-7) are 0/0.
    auto s = std::sin(std::atan(z / ((1 - ell.e2) * w))); // (A-2), (A-3)

    for (int i = 1; i <= max_iterations; ++i)
    {
        // SDW: (A-4) has a / sqrt(1 - s^2), which omits e^2.
        const auto Rn = ell.get_Rn(s); // (A-4)
        const auto c = std::sqrt(1 - s * s); // (A-5)
        const auto N = c * c * ((z + ell.e2 * Rn * s) * c - w * s); // (A-6)
        const auto D = c * c * c * (ell.e2 * Rn / (1 - ell.e2 * s * s)) - w; // (A-7)
        s -= N / D; // (A-8)
    }

    lat_rad = std::asin(s); // (A-9)

    const auto cos_lat = cos_from_sin(s);
#ifdef USE_CUSTOM_HT
    const auto abs_s = std::abs(s);
    ht = (std::abs(z) + w - ell.get_Rn(s) * (cos_lat + (1 - ell.e2) * abs_s)) /
         (cos_lat + abs_s); // (7)
#else
    ht = ell.get_ht(w, z, s, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ 2,
    /*.display_name                =*/ "Sudano 1997 (x1)",
    /*.algo_author                 =*/ "J. Sudano",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1109/NAECON.1997.622711",
    /*.citation                    =*/ R"(J. J. Sudano, "An exact conversion from an Earth-centered coordinate system to latitude, longitude and altitude," Proceedings of the IEEE 1997 National Aerospace and Electronics Conference. NAECON 1997, Dayton, OH, USA, 1997, pp. 646-650 vol.2, doi: 10.1109/NAECON.1997.622711.)"
);

}
// }}}

namespace sudano_1997_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The checked prologue handles the axis of rotation, where (A-6) and (A-7) are 0/0.
    auto s = std::sin(std::atan(z / ((1 - ell.e2) * w))); // (A-2), (A-3)

    for (int i = 1; i <= max_iterations; ++i)
    {
        // SDW: (A-4) has a / sqrt(1 - s^2), which omits e^2.
        const auto Rn = ell.get_Rn(s); // (A-4)
        const auto c = std::sqrt(1 - s * s); // (A-5)
        const auto N = c * c * ((z + ell.e2 * Rn * s) * c - w * s); // (A-6)
        const auto D = c * c * c * (ell.e2 * Rn / (1 - ell.e2 * s * s)) - w; // (A-7)
        s -= N / D; // (A-8)
    }

    lat_rad = std::asin(s); // (A-9)

    const auto cos_lat = cos_from_sin(s);
#ifdef USE_CUSTOM_HT
    const auto abs_s = std::abs(s);
    ht = (std::abs(z) + w - ell.get_Rn(s) * (cos_lat + (1 - ell.e2) * abs_s)) /
         (cos_lat + abs_s); // (7)
#else
    ht = ell.get_ht(w, z, s, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Sudano 1997 (x2)",
    /*.algo_author                 =*/ "J. Sudano",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1109/NAECON.1997.622711",
    /*.citation                    =*/ R"(J. J. Sudano, "An exact conversion from an Earth-centered coordinate system to latitude, longitude and altitude," Proceedings of the IEEE 1997 National Aerospace and Electronics Conference. NAECON 1997, Dayton, OH, USA, 1997, pp. 646-650 vol.2, doi: 10.1109/NAECON.1997.622711.)"
);

}
// }}}

namespace sudano_1997_customht_x1
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The checked prologue handles the axis of rotation, where (A-6) and (A-7) are 0/0.
    auto s = std::sin(std::atan(z / ((1 - ell.e2) * w))); // (A-2), (A-3)

    for (int i = 1; i <= max_iterations; ++i)
    {
        // SDW: (A-4) has a / sqrt(1 - s^2), which omits e^2.
        const auto Rn = ell.get_Rn(s); // (A-4)
        const auto c = std::sqrt(1 - s * s); // (A-5)
        const auto N = c * c * ((z + ell.e2 * Rn * s) * c - w * s); // (A-6)
        const auto D = c * c * c * (ell.e2 * Rn / (1 - ell.e2 * s * s)) - w; // (A-7)
        s -= N / D; // (A-8)
    }

    lat_rad = std::asin(s); // (A-9)

    const auto cos_lat = cos_from_sin(s);
#ifdef USE_CUSTOM_HT
    const auto abs_s = std::abs(s);
    ht = (std::abs(z) + w - ell.get_Rn(s) * (cos_lat + (1 - ell.e2) * abs_s)) /
         (cos_lat + abs_s); // (7)
#else
    ht = ell.get_ht(w, z, s, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ 2,
    /*.display_name                =*/ "Sudano 1997 (c.h.) (x1)",
    /*.algo_author                 =*/ "J. Sudano",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1109/NAECON.1997.622711",
    /*.citation                    =*/ R"(J. J. Sudano, "An exact conversion from an Earth-centered coordinate system to latitude, longitude and altitude," Proceedings of the IEEE 1997 National Aerospace and Electronics Conference. NAECON 1997, Dayton, OH, USA, 1997, pp. 646-650 vol.2, doi: 10.1109/NAECON.1997.622711.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace sudano_1997_customht_x2
// {{{
{
#define USE_CUSTOM_HT

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    // SDW: The checked prologue handles the axis of rotation, where (A-6) and (A-7) are 0/0.
    auto s = std::sin(std::atan(z / ((1 - ell.e2) * w))); // (A-2), (A-3)

    for (int i = 1; i <= max_iterations; ++i)
    {
        // SDW: (A-4) has a / sqrt(1 - s^2), which omits e^2.
        const auto Rn = ell.get_Rn(s); // (A-4)
        const auto c = std::sqrt(1 - s * s); // (A-5)
        const auto N = c * c * ((z + ell.e2 * Rn * s) * c - w * s); // (A-6)
        const auto D = c * c * c * (ell.e2 * Rn / (1 - ell.e2 * s * s)) - w; // (A-7)
        s -= N / D; // (A-8)
    }

    lat_rad = std::asin(s); // (A-9)

    const auto cos_lat = cos_from_sin(s);
#ifdef USE_CUSTOM_HT
    const auto abs_s = std::abs(s);
    ht = (std::abs(z) + w - ell.get_Rn(s) * (cos_lat + (1 - ell.e2) * abs_s)) /
         (cos_lat + abs_s); // (7)
#else
    ht = ell.get_ht(w, z, s, cos_lat);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -2,
    /*.display_name                =*/ "Sudano 1997 (c.h.) (x2)",
    /*.algo_author                 =*/ "J. Sudano",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://doi.org/10.1109/NAECON.1997.622711",
    /*.citation                    =*/ R"(J. J. Sudano, "An exact conversion from an Earth-centered coordinate system to latitude, longitude and altitude," Proceedings of the IEEE 1997 National Aerospace and Electronics Conference. NAECON 1997, Dayton, OH, USA, 1997, pp. 646-650 vol.2, doi: 10.1109/NAECON.1997.622711.)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace turner_2013
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // p == a/b-1
    // a/b == 1/(1-f)
    const auto p = 1 / (1 - ell.f) - 1;
    ht = 0;
    double lat_c = 0;

    const auto r = std::sqrt(w2 + z2);
    const auto h0 = r - ell.b;
    const auto lat0 = 2 * std::atan2(r - w, z);

    ht += h0;
    lat_c += lat0;

    const auto cos_lat0 = std::cos(lat0);
    const auto cos2_lat0 = cos_lat0 * cos_lat0;
    const auto cos4_lat0 = POW4(cos_lat0);
    const auto cos6_lat0 = POW6(cos_lat0);

    const auto h0pb = h0 + ell.b;
    const auto h0mb = h0 - ell.b;
    const auto h0m3b = h0 - 3 * ell.b;

    const auto sin_2lat0 = std::sin(2 * lat0);
    const auto sin2_2lat0 = sin_2lat0 * sin_2lat0;

    const auto C1 = -4 * CB(h0) + 37 * CB(ell.b) - 66 * ell.b2 * h0 + 33 * ell.b * h0 * h0;
    const auto C2 = CB(h0) - 31 * CB(ell.b) + 75 * ell.b2 * h0 - 33 * ell.b * h0 * h0;
    // SDW: Table 1 has 3 * h0 * h0 here, which doesn't satisfy (6) at O(p^3).
    const auto C3 = 3 * ell.b * (ell.b2 + h0 * h0 - 6 * ell.b * h0);
    const auto C4 = 139 * CB(ell.b) - 5 * CB(h0) + 49 * ell.b * h0 * h0 - 143 * ell.b2 * h0;
    const auto C5 = CB(h0) - 127 * CB(ell.b) + 163 * ell.b2 * h0 - 45 * ell.b * h0 * h0;
    const auto C6 = 4 * ell.b * (-10 * ell.b * h0 + h0 * h0 + 5 * ell.b2);
    const auto C7 = 4 * POW4(h0) + 118 * POW4(ell.b) + 198 * ell.b2 * h0 * h0 - 266 * CB(ell.b) * h0 - 54 * ell.b * CB(h0);
    const auto C8 = -155 * POW4(ell.b) - 2 * POW4(h0) + 67 * ell.b * CB(h0) + 421 * CB(ell.b) * h0 - 315 * ell.b2 * h0 * h0;
    // SDW: Table 1 has 135 * b^3 * h0^2, whose degree is 5 instead of 4.
    const auto C9 = 49 * POW4(ell.b) - 15 * ell.b * CB(h0) - 185 * CB(ell.b) * h0
        + 135 * ell.b2 * h0 * h0;
    const auto C10 = 2 * ell.b2 * (10 * ell.b * h0 - 5 * h0 * h0 - ell.b2);

    const auto h1 = -ell.b * cos2_lat0;
    const auto lat1 = (ell.b - h0) * sin_2lat0 / (2 * h0pb);
    ht += p * h1;
    lat_c += p * lat1;

    const auto h2 = -ell.b * h0m3b * sin2_2lat0 / (8 * h0pb);
    const auto lat2 = (h0 * h0 - 4 * ell.b * h0 + 3 * ell.b2) * std::sin(4 * lat0) / (8 * h0pb * h0pb) + sin_2lat0 / 4;
    ht += p * p * h2;
    lat_c += p * p * lat2;

    const auto h3 = ell.b * sin2_2lat0 * (h0m3b * h0m3b * cos2_lat0 + 4 * ell.b * h0mb) / (8 * h0pb * h0pb);
    const auto lat3 = sin_2lat0 * (C1 * cos4_lat0 + C2 * cos2_lat0 + C3) / (6 * CB(h0pb));
    ht += CB(p) * h3;
    lat_c += CB(p) * lat3;

    const auto h4 = ell.b * sin2_2lat0 * (C4 * cos4_lat0 + C5 * cos2_lat0 + C6) / (32 * CB(h0pb));
    const auto lat4 = sin_2lat0 * (C7 * cos6_lat0 + C8 * cos4_lat0 + C9 * cos2_lat0 + C10) / (4 * POW4(h0pb));
    ht += POW4(p) * h4;
    lat_c += POW4(p) * lat4;

    // SDW: The paper's conversion, atan(cos(lat_c) / (a / b * sin(lat_c))), is inverted.
    auto sin_lat = std::sin(lat_c);
    auto cos_lat = std::cos(lat_c);
    cos_lat *= (1 - ell.f);

    lat_rad = std::atan2(sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -6,
    /*.display_name                =*/ "Turner 2013",
    /*.algo_author                 =*/ "J. Turner, T. Elgohary",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/269038945_A_Simple_Perturbation_Algorithm_for_Inverting_the_Cartesian_to_Geodic_Transformation",
    /*.citation                    =*/ R"(Turner, James & Elgohary, Tarek. (2013). A Simple Perturbation Algorithm for Inverting the Cartesian to Geodic Transformation..)"
);

}
// }}}

namespace vermeille_2004
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto p = w2 / ell.a2;
    const auto q = (1 - ell.e2) * z2 / ell.a2;
    const auto r = (p + q - e4) / 6;
    const auto r3 = CB(r);

    const auto s = 0.25 * e4 * p * q / r3;
    const auto t = std::cbrt(1 + s + std::sqrt(s * (2 + s)));

    const auto u = r * (1 + t + 1 / t);
    const auto v = std::sqrt(u * u + e4 * q);
    const auto w_ = 0.5 * ell.e2 * (u + v - q) / v;
    const auto k = std::sqrt(u + v + w_ * w_) - w_;

    const auto D = k * w / (k + ell.e2);
    const auto tmp = fast_hypot(D, z);

    lat_rad = 2 * std::atan2(z, D + tmp);

#ifdef USE_CUSTOM_HT
    ht = ((k - (1 - ell.e2)) / k) * tmp;
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Vermeille 2004",
    /*.algo_author                 =*/ "H. Vermeille",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/s00190-004-0375-4",
    /*.citation                    =*/ R"(Vermeille, H. Journal of Geodesy (2004) 78: 94. https://doi.org/10.1007/s00190-004-0375-4)"
);

}
// }}}

namespace vermeille_2004_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto p = w2 / ell.a2;
    const auto q = (1 - ell.e2) * z2 / ell.a2;
    const auto r = (p + q - e4) / 6;
    const auto r3 = CB(r);

    const auto s = 0.25 * e4 * p * q / r3;
    const auto t = std::cbrt(1 + s + std::sqrt(s * (2 + s)));

    const auto u = r * (1 + t + 1 / t);
    const auto v = std::sqrt(u * u + e4 * q);
    const auto w_ = 0.5 * ell.e2 * (u + v - q) / v;
    const auto k = std::sqrt(u + v + w_ * w_) - w_;

    const auto D = k * w / (k + ell.e2);
    const auto tmp = fast_hypot(D, z);

    lat_rad = 2 * std::atan2(z, D + tmp);

#ifdef USE_CUSTOM_HT
    ht = ((k - (1 - ell.e2)) / k) * tmp;
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Vermeille 2004 (c.h.)",
    /*.algo_author                 =*/ "H. Vermeille",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/s00190-004-0375-4",
    /*.citation                    =*/ R"(Vermeille, H. Journal of Geodesy (2004) 78: 94. https://doi.org/10.1007/s00190-004-0375-4)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace vermeille_2011
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto p = w2 / ell.a2;
    const auto q = (z2 / ell.a2) * (1 - ell.e2);
    const auto r = (p + q - e4) / 6;
    const auto r3 = CB(r);

    const auto e4pq = e4 * p * q;
    //const auto sqrt_e4pq = ell.e2 * std::sqrt(p * q);
    const auto sqrt_e4pq = ell.e2 * (1 - ell.f) * std::abs(z) * w / ell.a2;

    const auto tmp1 = 8 * r3 + e4pq;

    // outside the evolute
    if (tmp1 > 0)
    {
        const auto tmp2 = std::sqrt(tmp1);

        const auto u = r + 0.5 * std::cbrt(SQ(tmp2 + sqrt_e4pq)) +
                       0.5 * std::cbrt(SQ(tmp2 - sqrt_e4pq));

        const auto v = std::sqrt(u * u + e4 * q);
        const auto w_ = 0.5 * ell.e2 * ((u + v) - q) / v;
        const auto k = (u + v) / (std::sqrt(w_ * w_ + u + v) + w_);
        const auto D = k * w / (k + ell.e2);

        const auto tmp3 = fast_hypot(D, z);
        lat_rad = 2 * std::atan2(z, tmp3 + D);
#ifdef USE_CUSTOM_HT
        //ht = (k + ell.e2 - 1) * tmp3 / k;
        ht = (k - (1 - ell.e2)) * tmp3 / k;
#endif
    }
    // inside the evolute and not in the singular disc
    else // tmp1 <= 0
    {
        if (q != 0)
        {
            const auto tmp2_neg = std::sqrt(-tmp1);

            const auto tmp4 = 2 * std::atan2(sqrt_e4pq,
                                             tmp2_neg + std::sqrt(-8 * r3)) / 3;
            //const auto u = -4 * r * std::sin(tmp4) * std::cos(std::numbers::pi / 6 + tmp4);
            /*
            https://www.wolframalpha.com/input/?i=-4+*+sin(x)+*+cos(pi%2F6+%2B+x)
            -4 * sin(x) * cos(π/6 + x) == 1 - 2 * sin(2*x + π/6)
            */
            const auto u = r * (1 - 2 * sin(2 * tmp4 + std::numbers::pi / 6));

            const auto v = std::sqrt(u * u + e4 * q);
            const auto w_ = 0.5 * ell.e2 * ((u + v) - q) / v;
            const auto k = (u + v) / (std::sqrt(w_ * w_ + (u + v)) + w_);
            const auto D = k * w / (k + ell.e2);

            const auto tmp3 = fast_hypot(D, z);
            lat_rad = 2 * std::atan2(z, tmp3 + D);
#ifdef USE_CUSTOM_HT
            //ht = (k + ell.e2 - 1) * tmp3 / k;
            ht = (k - (1 - ell.e2)) * tmp3 / k;
#endif
        }
        // in the singular disc
        else // if (q == 0 && p <= e2*e2)
        {
            const auto tmp3 = std::sqrt(ell.e2 - p);
            lat_rad = 2 * std::atan2(std::sqrt(e4 - p),
                                     ell.e * tmp3 + (1 - ell.f) * std::sqrt(p));
#ifdef USE_CUSTOM_HT
            ht = -ell.a * (1 - ell.f) * tmp3 / ell.e;
#endif
        }
    }

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Vermeille 2011",
    /*.algo_author                 =*/ "H. Vermeille",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/s00190-010-0419-x",
    /*.citation                    =*/ R"(Vermeille, H. J Geod (2011) 85: 105. https://doi.org/10.1007/s00190-010-0419-x)"
);

}
// }}}

namespace vermeille_2011_customht
// {{{
{
#define USE_CUSTOM_HT

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto e4 = ell.e2 * ell.e2;

    const auto p = w2 / ell.a2;
    const auto q = (z2 / ell.a2) * (1 - ell.e2);
    const auto r = (p + q - e4) / 6;
    const auto r3 = CB(r);

    const auto e4pq = e4 * p * q;
    //const auto sqrt_e4pq = ell.e2 * std::sqrt(p * q);
    const auto sqrt_e4pq = ell.e2 * (1 - ell.f) * std::abs(z) * w / ell.a2;

    const auto tmp1 = 8 * r3 + e4pq;

    // outside the evolute
    if (tmp1 > 0)
    {
        const auto tmp2 = std::sqrt(tmp1);

        const auto u = r + 0.5 * std::cbrt(SQ(tmp2 + sqrt_e4pq)) +
                       0.5 * std::cbrt(SQ(tmp2 - sqrt_e4pq));

        const auto v = std::sqrt(u * u + e4 * q);
        const auto w_ = 0.5 * ell.e2 * ((u + v) - q) / v;
        const auto k = (u + v) / (std::sqrt(w_ * w_ + u + v) + w_);
        const auto D = k * w / (k + ell.e2);

        const auto tmp3 = fast_hypot(D, z);
        lat_rad = 2 * std::atan2(z, tmp3 + D);
#ifdef USE_CUSTOM_HT
        //ht = (k + ell.e2 - 1) * tmp3 / k;
        ht = (k - (1 - ell.e2)) * tmp3 / k;
#endif
    }
    // inside the evolute and not in the singular disc
    else // tmp1 <= 0
    {
        if (q != 0)
        {
            const auto tmp2_neg = std::sqrt(-tmp1);

            const auto tmp4 = 2 * std::atan2(sqrt_e4pq,
                                             tmp2_neg + std::sqrt(-8 * r3)) / 3;
            //const auto u = -4 * r * std::sin(tmp4) * std::cos(std::numbers::pi / 6 + tmp4);
            /*
            https://www.wolframalpha.com/input/?i=-4+*+sin(x)+*+cos(pi%2F6+%2B+x)
            -4 * sin(x) * cos(π/6 + x) == 1 - 2 * sin(2*x + π/6)
            */
            const auto u = r * (1 - 2 * sin(2 * tmp4 + std::numbers::pi / 6));

            const auto v = std::sqrt(u * u + e4 * q);
            const auto w_ = 0.5 * ell.e2 * ((u + v) - q) / v;
            const auto k = (u + v) / (std::sqrt(w_ * w_ + (u + v)) + w_);
            const auto D = k * w / (k + ell.e2);

            const auto tmp3 = fast_hypot(D, z);
            lat_rad = 2 * std::atan2(z, tmp3 + D);
#ifdef USE_CUSTOM_HT
            //ht = (k + ell.e2 - 1) * tmp3 / k;
            ht = (k - (1 - ell.e2)) * tmp3 / k;
#endif
        }
        // in the singular disc
        else // if (q == 0 && p <= e2*e2)
        {
            const auto tmp3 = std::sqrt(ell.e2 - p);
            lat_rad = 2 * std::atan2(std::sqrt(e4 - p),
                                     ell.e * tmp3 + (1 - ell.f) * std::sqrt(p));
#ifdef USE_CUSTOM_HT
            ht = -ell.a * (1 - ell.f) * tmp3 / ell.e;
#endif
        }
    }

#ifdef USE_CUSTOM_HT
#else
    ht = ell.get_ht(w, z, lat_rad);
#endif
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Vermeille 2011 (c.h.)",
    /*.algo_author                 =*/ "H. Vermeille",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://link.springer.com/article/10.1007/s00190-010-0419-x",
    /*.citation                    =*/ R"(Vermeille, H. J Geod (2011) 85: 105. https://doi.org/10.1007/s00190-010-0419-x)"
);

#undef USE_CUSTOM_HT
}
// }}}

namespace wu_2003_x1
// {{{
{

constexpr int max_iterations = 1;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    const auto A = ell.b * z;
    const auto B = 2 * ell.a * w;
    constexpr auto C = 2 * ell.a2 * ell.e2;

    // SDW: NaNs at the poles
    //const auto tan_lat_0 = z / ((1 - ell.f) * w);

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.f);

    /*
    ** +- sqrt(1+cot^2) == 1/sin
    ** -1/tan + 1/sin = tan(x/2)
    ** 2*atan(tan(x/2)) == x
    */
    normalize(cos_lat, sin_lat);

    // SDW: NaNs at the equator
    //auto t = -1 / tan_lat_0 + 1 / sin_lat;
    auto t = (1 - cos_lat) / sin_lat;

    for (int i = 1; i <= max_iterations; ++i)
    {
        t -= wu_2003_delta_t(A, B, C, t);
    }

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    sin_lat = 2 * t;
    cos_lat = (1 - t * t) * (1 - ell.f);

    // 2 * tan(x/2) / (1 - tan(x/2)^2) == tan(x)
    // https://www.wolframalpha.com/input/?i=2+*+tan(x%2F2)+%2F+(1+-+tan(x%2F2)%5E2),+tan(x)

    lat_rad = std::atan2(sin_lat, cos_lat);

    // SDW: This is not accurate.
    //auto tan_lat = 2 * t / ((1 - ell.f) * (1 - t * t));
    // std::sqrt(1 + 1 / (tan_lat * tan_lat)) == 1 / std::abs(sin_lat);
    //ht = std::copysign(z - ell.b * 2 * t / (1 + t * t), lat_rad) * std::sqrt(1 + 1 / (tan_lat * tan_lat));
    // SDW: This is not accurate.
    //ht = std::copysign(z - ell.b * 2 * t / (1 + t * t), lat_rad) / std::abs(sin_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_wu_2003_delta_t;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ 2,
    /*.display_name                =*/ "Wu 2003 (x1)",
    /*.algo_author                 =*/ "Y. Wu, et al.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/3003672_Algorithm_of_Earth-Centered_Earth-Fixed_Coordinates_to_Geodetic_Coordinates",
    /*.citation                    =*/ R"(https://ieeexplore.ieee.org/document/1261144/
Wu, Yuanxin & Wang, Ping & Hu, Xiaoping. (2003). Algorithm of Earth-Centered Earth-Fixed Coordinates to Geodetic Coordinates. Aerospace and Electronic Systems, IEEE Transactions on. 39. 1457 - 1461. 10.1109/TAES.2003.1261144.)"
);

}
// }}}

namespace wu_2003_x2
// {{{
{

constexpr int max_iterations = 2;

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS_CHECKED

    const auto A = ell.b * z;
    const auto B = 2 * ell.a * w;
    constexpr auto C = 2 * ell.a2 * ell.e2;

    // SDW: NaNs at the poles
    //const auto tan_lat_0 = z / ((1 - ell.f) * w);

    auto sin_lat = z;
    auto cos_lat = w * (1 - ell.f);

    /*
    ** +- sqrt(1+cot^2) == 1/sin
    ** -1/tan + 1/sin = tan(x/2)
    ** 2*atan(tan(x/2)) == x
    */
    normalize(cos_lat, sin_lat);

    // SDW: NaNs at the equator
    //auto t = -1 / tan_lat_0 + 1 / sin_lat;
    auto t = (1 - cos_lat) / sin_lat;

    for (int i = 1; i <= max_iterations; ++i)
    {
        t -= wu_2003_delta_t(A, B, C, t);
    }

    // https://en.wikipedia.org/wiki/Tangent_half-angle_formula
    sin_lat = 2 * t;
    cos_lat = (1 - t * t) * (1 - ell.f);

    // 2 * tan(x/2) / (1 - tan(x/2)^2) == tan(x)
    // https://www.wolframalpha.com/input/?i=2+*+tan(x%2F2)+%2F+(1+-+tan(x%2F2)%5E2),+tan(x)

    lat_rad = std::atan2(sin_lat, cos_lat);

    // SDW: This is not accurate.
    //auto tan_lat = 2 * t / ((1 - ell.f) * (1 - t * t));
    // std::sqrt(1 + 1 / (tan_lat * tan_lat)) == 1 / std::abs(sin_lat);
    //ht = std::copysign(z - ell.b * 2 * t / (1 + t * t), lat_rad) * std::sqrt(1 + 1 / (tan_lat * tan_lat));
    // SDW: This is not accurate.
    //ht = std::copysign(z - ell.b * 2 * t / (1 + t * t), lat_rad) / std::abs(sin_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = lines_wu_2003_delta_t;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ true,
    /*.ilog10_mean_dist_err        =*/ -4,
    /*.display_name                =*/ "Wu 2003 (x2)",
    /*.algo_author                 =*/ "Y. Wu, et al.",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/3003672_Algorithm_of_Earth-Centered_Earth-Fixed_Coordinates_to_Geodetic_Coordinates",
    /*.citation                    =*/ R"(https://ieeexplore.ieee.org/document/1261144/
Wu, Yuanxin & Wang, Ping & Hu, Xiaoping. (2003). Algorithm of Earth-Centered Earth-Fixed Coordinates to Geodetic Coordinates. Aerospace and Electronic Systems, IEEE Transactions on. 39. 1457 - 1461. 10.1109/TAES.2003.1261144.)"
);

}
// }}}

namespace zhang_2005
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    // Eq.(9);
    const auto alpha = w2 / ell.a2 + z2 / ell.b2;
    const auto beta = w2 / ell.b2 + z2 / ell.a2;
    //const auto gamma = ell.b / ell.a + ell.a / ell.b;
    constexpr auto gamma = (1 - ell.f) + 1 / (1 - ell.f);
    constexpr auto gamma2 = gamma * gamma;
    constexpr auto gamma4 = gamma2 * gamma2;

    // Eq.(11);
    const auto p = 2 - beta - gamma2 / 2;
    const auto q = beta * gamma - (2 / gamma) * (alpha + beta);
    const auto r = 1 + beta - (gamma2 / 4) * (2 + beta) + gamma4 / 16;

    //Algebra prediction begain
    //Eq.(20)
    const auto G = (4 + beta - gamma2) / 12;
    const auto G2 = G * G;
    const auto G3 = G * G * G;

    const auto es = -((alpha + beta) * (alpha + beta) / gamma2 - alpha * beta) /
                    32;
    //Eq.(19)
    const auto E = -G2;
    const auto F = G3 + es;
    //Eq.(21)
    auto E3F2 = es * (es + 2 * G3);
    // theoretically, E3F2>=0; but sometimes E3F2 numerical value is negative
    // in multivalue region.
    E3F2 = std::abs(E3F2);
    // theoretically, F+std::sqrt(E3F2)>=0; but sometimes F+std::sqrt(E3F2) numerical value is negative
    auto m = std::cbrt(std::abs(F + std::sqrt(E3F2)));
    // theoretically, F-std::sqrt(E3F2)>=0; but sometimes F-std::sqrt(E3F2) numerical value is negative
    m = m - E / m;
    // theoretically, -m-p/6>=0; but sometimes -m-p/6 numerical value is negative
    const auto s0 = std::abs(-m - p / 6);
    // theoretically, u+v=std::sqrt((p/2+2*s0)^2-r)-p/2-s0 >=0;
    const auto uv = std::sqrt(std::abs(std::sqrt(std::abs(
                    (p / 2 + 2 * s0) * (p / 2 + 2 * s0) - r)) - p / 2 - s0));
    // theoretically, (p/2+2*s0)^2-r>=0;
    //auto t0 = -sign(q) * std::sqrt(s0) + uv;
    auto t0 = -std::copysign(std::sqrt(s0), q) + uv;
    //Algebra prediction end

    // sometimes the Algebra prediction t exists numerical value error, but we
    // can see this t as a good initial value and get a new solution from the
    // basic quartic equation untill the process converges satisfactorily.
    // The author find that only once iteration, the new solution is precision
    // and satisfy our application to 1 mm over geodetic height range from
    // -6x10^6 to 10^10 m.

    //Algebra correction begin
    t0 = std::sqrt(-p / 2 + std::sqrt(p * p - 4 * (q * t0 + r)) / 2);
    //Algebra correction end

    //eigenvalue or eigen-root that we publish
    const auto lmt = t0 - gamma / 2;

    const auto w0 = w * (ell.a / (ell.a + ell.b * lmt));
    const auto z0 = z * (ell.b / (ell.b + ell.a * lmt));

    auto sin_lat = z0;
    auto cos_lat = w0 * (1 - ell.e2);

    lat_rad = std::atan2(sin_lat, cos_lat); //[-π/2,+π/2]

    // SDW: this is not accurate enough
    //ht = sign(lmt) * hypot(x - x0, y - y0, z - z0);
    //ht = std::copysign(hypot(x - x0, y - y0, z - z0), lmt);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Zhang 2005",
    /*.algo_author                 =*/ "CD. Zhang, et al.",
    /*.code_copyright              =*/ "CD. Zhang, et al.",
    /*.license                     =*/ "Unknown",
    /*.orig_impl_lang              =*/ "MATLAB",
    /*.url                         =*/ "https://link.springer.com/article/10.1007%2Fs00190-005-0487-5",
    /*.citation                    =*/ R"(Zhang, CD., Hsu, H., Wu, X. et al. J Geodesy (2005) 79: 413. https://doi.org/10.1007/s00190-005-0487-5)"
);

}
// }}}

namespace zhu_1993
// {{{
{

constexpr int line_begin = __LINE__;
inline void ecef_to_geodetic(const double x, const double y, const double z,
                             double& lat_rad, double& lon_rad, double& ht) noexcept
{
COMMON_FIRST_DECLS

    constexpr auto l = ell.e2 / 2;
    constexpr auto l2 = l * l;
    const auto m = w2 / ell.a2;
    //const auto n = SQ(z * (1 - ell.e2) / ell.b);
    //const auto n = z2 * SQ((1 - ell.e2)) / ell.b2;
    //const auto n = (z2 / ell.a2) * (1 - ell.e2); // (1-e2) / a2 == 1/(Rp²)
    const auto n = (1 - ell.e2) * z2 / ell.a2;

    const auto i = -(2 * l2 + m + n) / 2;
    const auto k = l2 * (l2 - m - n);

    const auto mnl2 = m * n * l2;
    const auto q = CB(m + n - 4 * l2) / 216 + mnl2;

    const auto D = std::sqrt((2 * q - mnl2) * mnl2);
    const auto Beta = i / 3 - std::cbrt(q + D) - std::cbrt(q - D);
    // (Beta - i) / 2 might be negative
    const auto t = std::sqrt(std::sqrt(Beta * Beta - k) - (Beta + i) / 2) -
                   std::copysign(std::sqrt(std::max(0.0, (Beta - i) / 2)),
                                 m - n);

    auto sin_lat = z;
    auto cos_lat = w * (t - l) / (t + l);

    lat_rad = std::atan2(sin_lat, cos_lat);

    normalize(cos_lat, sin_lat);
    ht = ell.get_ht(w, z, sin_lat, cos_lat);
}
constexpr int line_end = __LINE__;

constexpr int lines_extra = 0;

const auto func_info = func_info_t(
    /*.func                        =*/ ecef_to_geodetic,
    /*.num_lines                   =*/ line_end - line_begin + lines_extra,
    /*.needs_code_for_corner_cases =*/ false,
    /*.ilog10_mean_dist_err        =*/ -9,
    /*.display_name                =*/ "Zhu 1993",
    /*.algo_author                 =*/ "Jijie Zhu",
    /*.code_copyright              =*/ "Steven Ward",
    /*.license                     =*/ "MPL-2.0",
    /*.orig_impl_lang              =*/ "None",
    /*.url                         =*/ "https://www.researchgate.net/publication/245432223_Exact_Conversion_of_Earth-Centered_Earth-Fixed_Coordinates_to_Geodetic_Coordinates",
    /*.citation                    =*/ R"(https://arc.aiaa.org/doi/10.2514/3.21016
https://ieeexplore.ieee.org/document/303772/
Zhu, Jijie. (1993). Exact Conversion of Earth-Centered Earth-Fixed Coordinates to Geodetic Coordinates. Journal of Guidance Control and Dynamics - J GUID CONTROL DYNAM. 16. 389-391. 10.2514/3.21016.)"
);

}
// }}}

#undef SQ
#undef CB
#undef POW4
#undef POW5
#undef POW6
#undef COMMON_FIRST_DECLS
#undef COMMON_FIRST_DECLS_CHECKED
