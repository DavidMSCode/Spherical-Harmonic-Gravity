// SHG.tpp - Template implementations for Spherical Harmonic Gravity

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <mutex>

namespace SHG {
namespace detail {

    template <typename Scalar>
    constexpr Scalar half_pi = static_cast<Scalar>(1.57079632679489661923132169163975144L);

    template <typename Scalar, typename Buffer>
    void prepare_legendre(int l_max, int m_max, Scalar phi, Buffer& P)
    {
        // Warning about numerical stability for high orders
        static std::once_flag high_order_warning;
        if (m_max > 1900 || l_max > 1900) {
            std::call_once(high_order_warning, [] {
                std::cerr << "WARNING: Computing normalized Associated Legendre Functions (ALFs) with degree/order > 1900." << std::endl;
                std::cerr << "         Results may be numerically unstable. Consider limiting computations to" << std::endl;
                std::cerr << "         degree/order ≤ 1900 for reliable results." << std::endl;
            });
        }

        // theta = colatitude
        const Scalar theta = half_pi<Scalar> - phi;
        const Scalar u = std::sin(theta);
        const Scalar t = std::cos(theta);

        if (m_max > l_max)
            m_max = l_max;
        if (l_max < 0 || m_max < 0) {
            P.clear();
            return;
        }

        const int cols = m_max + 1;
        if constexpr (std::is_same_v<Buffer, std::vector<Scalar>>) {
            P.resize(static_cast<std::size_t>(l_max + 1) * cols);
            for (int l = 0; l <= std::min(l_max, m_max - 1); ++l) {
                P[static_cast<std::size_t>(l) * cols + l + 1] = Scalar{0};
            }
        } else {
            P.assign(l_max + 1, std::vector<Scalar>(cols));
        }

        auto at = [&](int l, int m) -> Scalar& {
            if constexpr (std::is_same_v<Buffer, std::vector<Scalar>>) {
                return P[static_cast<std::size_t>(l) * cols + m];
            } else {
                return P[l][m];
            }
        };

        // sectoral seeds
        at(0, 0) = Scalar{1};
        if (l_max >= 1 && m_max >= 1)
        {
            at(1, 1) = std::sqrt(Scalar{3}) * u;
        }
        for (int l = 2; l <= l_max && l <= m_max; ++l)
        {
            at(l, l) = std::sqrt((Scalar{2} * l + Scalar{1}) / (Scalar{2} * l)) * u * at(l - 1, l - 1);
        }

        // columns (fixed m), increasing degree l
        for (int m = 0; m <= m_max; ++m)
        {
            if (m + 1 <= l_max)
            {
                at(m + 1, m) = std::sqrt(Scalar{2} * m + Scalar{3}) * t * at(m, m);
            }
            for (int l = m + 2; l <= l_max; ++l)
            {
                const Scalar anm = std::sqrt(((Scalar{2} * l - Scalar{1}) * (Scalar{2} * l + Scalar{1})) / ((l - m) * (l + m)));
                const Scalar bnm = std::sqrt(((Scalar{2} * l + Scalar{1}) * (l + m - Scalar{1}) * (l - m - Scalar{1})) /
                                             ((l - m) * (l + m) * (Scalar{2} * l - Scalar{3})));
                at(l, m) = anm * t * at(l - 1, m) - bnm * at(l - 2, m);
            }
        }

    }

    template <typename Scalar>
    void prepare_tangent(int m_max, Scalar phi, std::vector<Scalar>& mTan)
    {
        const size_t needed = static_cast<size_t>(m_max + 1);

        if (mTan.size() != needed) {
            mTan.resize(needed);
        }
        std::fill(mTan.begin(), mTan.end(), Scalar{0});

        mTan[0] = Scalar{0}; // 0*Tan(phi) = 0
        if (m_max >= 1)
        {
            mTan[1] = std::tan(phi); // Tan(1*phi) = std::tan(phi)
        }
        for (int m = 2; m <= m_max; ++m)
        {
            mTan[m] = mTan[m - 1] + mTan[1];
        }
    }

    template <typename Scalar>
    void prepare_longitude(int m_max, Scalar lambda, std::vector<Scalar>& sinL, std::vector<Scalar>& cosL)
    {
        const size_t needed = static_cast<size_t>(m_max + 1);

        if (sinL.size() != needed) {
            sinL.resize(needed);
        }
        if (cosL.size() != needed) {
            cosL.resize(needed);
        }
        std::fill(sinL.begin(), sinL.end(), Scalar{0});
        std::fill(cosL.begin(), cosL.end(), Scalar{0});

        sinL[0] = Scalar{0}; // sin(0*lambda) = 0
        cosL[0] = Scalar{1}; // cos(0*lambda) = 1

        if (m_max >= 1)
        {
            sinL[1] = std::sin(lambda);
            cosL[1] = std::cos(lambda);
        }
        for (int m = 2; m <= m_max; ++m)
        {
            sinL[m] = 2 * cosL[1] * sinL[m - 1] - sinL[m - 2];
            cosL[m] = 2 * cosL[1] * cosL[m - 1] - cosL[m - 2];
        }
    }

    template <typename Scalar>
    std::array<Scalar, 3> to_geocentric(Scalar x, Scalar y, Scalar z)
    {
        Scalar r = std::sqrt(x * x + y * y + z * z);
        Scalar phi_gc = std::asin(z / r); // geocentric latitude
        Scalar lambda = std::atan2(y, x); // longitude
        if (lambda < 0)
        {
            lambda += 4 * half_pi<Scalar>; // Normalize to [0, 2π]
        }
        else if (lambda >= 4 * half_pi<Scalar>)
        {
            lambda -= 4 * half_pi<Scalar>; // Normalize to [0, 2π]
        }
        return {r, phi_gc, lambda};
    }

    template <typename T, typename Scalar, typename CScalar, typename SScalar, typename Legendre>
    T sum_acceleration(Scalar r, Scalar phi, Scalar lambda, int l_max, int m_max,
                       const std::vector<std::vector<CScalar>>& C,
                       const std::vector<std::vector<SScalar>>& S, Scalar a, Scalar GM,
                       const std::vector<Scalar>& mTan, const std::vector<Scalar>& sinL,
                       const std::vector<Scalar>& cosL, Legendre P, bool include_monopole)
    {
        Scalar dudr = include_monopole ? Scalar{1} : Scalar{0};
        Scalar dudphi = Scalar{0};
        Scalar dudlambda = Scalar{0};
        Scalar r_ratio_l = a / r; // (a/r)^l will be computed iteratively
        for (int l = 2; l <= l_max; ++l)
        {
            r_ratio_l = r_ratio_l * (a / r); // Update (a/r)^l
            for (int m = 0; m <= std::min(l, m_max); ++m)
            {
                Scalar SF;
                if (l == m) {
                    SF = Scalar{0};
                }
                else if (m == 0) {
                    SF = std::sqrt(static_cast<Scalar>((l + 1) * l / 2));
                }
                else {
                    SF = std::sqrt(static_cast<Scalar>((l + m + 1) * (l - m)));
                }
                Scalar C_lm = static_cast<Scalar>(C[l][m]);
                Scalar S_lm = static_cast<Scalar>(S[l][m]);
                Scalar P_lm = P(l, m);
                Scalar P_lmp1 = P(l, m + 1);
                Scalar cos_m_lambda = cosL[m];
                Scalar sin_m_lambda = sinL[m];
                Scalar mtan_phi = mTan[m];
                Scalar C_plus_S = C_lm * cos_m_lambda + S_lm * sin_m_lambda;
                Scalar S_minus_C = S_lm * cos_m_lambda - C_lm * sin_m_lambda;
                dudr += r_ratio_l * (l + 1) * P_lm * C_plus_S;
                dudphi += r_ratio_l * (P_lmp1 * SF - mtan_phi * P_lm) * C_plus_S;
                dudlambda += r_ratio_l * m * P_lm * S_minus_C;

                if (std::isnan(dudr) || std::isnan(dudphi) || std::isnan(dudlambda))
                {
                    std::cerr << "NaN encountered in gravitational acceleration computation at l=" << l << ", m=" << m << std::endl;
                }
            }
        }

        dudr *= -GM / (r * r);
        dudphi *= GM / r;
        dudlambda *= GM / r;

        Scalar ri = r * std::cos(phi) * std::cos(lambda);
        Scalar rj = r * std::cos(phi) * std::sin(lambda);
        Scalar rk = r * std::sin(phi);
        Scalar r2 = r * r;
        Scalar ri_rj2 = ri * ri + rj * rj;
        Scalar sqrt_ri_rj2 = std::sqrt(ri_rj2);

        const Scalar pole_tolerance = std::max(static_cast<Scalar>(1e-10L), std::numeric_limits<Scalar>::epsilon());
        Scalar cos_phi = std::cos(phi);
        Scalar aI, aJ, aK;

        if (std::abs(cos_phi) < pole_tolerance) {
            Scalar sign_phi = (phi > 0) ? Scalar{1} : -Scalar{1};
            aI = -sign_phi * dudlambda / r * std::sin(lambda);
            aJ = sign_phi * dudlambda / r * std::cos(lambda);
            aK = dudr / r * rk + sign_phi * dudphi / r;
        }
        else {
            aI = (1 / r * dudr - rk / (r2 * sqrt_ri_rj2) * dudphi) * ri - (1 / ri_rj2 * dudlambda) * rj;
            aJ = (1 / r * dudr - rk / (r2 * sqrt_ri_rj2) * dudphi) * rj + (1 / ri_rj2 * dudlambda) * ri;
            aK = (1 / r * dudr * rk + sqrt_ri_rj2 / r2 * dudphi);
        }
        T result = {aI, aJ, aK};
        return result;
    }

    template <typename T, typename Coordinate, typename CScalar, typename SScalar>
    T compute_acceleration(Coordinate radius, detail::NonDeduced<Coordinate> phi, detail::NonDeduced<Coordinate> lambda, int l_max, int m_max,
        const std::vector<std::vector<CScalar>>& C, const std::vector<std::vector<SScalar>>& S,
        detail::NonDeduced<Coordinate> a, detail::NonDeduced<Coordinate> GM, bool include_monopole)
    {
        using Scalar = detail::NonDeduced<Coordinate>;
        const Scalar r = static_cast<Scalar>(radius);
        m_max = std::max(0, std::min(l_max, m_max));
        if (is_workspace_enabled()) {
            static thread_local std::vector<Scalar> legendre, tangent, sine, cosine;
            detail::prepare_legendre(l_max + 1, m_max + 1, phi, legendre);
            detail::prepare_tangent(m_max, phi, tangent);
            detail::prepare_longitude(m_max, lambda, sine, cosine);

            const std::size_t cols = m_max + 2;
            auto P = [&](int l, int m) { return legendre[static_cast<std::size_t>(l) * cols + m]; };
            return detail::sum_acceleration<T>(r, phi, lambda, l_max, m_max, C, S, a, GM, tangent, sine, cosine, P, include_monopole);
        }

        std::vector<std::vector<Scalar>> legendre;
        std::vector<Scalar> tangent, sine, cosine;
        detail::prepare_legendre(l_max + 1, m_max + 1, phi, legendre);
        detail::prepare_tangent(m_max, phi, tangent);
        detail::prepare_longitude(m_max, lambda, sine, cosine);

        auto P = [&](int l, int m) { return legendre[l][m]; };
        return detail::sum_acceleration<T>(r, phi, lambda, l_max, m_max, C, S, a, GM, tangent, sine, cosine, P, include_monopole);
    }

} // namespace detail

template <typename T, typename Coordinate, typename CScalar, typename SScalar>
T g(Coordinate radius, detail::NonDeduced<Coordinate> phi, detail::NonDeduced<Coordinate> lambda, int l_max, int m_max,
    const std::vector<std::vector<CScalar>>& C, const std::vector<std::vector<SScalar>>& S,
    detail::NonDeduced<Coordinate> a, detail::NonDeduced<Coordinate> GM)
{
    return detail::compute_acceleration<T>(radius, phi, lambda, l_max, m_max, C, S, a, GM, true);
}

template <typename T, typename Coordinate, typename CScalar, typename SScalar>
T perturbing_acceleration(Coordinate radius, detail::NonDeduced<Coordinate> phi, detail::NonDeduced<Coordinate> lambda, int l_max, int m_max,
    const std::vector<std::vector<CScalar>>& C, const std::vector<std::vector<SScalar>>& S,
    detail::NonDeduced<Coordinate> a, detail::NonDeduced<Coordinate> GM)
{
    return detail::compute_acceleration<T>(radius, phi, lambda, l_max, m_max, C, S, a, GM, false);
}

template <typename T, typename Coordinate, typename CScalar, typename SScalar>
T gravitational_acceleration_from_cartesian(Coordinate x, detail::NonDeduced<Coordinate> y, detail::NonDeduced<Coordinate> z, int l_max, int m_max,
    const std::vector<std::vector<CScalar>>& C, const std::vector<std::vector<SScalar>>& S,
    detail::NonDeduced<Coordinate> a, detail::NonDeduced<Coordinate> GM)
{
    auto [r, phi, lambda] = detail::to_geocentric(static_cast<detail::NonDeduced<Coordinate>>(x), y, z);
    return SHG::g<T>(r, phi, lambda, l_max, m_max, C, S, a, GM);
}

} // namespace SHG
