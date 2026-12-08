/*
 * Spherical Harmonic Gravity (SHG.cpp)
 * -------------------------------------
 * Computes gravitational potential and acceleration using normalized spherical
 * harmonic coefficients.
 *
 * Project: Spherical-Harmonic-Gravity License: MIT (see LICENSE file for
 * details) Author: DavidMSCode Created: 2025
 *
 * This file is part of a permissively licensed project. You may use, modify,
 * and distribute this code for personal or commercial purposes, provided the
 * license is included with any modified source code. No warranty is provided;
 * see LICENSE for details.
 *
 * Code derived from the following sources: Spherical Harmonic Gravity
 * implementation by David A. Vallado
 * - "Fundamentals of Astrodynamics and Applications" by David A. Vallado, 4th
 *   Edition
 *
 * Standard forward column method for computing Normalized Associated Legendre
 * Functions (ALFs)
 *  - Holmes, S., Featherstone, W. A unified approach to the Clenshaw summation
 *    and the recursive computation of very high degree and order normalised
 *    associated Legendre functions. Journal of Geodesy 76, 279–299 (2002).
 *    https://doi.org/10.1007/s00190-002-0216-2
 *
 * Note that is not using the more stable modified methods described in Holmes
 *  and Featherstone for simplicity and the ALFs are not numerically stable for
 *  M>1900 in this method.
 *
 * Don't be confused by the colatitude (theta) vs latitude (phi) notation in
 * Vallado's book. The ALFs of the sine of the geocentric latitude (phi) are the
 * exact same as the ALFs of the cosine of the colatitude (theta).
 *
 * Nomenclature follows Vallado's conventions where applicable. l - degree m -
 * order C - cosine coefficient S - sine coefficient P - associated Legendre
 * polynomial r - radial distance phi - geocentric latitude lambda - longitude
 * GM - gravitational parameter a - reference radius
 */

#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <cstdint>
#include <utility> // for std::pair
#include <chrono>
#include <atomic>
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#include "SHG.hpp"

namespace SHG
{
    // Global flag to control verbosity of coefficient loading messages
    static bool g_verbose_coefficient_loading = false;
    static std::atomic<bool> g_workspace_enabled{true};
    static std::string g_model_bins_directory_override;

    struct ModelSpec
    {
        const char *id;
        const char *body;
        int l_max;
        int m_max;
    };

    static const ModelSpec kBuiltInModels[] = {
        {"EGM2008", "Earth", 2190, 2190},
        {"EGM96", "Earth", 360, 360},
        {"GRGM1200A", "Moon", 1200, 1200},
        {"GMM3", "Mars", 120, 120},
    };

    static std::string to_lower_copy(std::string s)
    {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        return s;
    }

    static const ModelSpec *find_model_spec(const std::string &model_id)
    {
        for (const auto &spec : kBuiltInModels)
        {
            if (model_id == spec.id)
                return &spec;
        }
        return nullptr;
    }

    static std::filesystem::path loaded_library_path()
    {
#ifdef _WIN32
        HMODULE module = nullptr;
        if (!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                                GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                                reinterpret_cast<LPCWSTR>(&g_workspace_enabled), &module))
            return {};

        std::wstring path(MAX_PATH, L'\0');
        for (;;)
        {
            const DWORD length = GetModuleFileNameW(module, path.data(), static_cast<DWORD>(path.size()));
            if (length == 0)
                return {};
            if (length < path.size())
            {
                path.resize(length);
                return std::filesystem::path(path);
            }
            path.resize(path.size() * 2);
        }
#else
        Dl_info info{};
        if (dladdr(reinterpret_cast<const void*>(&g_workspace_enabled), &info) != 0 && info.dli_fname != nullptr)
            return std::filesystem::path(info.dli_fname);
        return {};
#endif
    }

    static std::string resolve_model_bins_directory()
    {
        if (!g_model_bins_directory_override.empty())
            return g_model_bins_directory_override;

        if (const char *env_dir = std::getenv("GEOPOTENTIAL_MODEL_BINS_DIR"))
        {
            if (*env_dir != '\0')
                return std::string(env_dir);
        }

        // Prefer the installed package location derived from the shared library path.
        const auto lib_path = loaded_library_path();
        if (!lib_path.empty())
        {
            const auto installed_bin_dir = lib_path.parent_path().parent_path() / "share" / "SHG" / "geopotential_bins" / "bin";
            if (std::filesystem::exists(installed_bin_dir / "models.json"))
                return installed_bin_dir.string();
        }

        const char *candidates[] = {
            "geopotential_bins/bin",
            "ModelBins/bin",
            "build/geopotential_bins/bin",
            "../geopotential_bins/bin",
        };

        for (const auto *candidate : candidates)
        {
            if (std::filesystem::exists(candidate))
                return std::string(candidate);
        }

        return "geopotential_bins/bin";
    }

    static std::string resolve_model_bin_path(const std::string &model_id)
    {
        return (std::filesystem::path(resolve_model_bins_directory()) / (model_id + ".bin")).string();
    }

    static void load_model_coefficients_from_flat(const std::vector<double> &flat,
                                                  int l_max,
                                                  int m_max,
                                                  std::vector<std::vector<double>> &C,
                                                  std::vector<std::vector<double>> &S)
    {
        const int n = (l_max + 1) * (m_max + 1);
        C.assign(l_max + 1, std::vector<double>(m_max + 1, 0.0));
        S.assign(l_max + 1, std::vector<double>(m_max + 1, 0.0));

        for (int m = 0; m <= m_max; ++m)
        {
            for (int l = 0; l <= l_max; ++l)
            {
                const int idx = m * (l_max + 1) + l;
                if (idx < n)
                {
                    C[l][m] = flat[idx];
                    S[l][m] = flat[n + idx];
                }
            }
        }
    }

    static int clamp_degree_order(int requested, int available)
    {
        if (requested < 0)
            return available;
        return std::min(requested, available);
    }

    static std::vector<SHGModel> g_model_cache;

    // Reads a block of coefficients from (0,0) to (l,m) from the binary file
    // Returns true if successful, false otherwise
    bool read_coefficients_block_binary(const std::string &filename, int l, int m, std::vector<std::vector<double>> &C_block, std::vector<std::vector<double>> &S_block)
    {
        std::ifstream in(filename, std::ios::binary);
        if (!in.is_open())
            return false;
        int l_max = 0, m_max = 0;
        in.read(reinterpret_cast<char *>(&l_max), sizeof(int));
        in.read(reinterpret_cast<char *>(&m_max), sizeof(int));
        if (l > l_max || m > m_max)
        {
            in.close();
            return false;
        }
        C_block.resize(l + 1, std::vector<double>(m + 1, 0.0));
        S_block.resize(l + 1, std::vector<double>(m + 1, 0.0));
        // Efficiently read C coefficients block
        size_t full_row = m_max + 1;
        size_t block_rows = l + 1;
        size_t block_cols = m + 1;
        std::vector<double> C_buffer(block_rows * full_row);
        std::streamoff offset_C_start = sizeof(int) * 2;
        in.seekg(offset_C_start, std::ios::beg);
        in.read(reinterpret_cast<char *>(C_buffer.data()), sizeof(double) * block_rows * full_row);
        for (int i = 0; i < block_rows; ++i)
        {
            for (int j = 0; j < block_cols; ++j)
            {
                C_block[i][j] = C_buffer[i * full_row + j];
            }
        }
        // Efficiently read S coefficients block
        std::vector<double> S_buffer(block_rows * full_row);
        std::streamoff offset_S_start = sizeof(int) * 2 + sizeof(double) * (l_max + 1) * (m_max + 1);
        in.seekg(offset_S_start, std::ios::beg);
        in.read(reinterpret_cast<char *>(S_buffer.data()), sizeof(double) * block_rows * full_row);
        for (int i = 0; i < block_rows; ++i)
        {
            for (int j = 0; j < block_cols; ++j)
            {
                S_block[i][j] = S_buffer[i * full_row + j];
            }
        }
        in.close();
        return true;
    }

    bool read_coefficients_mmap(const std::string& filename,
                                int& l_max,
                                int& m_max,
                                std::vector<std::vector<double>>& C,
                                std::vector<std::vector<double>>& S,
                                double& gm,
                                double& reference_radius)
    {
        std::ifstream in(filename, std::ios::binary);
        if (!in.is_open())
            return false;

        int32_t l32 = 0;
        int32_t m32 = 0;
        in.read(reinterpret_cast<char*>(&l32), sizeof(int32_t));
        if (static_cast<std::size_t>(in.gcount()) != sizeof(int32_t))
            return false;
        in.read(reinterpret_cast<char*>(&m32), sizeof(int32_t));
        if (static_cast<std::size_t>(in.gcount()) != sizeof(int32_t))
            return false;
        in.read(reinterpret_cast<char*>(&gm), sizeof(double));
        if (static_cast<std::size_t>(in.gcount()) != sizeof(double))
            return false;
        in.read(reinterpret_cast<char*>(&reference_radius), sizeof(double));
        if (static_cast<std::size_t>(in.gcount()) != sizeof(double))
            return false;

        l_max = static_cast<int>(l32);
        m_max = static_cast<int>(m32);
        if (l_max < 0 || m_max < 0)
            return false;

        const std::size_t n = static_cast<std::size_t>(l_max + 1) * static_cast<std::size_t>(m_max + 1);
        std::vector<double> flat(2 * n, 0.0);
        in.read(reinterpret_cast<char*>(flat.data()), static_cast<std::streamsize>(flat.size() * sizeof(double)));
        if (static_cast<std::size_t>(in.gcount()) != flat.size() * sizeof(double))
            return false;

        load_model_coefficients_from_flat(flat, l_max, m_max, C, S);
        return true;
    }

    void set_model_bins_directory(const std::string& directory)
    {
        g_model_bins_directory_override = directory;
    }

    std::string model_bins_directory()
    {
        return resolve_model_bins_directory();
    }

    std::vector<std::string> available_model_ids()
    {
        std::vector<std::string> ids;
        ids.reserve(sizeof(kBuiltInModels) / sizeof(kBuiltInModels[0]));
        for (const auto &spec : kBuiltInModels)
            ids.emplace_back(spec.id);
        return ids;
    }

    SHGModel get_model(const std::string& model_id, bool cache)
    {
        if (cache)
        {
            for (const auto &cached : g_model_cache)
            {
                if (cached.id == model_id)
                    return cached;
            }
        }

        const ModelSpec *spec = find_model_spec(model_id);
        if (!spec)
            throw std::runtime_error("Unknown geopotential model id: " + model_id);

        const std::string bin_path = resolve_model_bin_path(model_id);
        int l_max = 0;
        int m_max = 0;
        std::vector<std::vector<double>> C, S;
        double gm = 0.0;
        double ref_rad = 0.0;

        if (!read_coefficients_mmap(bin_path, l_max, m_max, C, S, gm, ref_rad))
            throw std::runtime_error("Failed to load geopotential bin for model '" + model_id + "' from: " + bin_path);

        SHGModel model;
        model.id = model_id;
        model.body = spec->body;
        model.l_max = l_max;
        model.m_max = m_max;
        model.C = std::move(C);
        model.S = std::move(S);
        model.gm = gm;
        model.reference_radius = ref_rad;

        if (cache)
        {
            for (auto &cached : g_model_cache)
            {
                if (cached.id == model_id)
                {
                    cached = model;
                    return model;
                }
            }
            g_model_cache.push_back(model);
        }

        return model;
    }

    std::string default_model_for_body(const std::string& body)
    {
        const std::string body_lower = to_lower_copy(body);
        const ModelSpec *best = nullptr;
        for (const auto &spec : kBuiltInModels)
        {
            if (body_lower == to_lower_copy(spec.body))
            {
                if (!best || spec.l_max > best->l_max)
                    best = &spec;
            }
        }

        if (!best)
            throw std::runtime_error("No geopotential models found for body: " + body);

        return best->id;
    }

    void print_models_summary()
    {
        std::cout << "Available models:" << std::endl;
        std::string current_body;
        for (const auto &spec : kBuiltInModels)
        {
            if (current_body != spec.body)
            {
                current_body = spec.body;
                std::cout << std::endl << current_body << " Models:" << std::endl;
            }
            std::cout << "- " << spec.id << " (degree/order " << spec.l_max << ")" << std::endl;
        }
    }

    double potential(const SHGModel& model, double r, double phi, double lambda, int l_max, int m_max)
    {
        const int degree = clamp_degree_order(l_max, model.l_max);
        const int order = clamp_degree_order(m_max, model.m_max);
        return pot(r, phi, lambda, degree, order, model.C, model.S, model.reference_radius, model.gm);
    }

    std::array<double, 3> acceleration(const SHGModel& model, double r, double phi, double lambda, int l_max, int m_max)
    {
        const int degree = clamp_degree_order(l_max, model.l_max);
        const int order = clamp_degree_order(m_max, model.m_max);
        return g<std::array<double, 3>>(r, phi, lambda, degree, order, model.C, model.S, model.reference_radius, model.gm);
    }

    double potential(const std::string& model_id, double r, double phi, double lambda, int l_max, int m_max, bool cache)
    {
        SHGModel model = get_model(model_id, cache);
        return potential(model, r, phi, lambda, l_max, m_max);
    }

    std::array<double, 3> acceleration(const std::string& model_id, double r, double phi, double lambda, int l_max, int m_max, bool cache)
    {
        SHGModel model = get_model(model_id, cache);
        return acceleration(model, r, phi, lambda, l_max, m_max);
    }

    // Reads only the C and S coefficients for a specific (l, m) from the binary file
    // Returns true if successful, false otherwise
    bool read_coefficient_binary(const std::string &filename, int l, int m, double &C_val, double &S_val)
    {
        std::ifstream in(filename, std::ios::binary);
        if (!in.is_open())
            return false;
        int l_max = 0, m_max = 0;
        in.read(reinterpret_cast<char *>(&l_max), sizeof(int));
        in.read(reinterpret_cast<char *>(&m_max), sizeof(int));
        if (l > l_max || m > m_max)
        {
            in.close();
            return false;
        }
        // Calculate offset for C[l][m]
        std::streamoff offset_C = sizeof(int) * 2 + sizeof(double) * ((l * (m_max + 1)) + m);
        in.seekg(offset_C, std::ios::beg);
        in.read(reinterpret_cast<char *>(&C_val), sizeof(double));
        // Calculate offset for S[l][m]
        std::streamoff offset_S = sizeof(int) * 2 + sizeof(double) * ((l_max + 1) * (m_max + 1)) + sizeof(double) * ((l * (m_max + 1)) + m);
        in.seekg(offset_S, std::ios::beg);
        in.read(reinterpret_cast<char *>(&S_val), sizeof(double));
        in.close();
        return true;
    }
    // Writes C and S coefficient matrices to a binary file for efficient reading
    // Format: [int l_max][int m_max][C coefficients][S coefficients] (row-major)
    bool write_coefficients_binary(const std::string &filename, const std::vector<std::vector<double>> &C, const std::vector<std::vector<double>> &S, int l_max, int m_max)
    {
        std::ofstream out(filename, std::ios::binary);
        if (!out.is_open())
            return false;
        // Write l_max and m_max
        out.write(reinterpret_cast<const char *>(&l_max), sizeof(int));
        out.write(reinterpret_cast<const char *>(&m_max), sizeof(int));
        // Write C coefficients
        for (int l = 0; l <= l_max; ++l)
        {
            for (int m = 0; m <= m_max; ++m)
            {
                double c = (l < C.size() && m < C[l].size()) ? C[l][m] : 0.0;
                out.write(reinterpret_cast<const char *>(&c), sizeof(double));
            }
        }
        // Write S coefficients
        for (int l = 0; l <= l_max; ++l)
        {
            for (int m = 0; m <= m_max; ++m)
            {
                double s = (l < S.size() && m < S[l].size()) ? S[l][m] : 0.0;
                out.write(reinterpret_cast<const char *>(&s), sizeof(double));
            }
        }
        out.close();
        return true;
    }
    // recursive normalized legendre polynomials calculates P(l,m,phi) for all degree and order up to l and m at the geocentric latitude phi. The results are stored in the 2D array P where P[l][m] corresponds to degree l and order m
    // Using Holmes and Featherstone 2002 recursion for normalized associated legendre polynomials
    // P(0,0) = 1
    // P(1,0) = sqrt(3)*sin(phi)*P(0,0)
    // P(1,1) = sqrt(3)*cos(phi)*P(0,0)
    // P(l,l) = sqrt((2l+1)/(2l))*cos(phi)*P(l-1,l-1)
    // P(l,l-1) = sqrt(2l+1)*sin(phi)*P(l-1,l-1)
    // P(l,m) = sqrt((2l+1)/(l-m)(l+m))*[sqrt(2l-1)*sin(phi)*P(l-1,m) - sqrt((l-1+m)(l-1-m)/(2l-3))*P(l-2,m)]
    void Plm_bar_inplace(int l_max, int m_max, double phi, std::vector<std::vector<double>>& P)
    {
        // Warning about numerical stability for high orders
        static bool high_order_warning_shown = false;
        if ((m_max > 1900 || l_max > 1900) && !high_order_warning_shown) {
            std::cerr << "WARNING: Computing normalized Associated Legendre Functions (ALFs) with degree/order > 1900." << std::endl;
            std::cerr << "         Results may be numerically unstable. Consider limiting computations to" << std::endl;
            std::cerr << "         degree/order ≤ 1900 for reliable results." << std::endl;
            high_order_warning_shown = true;
        }
        
        // theta = colatitude
        const double theta = M_PI_2 - phi;
        const double u = std::sin(theta);
        const double t = std::cos(theta);

        if (m_max > l_max)
            m_max = l_max;
        if (l_max < 0 || m_max < 0) {
            P.clear();
            return;
        }

        // P[n][m]
        P.assign(l_max + 1, std::vector<double>(m_max + 1, 0.0));

        // sectoral seeds
        P[0][0] = 1.0;
        if (l_max >= 1 && m_max >= 1)
        {
            P[1][1] = std::sqrt(3.0) * u;
        }
        for (int l = 2; l <= l_max && l <= m_max; ++l)
        {
            P[l][l] = std::sqrt((2.0 * l + 1.0) / (2.0 * l)) * u * P[l - 1][l - 1];
        }

        // columns (fixed m), increasing degree l
        for (int m = 0; m <= m_max; ++m)
        {
            if (m == 0 && l_max >= 1)
            {
                // first off-diagonal for m=0 is covered by general case below (l=m+1)
            }
            // explicit first off-diagonal: P[m+1][m] = sqrt(2m+3)*t*P[m][m]
            if (m + 1 <= l_max)
            {
                P[m + 1][m] = std::sqrt(2.0 * m + 3.0) * t * P[m][m];
            }
            for (int l = m + 2; l <= l_max; ++l)
            {
                // fully-normalized coefficients (force floating-point!)
                const double anm = std::sqrt(((2.0 * l - 1.0) * (2.0 * l + 1.0)) / ((l - m) * (l + m)));
                const double bnm = std::sqrt(((2.0 * l + 1.0) * (l + m - 1.0) * (l - m - 1.0)) /
                                             ((l - m) * (l + m) * (2.0 * l - 3.0)));
                P[l][m] = anm * t * P[l - 1][m] - bnm * P[l - 2][m];
            }
        }

    }

    std::vector<std::vector<double>> Plm_bar(int l_max, int m_max, double phi)
    {
        std::vector<std::vector<double>> P;
        Plm_bar_inplace(l_max, m_max, phi, P);
        return P;
    }

    void Plm_bar_flat_inplace(int l_max, int m_max, double phi, std::vector<double>& P_flat)
    {
        // Warning about numerical stability for high orders
        static bool high_order_warning_shown = false;
        if ((m_max > 1900 || l_max > 1900) && !high_order_warning_shown) {
            std::cerr << "WARNING: Computing normalized Associated Legendre Functions (ALFs) with degree/order > 1900." << std::endl;
            std::cerr << "         Results may be numerically unstable. Consider limiting computations to" << std::endl;
            std::cerr << "         degree/order ≤ 1900 for reliable results." << std::endl;
            high_order_warning_shown = true;
        }

        // theta = colatitude
        const double theta = M_PI_2 - phi;
        const double u = std::sin(theta);
        const double t = std::cos(theta);

        if (m_max > l_max)
            m_max = l_max;
        if (l_max < 0 || m_max < 0) {
            P_flat.clear();
            return;
        }

        const int cols = m_max + 1;
        const size_t needed = static_cast<size_t>(l_max + 1) * static_cast<size_t>(cols);

        if (P_flat.size() != needed) {
            P_flat.resize(needed);
        }

        auto idx = [cols](int l, int m) -> size_t {
            return static_cast<size_t>(l) * static_cast<size_t>(cols) + static_cast<size_t>(m);
        };

        // sectoral seeds
        P_flat[idx(0, 0)] = 1.0;
        if (l_max >= 1 && m_max >= 1)
        {
            P_flat[idx(1, 1)] = std::sqrt(3.0) * u;
        }
        for (int l = 2; l <= l_max && l <= m_max; ++l)
        {
            P_flat[idx(l, l)] = std::sqrt((2.0 * l + 1.0) / (2.0 * l)) * u * P_flat[idx(l - 1, l - 1)];
        }

        // columns (fixed m), increasing degree l
        for (int m = 0; m <= m_max; ++m)
        {
            if (m + 1 <= l_max)
            {
                P_flat[idx(m + 1, m)] = std::sqrt(2.0 * m + 3.0) * t * P_flat[idx(m, m)];
            }
            for (int l = m + 2; l <= l_max; ++l)
            {
                const double anm = std::sqrt(((2.0 * l - 1.0) * (2.0 * l + 1.0)) / ((l - m) * (l + m)));
                const double bnm = std::sqrt(((2.0 * l + 1.0) * (l + m - 1.0) * (l - m - 1.0)) /
                                             ((l - m) * (l + m) * (2.0 * l - 3.0)));
                P_flat[idx(l, m)] = anm * t * P_flat[idx(l - 1, m)] - bnm * P_flat[idx(l - 2, m)];
            }
        }

        // Ensure superdiagonal terms are zero for derivative access in acceleration path:
        // g(...) uses P[l][m+1], so when m=l we need P[l][l+1] = 0 each call.
        const int superdiag_max_l = std::min(l_max, m_max - 1);
        for (int l = 0; l <= superdiag_max_l; ++l)
        {
            P_flat[idx(l, l + 1)] = 0.0;
        }
    }

    // Recursive tangent function to compute mTan(phi) = (m-1)Tan(phi) + Tan(phi).
    // returns a vector of size m_max+1 where the index corresponds to m
    void recursive_tangent_inplace(int m_max, double phi, std::vector<double>& mTan)
    {
        const size_t needed = static_cast<size_t>(m_max + 1);

        if (mTan.size() != needed) {
            mTan.resize(needed);
        }
        std::fill(mTan.begin(), mTan.end(), 0.0);

        mTan[0] = 0.0; // 0*Tan(phi) = 0
        if (m_max >= 1)
        {
            mTan[1] = tan(phi); // Tan(1*phi) = tan(phi)
        }
        for (int m = 2; m <= m_max; ++m)
        {
            mTan[m] = mTan[m - 1] + mTan[1];
        }
    }

    std::vector<double> recursive_tangent(int m_max, double phi)
    {
        std::vector<double> mTan;
        recursive_tangent_inplace(m_max, phi, mTan);
        return mTan;
    }

    // Recursive trig of longitude to compute SIN(m*lambda), COS(m*lambda) for m=0 to m_max. returns a vector of size m_max+1 where the index corresponds to m
    //  SIN(m*lambda) = 2*COS(lambda)*SIN((m-1)*lambda) - SIN((m-2)*lambda)
    //  COS(m*lambda) = 2*COS(lambda)*COS((m-1)*lambda) - COS((m-2)*lambda)
    void recursive_sine_cosine_inplace(int m_max, double lambda, std::vector<double>& sinL, std::vector<double>& cosL)
    {
        const size_t needed = static_cast<size_t>(m_max + 1);

        if (sinL.size() != needed) {
            sinL.resize(needed);
        }
        if (cosL.size() != needed) {
            cosL.resize(needed);
        }
        std::fill(sinL.begin(), sinL.end(), 0.0);
        std::fill(cosL.begin(), cosL.end(), 0.0);

        sinL[0] = 0.0; // sin(0*lambda) = 0
        cosL[0] = 1.0; // cos(0*lambda) = 1

        if (m_max >= 1)
        {
            sinL[1] = sin(lambda); // sin(1*lambda) = sin(lambda
            cosL[1] = cos(lambda); // cos(1*lambda) = cos(lambda)
        }
        for (int m = 2; m <= m_max; ++m)
        {
            sinL[m] = 2 * cosL[1] * sinL[m - 1] - sinL[m - 2];
            cosL[m] = 2 * cosL[1] * cosL[m - 1] - cosL[m - 2];
        }
    }

    std::pair<std::vector<double>, std::vector<double>> recursive_sine_cosine(int m_max, double lambda)
    {
        std::vector<double> sinL;
        std::vector<double> cosL;
        recursive_sine_cosine_inplace(m_max, lambda, sinL, cosL);
        return {sinL, cosL};
    }

    // This function takes a text file of normalized spherical harmonic coefficients and loads them into the 2D vectors C and S. The file should have the following format:
    // l m C(l,m) S(l,m) {RMS error C} {RMS error S}
    //     2    0   -0.484165143790815D-03    0.000000000000000D+00    0.7481239490D-11    0.0000000000D+00
    // where l is the degree, m is the order, C(l,m) is the cosine coefficient, S(l,m) is the sine coefficient, and RMS error C and RMS error S are optional and can be ignored. The function returns true if the file was loaded successfully, and false otherwise.
    // The file is stored ordered by degree then order, so all coefficients for degree 0 are listed first, followed by all coefficients for degree 1, and so on. Within each degree, the coefficients are listed in order of increasing order.
    bool read_EGM2008_coefficients_text(const std::string &filename, int l_max, int m_max, std::vector<std::vector<double>> &C, std::vector<std::vector<double>> &S)
    {
        std::ifstream file(filename);
        if (!file.is_open())
        {
            return false; // Failed to open file
        }
        
        // Get file size for progress tracking
        file.seekg(0, std::ios::end);
        std::streampos file_size = file.tellg();
        file.seekg(0, std::ios::beg);
        
        // Resize C and S to hold coefficients up to l_max and m_max
        C.resize(l_max + 1, std::vector<double>(m_max + 1, 0.0));
        S.resize(l_max + 1, std::vector<double>(m_max + 1, 0.0));
        
        std::string line;
        int coefficients_read = 0;
        std::streampos bytes_read = 0;
        const int progress_width = 50;
        
        std::cout << "Loading EGM2008 coefficients from text file..." << std::endl;
        
        while (std::getline(file, line))
        {
            bytes_read = file.tellg();
            
            // Replace 'D' or 'd' with 'E' for scientific notation compatibility
            for (char &ch : line)
            {
                if (ch == 'D' || ch == 'd')
                    ch = 'E';
            }
            std::istringstream iss(line);
            int l, m;
            double c, s;
            if (!(iss >> l >> m >> c >> s))
            {
                continue; // Skip lines that don't match the expected format
            }
            if (l <= l_max && m <= m_max)
            {
                C[l][m] = c;
                S[l][m] = s;
                coefficients_read++;
            }
            
            // Update progress bar every 1000 coefficients
            if (coefficients_read % 1000 == 0 && file_size > 0)
            {
                double progress = static_cast<double>(bytes_read) / static_cast<double>(file_size);
                int filled = static_cast<int>(progress * progress_width);
                
                std::cout << "\r[";
                for (int i = 0; i < progress_width; ++i)
                {
                    if (i < filled) std::cout << "=";
                    else if (i == filled) std::cout << ">";
                    else std::cout << " ";
                }
                std::cout << "] " << static_cast<int>(progress * 100) << "% (" 
                          << coefficients_read << " coefficients)" << std::flush;
            }
        }
        
        // Final progress update
        std::cout << "\r[";
        for (int i = 0; i < progress_width; ++i) std::cout << "=";
        std::cout << "] 100% (" << coefficients_read << " coefficients loaded)" << std::endl;
        
        file.close();
        return true;
    }

    // Computes the gravitational potential at (r, phi, lambda) using spherical harmonics
    double pot(double r, double phi, double lambda, int l_max, int m_max,
                                           const std::vector<std::vector<double>> &C,
                                           const std::vector<std::vector<double>> &S,
                                           double a, double GM)
    {
        if (is_workspace_enabled()) {
            static thread_local std::vector<double> P_ws_flat;
            static thread_local std::vector<double> sinL_ws;
            static thread_local std::vector<double> cosL_ws;
            Plm_bar_flat_inplace(l_max, m_max, phi, P_ws_flat);
            recursive_sine_cosine_inplace(m_max, lambda, sinL_ws, cosL_ws);

            const int cols = m_max + 1;
            auto p_idx = [cols](int l, int m) -> size_t {
                return static_cast<size_t>(l) * static_cast<size_t>(cols) + static_cast<size_t>(m);
            };

            double V = GM / r;
            const double a_over_r = a / r;
            double r_ratio_l = a_over_r; // (a/r)^1
            for (int l = 2; l <= l_max; ++l)
            {
                r_ratio_l *= a_over_r; // (a/r)^l
                for (int m = 0; m <= l; ++m)
                {
                    double C_lm = C[l][m];
                    double S_lm = S[l][m];
                    double P_lm = P_ws_flat[p_idx(l, m)];
                    double cos_m_lambda = cosL_ws[m];
                    double sin_m_lambda = sinL_ws[m];
                    V += GM / r * r_ratio_l * P_lm * (C_lm * cos_m_lambda + S_lm * sin_m_lambda);
                }
            }
            return V;
        }

        // Non-workspace path: preserve original behavior/allocation pattern for A/B comparison
        std::vector<std::vector<double>> P = Plm_bar(l_max, m_max, phi);
        auto [sinL, cosL] = recursive_sine_cosine(m_max, lambda);

        double V = GM / r;
        const double a_over_r = a / r;
        double r_ratio_l = a_over_r; // (a/r)^1
        for (int l = 2; l <= l_max; ++l)
        {
            r_ratio_l *= a_over_r; // (a/r)^l
            for (int m = 0; m <= l; ++m)
            {
                double C_lm = C[l][m];
                double S_lm = S[l][m];
                double P_lm = P[l][m];
                double cos_m_lambda = cosL[m];
                double sin_m_lambda = sinL[m];
                V += GM / r * r_ratio_l * P_lm * (C_lm * cos_m_lambda + S_lm * sin_m_lambda);
            }
        }
        return V;
    }

    // Returns {radius, geocentric latitude (radians), longitude (radians)}
    std::array<double, 3> cartesian_to_geocentric(double x, double y, double z)
    {
        double r = std::sqrt(x * x + y * y + z * z);
        double phi_gc = std::asin(z / r); // geocentric latitude
        double lambda = std::atan2(y, x); // longitude
        if (lambda < 0)
        {
            lambda += 2 * M_PI; // Normalize to [0, 2π]
        }
        else if (lambda >= 2 * M_PI)
        {
            lambda -= 2 * M_PI; // Normalize to [0, 2π]
        }
        return {r, phi_gc, lambda};
    }

    // EGM2008-specific functions
    bool load_EGM2008_coefficients(const std::string& coefficient_path, std::vector<std::vector<double>>& C, std::vector<std::vector<double>>& S)
    {
        static bool error_message_shown = false;  // Track if error message has been shown
        static std::string last_error_path = "";  // Track path for which error was shown
        
        // Use constants from header
        
        std::string bin_file, txt_file;
        
        if (coefficient_path.empty()) {
            // Use default file names
            bin_file = "EGM2008Coeffs.bin";
            txt_file = "EGM2008_to2190_TideFree";
        } else {
            // Check if provided path is .bin or .txt
            if (coefficient_path.substr(coefficient_path.length() - 4) == ".bin") {
                bin_file = coefficient_path;
                // Generate corresponding txt file name
                txt_file = coefficient_path.substr(0, coefficient_path.length() - 4) + ".txt";
            } else if (coefficient_path.substr(coefficient_path.length() - 4) == ".txt") {
                txt_file = coefficient_path;
                // Generate corresponding bin file name
                bin_file = coefficient_path.substr(0, coefficient_path.length() - 4) + ".bin";
            } else {
                // Assume it's a base name, try both extensions
                bin_file = coefficient_path + ".bin";
                txt_file = coefficient_path + ".txt";
            }
        }
        
        // First, try to load from binary file
        if (read_coefficients_block_binary(bin_file, EGM2008_MAX_DEGREE, EGM2008_MAX_ORDER, C, S)) {
            // Only print success message once per session and if verbose mode is enabled
            static bool success_message_shown = false;
            if (!success_message_shown && g_verbose_coefficient_loading) {
                std::cout << "Successfully loaded EGM2008 coefficients from binary file: " << bin_file << std::endl;
                success_message_shown = true;
            }
            return true;
        }
        
        // Binary failed, try text file
        // Only show these messages once per path and if verbose mode is enabled
        std::string current_path_key = bin_file + "|" + txt_file;
        static std::string last_attempt_path = "";
        if (current_path_key != last_attempt_path && g_verbose_coefficient_loading) {
            std::cout << "Binary file '" << bin_file << "' not found or failed to load." << std::endl;
            std::cout << "Attempting to load from text file: " << txt_file << std::endl;
            last_attempt_path = current_path_key;
        }
        
        if (read_EGM2008_coefficients_text(txt_file, EGM2008_MAX_DEGREE, EGM2008_MAX_ORDER, C, S)) {
            // Only show text loading success once per session and if verbose mode is enabled
            static bool text_success_shown = false;
            if (!text_success_shown && g_verbose_coefficient_loading) {
                std::cout << "Successfully loaded EGM2008 coefficients from text file: " << txt_file << std::endl;
            }
                // Try to create binary file for faster future loading
                std::cout << "Creating binary file '" << bin_file << "' for faster future loading..." << std::endl;
                if (write_coefficients_binary(bin_file, C, S, EGM2008_MAX_DEGREE, EGM2008_MAX_ORDER)) {
                    std::cout << "Binary file created successfully: " << bin_file << std::endl;
                } else {
                    std::cout << "Warning: Failed to create binary file: " << bin_file << std::endl;
                }
                text_success_shown = true;
            
            return true;
        }
        
        // Both failed - only show error message once per path combination
        std::string current_error_key = bin_file + "|" + txt_file;
        if (!error_message_shown || last_error_path != current_error_key) {
            std::cerr << "ERROR: Failed to load EGM2008 coefficients from both binary and text files." << std::endl;
            std::cerr << "Please ensure you have the EGM2008 coefficient files available." << std::endl;
            std::cerr << std::endl;
            std::cerr << "You can download EGM2008 coefficients from:" << std::endl;
            std::cerr << "  https://earth-info.nga.mil/php/download.php?file=egm-08spherical" << std::endl;
            std::cerr << "  https://earth-info.nga.mil" << std::endl;
            std::cerr << std::endl;
            std::cerr << "Expected files:" << std::endl;
            std::cerr << "  - Binary format: " << bin_file << std::endl;
            std::cerr << "  - Text format: " << txt_file << " (EGM2008_to2190_TideFree.txt)" << std::endl;
            
            error_message_shown = true;
            last_error_path = current_error_key;
        }
        
        return false;
    }

    static bool can_use_artifact_egm2008_default_path()
    {
        try
        {
            const std::string dir = model_bins_directory();
            return std::filesystem::exists(std::filesystem::path(dir) / "EGM2008.bin");
        }
        catch (...)
        {
            return false;
        }
    }

    std::array<double, 3> g_EGM2008(double r, double phi, double lambda, int max_degree, const std::string& coefficient_path)
    {
        if (coefficient_path.empty() && can_use_artifact_egm2008_default_path())
        {
            const SHGModel model = get_model("EGM2008");
            const int degree = (max_degree > EGM2008_MAX_DEGREE) ? EGM2008_MAX_DEGREE : max_degree;
            return acceleration(model, r, phi, lambda, degree, degree);
        }

        static std::vector<std::vector<double>> C_cache, S_cache;
        static bool coefficients_loaded = false;
        static std::string last_path = "";
        
        // Validate max_degree
        if (max_degree > EGM2008_MAX_DEGREE) {
            static bool degree_warning_shown = false;
            if (!degree_warning_shown) {
                std::cerr << "WARNING: Requested degree " << max_degree << " exceeds EGM2008 maximum " 
                          << EGM2008_MAX_DEGREE << ". Using maximum available." << std::endl;
                degree_warning_shown = true;
            }
            max_degree = EGM2008_MAX_DEGREE;
        }
        
        // Load coefficients if not already loaded or if path changed
        if (!coefficients_loaded || coefficient_path != last_path) {
            if (!load_EGM2008_coefficients(coefficient_path, C_cache, S_cache)) {
                // Only show this error once per session for g_EGM2008
                static bool g_error_shown = false;
                if (!g_error_shown) {
                    std::cerr << "ERROR: Cannot compute g_EGM2008 without coefficients." << std::endl;
                    g_error_shown = true;
                }
                return {0.0, 0.0, 0.0};
            }
            coefficients_loaded = true;
            last_path = coefficient_path;
        }
        
        // Compute gravitational acceleration using EGM2008 model with user-specified degree
        return g<std::array<double, 3>>(r, phi, lambda, max_degree, max_degree, 
                                       C_cache, S_cache, EGM2008_A, EGM2008_GM);
    }

    std::array<double, 3> g_EGM2008_KM(double r, double phi, double lambda, int max_degree, const std::string& coefficient_path)
    {
        if (coefficient_path.empty() && can_use_artifact_egm2008_default_path())
        {
            const SHGModel model = get_model("EGM2008");
            const int degree = (max_degree > EGM2008_MAX_DEGREE) ? EGM2008_MAX_DEGREE : max_degree;
            const auto g_mps2 = acceleration(model, r * 1000.0, phi, lambda, degree, degree);
            return {g_mps2[0] / 1000.0, g_mps2[1] / 1000.0, g_mps2[2] / 1000.0};
        }

        static std::vector<std::vector<double>> C_cache, S_cache;
        static bool coefficients_loaded = false;
        static std::string last_path = "";
        
        // Validate max_degree
        if (max_degree > EGM2008_MAX_DEGREE) {
            static bool degree_warning_shown = false;
            if (!degree_warning_shown) {
                std::cerr << "WARNING: Requested degree " << max_degree << " exceeds EGM2008 maximum " 
                          << EGM2008_MAX_DEGREE << ". Using maximum available." << std::endl;
                degree_warning_shown = true;
            }
            max_degree = EGM2008_MAX_DEGREE;
        }
        
        // Load coefficients if not already loaded or if path changed
        if (!coefficients_loaded || coefficient_path != last_path) {
            if (!load_EGM2008_coefficients(coefficient_path, C_cache, S_cache)) {
                // Only show this error once per session for g_EGM2008
                static bool g_error_shown = false;
                if (!g_error_shown) {
                    std::cerr << "ERROR: Cannot compute g_EGM2008 without coefficients." << std::endl;
                    g_error_shown = true;
                }
                return {0.0, 0.0, 0.0};
            }
            coefficients_loaded = true;
            last_path = coefficient_path;
        }
        
        // Compute gravitational acceleration using EGM2008 model with user-specified degree
        return g<std::array<double, 3>>(r, phi, lambda, max_degree, max_degree, 
                                       C_cache, S_cache, EGM2008_A_KM, EGM2008_GM_KM);
    }

    double U_EGM2008(double r, double phi, double lambda, int max_degree, const std::string& coefficient_path)
    {
        if (coefficient_path.empty() && can_use_artifact_egm2008_default_path())
        {
            const SHGModel model = get_model("EGM2008");
            const int degree = (max_degree > EGM2008_MAX_DEGREE) ? EGM2008_MAX_DEGREE : max_degree;
            return potential(model, r, phi, lambda, degree, degree);
        }

        static std::vector<std::vector<double>> C_cache, S_cache;
        static bool coefficients_loaded = false;
        static std::string last_path = "";
        
        // Validate max_degree
        if (max_degree > EGM2008_MAX_DEGREE) {
            static bool degree_warning_shown = false;
            if (!degree_warning_shown) {
                std::cerr << "WARNING: Requested degree " << max_degree << " exceeds EGM2008 maximum " 
                          << EGM2008_MAX_DEGREE << ". Using maximum available." << std::endl;
                degree_warning_shown = true;
            }
            max_degree = EGM2008_MAX_DEGREE;
        }
        
        // Load coefficients if not already loaded or if path changed
        if (!coefficients_loaded || coefficient_path != last_path) {
            if (!load_EGM2008_coefficients(coefficient_path, C_cache, S_cache)) {
                // Only show this error once per session for U_EGM2008
                static bool u_error_shown = false;
                if (!u_error_shown) {
                    std::cerr << "ERROR: Cannot compute U_EGM2008 without coefficients." << std::endl;
                    u_error_shown = true;
                }
                return 0.0;
            }
            coefficients_loaded = true;
            last_path = coefficient_path;
        }
        
        // Compute gravitational potential using EGM2008 model with user-specified degree
        return pot(r, phi, lambda, max_degree, max_degree, 
                  C_cache, S_cache, EGM2008_A, EGM2008_GM);
    }

    double U_EGM2008_KM(double r, double phi, double lambda, int max_degree, const std::string& coefficient_path)
    {
        if (coefficient_path.empty() && can_use_artifact_egm2008_default_path())
        {
            const SHGModel model = get_model("EGM2008");
            const int degree = (max_degree > EGM2008_MAX_DEGREE) ? EGM2008_MAX_DEGREE : max_degree;
            return potential(model, r * 1000.0, phi, lambda, degree, degree) / 1000000.0;
        }

        static std::vector<std::vector<double>> C_cache, S_cache;
        static bool coefficients_loaded = false;
        static std::string last_path = "";
        
        // Validate max_degree
        if (max_degree > EGM2008_MAX_DEGREE) {
            static bool degree_warning_shown = false;
            if (!degree_warning_shown) {
                std::cerr << "WARNING: Requested degree " << max_degree << " exceeds EGM2008 maximum " 
                          << EGM2008_MAX_DEGREE << ". Using maximum available." << std::endl;
                degree_warning_shown = true;
            }
            max_degree = EGM2008_MAX_DEGREE;
        }
        
        // Load coefficients if not already loaded or if path changed
        if (!coefficients_loaded || coefficient_path != last_path) {
            if (!load_EGM2008_coefficients(coefficient_path, C_cache, S_cache)) {
                // Only show this error once per session for U_EGM2008
                static bool u_error_shown = false;
                if (!u_error_shown) {
                    std::cerr << "ERROR: Cannot compute U_EGM2008 without coefficients." << std::endl;
                    u_error_shown = true;
                }
                return 0.0;
            }
            coefficients_loaded = true;
            last_path = coefficient_path;
        }
        
        // Compute gravitational potential using EGM2008 model with user-specified degree
        return pot(r, phi, lambda, max_degree, max_degree, 
                  C_cache, S_cache, EGM2008_A_KM, EGM2008_GM_KM);
    }

    void set_coefficient_loading_verbose(bool verbose) {
        g_verbose_coefficient_loading = verbose;
    }

    void set_workspace_enabled(bool enabled) {
        g_workspace_enabled.store(enabled, std::memory_order_relaxed);
    }

    bool is_workspace_enabled() {
        return g_workspace_enabled.load(std::memory_order_relaxed);
    }
}