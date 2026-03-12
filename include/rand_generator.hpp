#pragma once
#include <cstdint>
#include <cmath> 
#include <cstddef>

struct RandomGenerator
{
    std::uint32_t m_seed;
    double m_min_val;
    double m_max_val;
    RandomGenerator(std::size_t seed, double min_val, double max_val)
        : m_seed(static_cast<std::uint32_t>(seed)),
          m_min_val(min_val),
          m_max_val(max_val) {}

    double operator()(int i, int j) const
    {
        std::uint32_t local = m_seed
            + static_cast<std::uint32_t>(i) * 73856093u
            + static_cast<std::uint32_t>(j) * 19349663u;

        local = 1664525u * local + 1013904223u;
        const double u = static_cast<double>(local) / static_cast<double>(0xFFFFFFFFu); // [0,1)
        return m_min_val + (m_max_val - m_min_val) * u;
    }

};

inline
std::int32_t rand_int32 ( std::int32_t min_val, std::int32_t max_val, std::size_t& seed )
{
    seed = (1664525 * seed + 1013904223) % 0xFFFFFFFF;
    return min_val + seed % ( max_val - min_val + 1 );
}

/*
inline double rand_double ( double min_val, double max_val, std::size_t& seed )
{
    seed = (1664525 * seed + 1013904223) % 0xFFFFFFFF;
    return min_val + std::fmod( seed, ( max_val - min_val + 1 ) );
}
*/

inline double rand_double ( double min_val, double max_val, std::size_t& seed )
{
    seed = (1664525 * seed + 1013904223) % 0xFFFFFFFF;
    const double u = static_cast<double>(seed) / static_cast<double>(0xFFFFFFFFu); // [0,1)
    return min_val + (max_val - min_val) * u;
}
