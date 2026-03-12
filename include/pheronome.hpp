#ifndef _PHERONOME_HPP_
#define _PHERONOME_HPP_
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>
#include "basic_types.hpp"
#ifdef _OPENMP
    #include <omp.h>
#endif

/**
 * @brief Carte des phéronomes
 * @details Gère une carte des phéronomes avec leurs mis à jour ( dont l'évaporation )
 *
 */
class pheronome {
public:
    using size_t      = unsigned long;
    using pheronome_t = std::array< double, 2 >;

    /**
     * @brief Construit une carte initiale des phéronomes
     * @details La carte des phéronomes est initialisées à zéro ( neutre )
     *          sauf pour les bords qui sont marqués comme indésirables
     *
     * @param dim Nombre de cellule dans chaque direction
     * @param alpha Paramètre de bruit
     * @param beta Paramêtre d'évaporation
     */
    pheronome( size_t dim, const position_t& pos_food, const position_t& pos_nest,
               double alpha = 0.7, double beta = 0.9999 )
        : m_dim( dim ),
          m_stride( dim + 2 ),
          m_alpha(alpha), m_beta(beta),
          m_map_of_pheronome( m_stride * m_stride, {{0., 0.}} ),
          m_buffer_pheronome( ),
          m_pos_nest( pos_nest ),
          m_pos_food( pos_food ) 
          {
        m_map_of_pheronome[index(pos_food)][0] = 1.;
        m_map_of_pheronome[index(pos_nest)][1] = 1.;
        cl_update( );
        m_buffer_pheronome = m_map_of_pheronome;
    }
    pheronome( const pheronome& ) = delete;
    pheronome( pheronome&& )      = delete;
    ~pheronome( )                 = default;

    pheronome_t& operator()(int i, int j) {
        assert(i >= -1 && i <= static_cast<int>(m_dim));
        assert(j >= -1 && j <= static_cast<int>(m_dim));
        return m_map_of_pheronome[(i + 1) * m_stride + (j + 1)];
    }

    const pheronome_t& operator()(int i, int j) const {
        assert(i >= -1 && i <= static_cast<int>(m_dim));
        assert(j >= -1 && j <= static_cast<int>(m_dim));
        return m_map_of_pheronome[(i + 1) * m_stride + (j + 1)];
    }

    pheronome_t& operator[] ( const position_t& pos ) {
      return m_map_of_pheronome[index(pos)];
    }

    const pheronome_t& operator[] ( const position_t& pos ) const {
      return m_map_of_pheronome[index(pos)];
    }

	    // ---- Helpers for OpenMP ants (SoA) updates ----
	    double alpha() const { return m_alpha; }
	    size_t dim() const { return m_dim; }
	    size_t stride() const { return m_stride; }

	    // Index in the internal (stride x stride) arrays for a real cell (0<=x<dim, 0<=y<dim)
	    size_t idx_xy(int x, int y) const {
	        return static_cast<size_t>(x + 1) * m_stride + static_cast<size_t>(y + 1);
	    }

	    size_t buffer_size() const { return m_buffer_pheronome.size(); }
	    pheronome_t* buffer_data() { return m_buffer_pheronome.data(); }
	    const pheronome_t* buffer_data() const { return m_buffer_pheronome.data(); }

        // Raw view for MPI collectives (Allreduce).
        // m_buffer_pheronome is contiguous array< double,2 > => 2 doubles per cell.
        double* buffer_raw() {
            return reinterpret_cast<double*>(m_buffer_pheronome.data());
        }
        const double* buffer_raw() const {
            return reinterpret_cast<const double*>(m_buffer_pheronome.data());
        }
        size_t buffer_count_doubles() const {
            return static_cast<size_t>(m_buffer_pheronome.size() * 2);
        }

    void do_evaporation() {
        const double beta = m_beta;
        const unsigned long dim = m_dim;
        const std::size_t stride = m_stride;

    #ifdef _OPENMP
        // If the number of threads is 1, it's better to avoid the overhead of parallelization
        if (omp_get_max_threads() <= 1) {
            for (unsigned long i = 1; i <= dim; ++i) {
                for (unsigned long j = 1; j <= dim; ++j) {
                    auto &cell = m_buffer_pheronome[i * stride + j];
                    cell[0] *= beta;
                    cell[1] *= beta;
                }
            }
            return;
        }

        #pragma omp parallel for schedule(static)
        for (unsigned long i = 1; i <= dim; ++i) {
            // Inner loop is not parallelized to improve cache locality
            for (unsigned long j = 1; j <= dim; ++j) {
                auto &cell = m_buffer_pheronome[i * stride + j];
                cell[0] *= beta;
                cell[1] *= beta;
            }
        }
    #else
        for (unsigned long i = 1; i <= dim; ++i) {
            for (unsigned long j = 1; j <= dim; ++j) {
                auto &cell = m_buffer_pheronome[i * stride + j];
                cell[0] *= beta;
                cell[1] *= beta;
            }
        }
    #endif
    }

    void mark_pheronome(const position_t& pos) {
        int i = pos.x;
        int j = pos.y;
        assert(i >= 0 && i < static_cast<int>(m_dim));
        assert(j >= 0 && j < static_cast<int>(m_dim));

        const pheronome_t& left_cell   = (*this)(i - 1, j);
        const pheronome_t& right_cell  = (*this)(i + 1, j);
        const pheronome_t& upper_cell  = (*this)(i, j - 1);
        const pheronome_t& bottom_cell = (*this)(i, j + 1);

        double v1_left   = std::max(left_cell[0],   0.);
        double v2_left   = std::max(left_cell[1],   0.);
        double v1_right  = std::max(right_cell[0],  0.);
        double v2_right  = std::max(right_cell[1],  0.);
        double v1_upper  = std::max(upper_cell[0],  0.);
        double v2_upper  = std::max(upper_cell[1],  0.);
        double v1_bottom = std::max(bottom_cell[0], 0.);
        double v2_bottom = std::max(bottom_cell[1], 0.);

        std::size_t idx = (i + 1) * m_stride + (j + 1);
        m_buffer_pheronome[idx][0] =
            m_alpha * std::max({v1_left, v1_right, v1_upper, v1_bottom}) +
            (1 - m_alpha) * 0.25 * (v1_left + v1_right + v1_upper + v1_bottom);

        m_buffer_pheronome[idx][1] =
            m_alpha * std::max({v2_left, v2_right, v2_upper, v2_bottom}) +
            (1 - m_alpha) * 0.25 * (v2_left + v2_right + v2_upper + v2_bottom);
    }

    void update( ) {
        m_map_of_pheronome.swap( m_buffer_pheronome );
        cl_update( );
        m_map_of_pheronome[( m_pos_food.x + 1 ) * m_stride + m_pos_food.y + 1][0] = 1;
        m_map_of_pheronome[( m_pos_nest.x + 1 ) * m_stride + m_pos_nest.y + 1][1] = 1;
    }

private:
    size_t index( const position_t& pos ) const
    {
      return (pos.x+1)*m_stride + pos.y + 1;
    }
    /**
     * @brief Mets à jour les conditions limites sur les cellules fantômes
     * @details Mets à jour les conditions limites sur les cellules fantômes :
     *     pour l'instant, on se contente simplement de mettre ces cellules avec
     *     des valeurs à -1 pour être sûr que les fourmis évitent ces cellules
     */
    void cl_update( ) {
        // On mets tous les bords à -1 pour les marquer comme indésirables :
        for ( unsigned long j = 0; j < m_stride; ++j ) {
            m_map_of_pheronome[j]                            = {{-1., -1.}};
            m_map_of_pheronome[j + m_stride * ( m_dim + 1 )] = {{-1., -1.}};
            m_map_of_pheronome[j * m_stride]                 = {{-1., -1.}};
            m_map_of_pheronome[j * m_stride + m_dim + 1]     = {{-1., -1.}};
        }
    }
    unsigned long              m_dim, m_stride;
    double                     m_alpha, m_beta;
    std::vector< pheronome_t > m_map_of_pheronome, m_buffer_pheronome;
    position_t m_pos_nest, m_pos_food;
};

#endif