// MPI version (method 1): full map replicated on each rank, ants are distributed.
// Pheromone maps are merged each iteration with MPI_Allreduce(..., MPI_MAX).
// Food counter is merged with MPI_Allreduce(..., MPI_SUM).

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "fractal_land.hpp"
#include "pheronome.hpp"
#include "rand_generator.hpp"

struct StepTimes {
    double ants_s   = 0.0;  // local ants compute time
    double reduce_s = 0.0;  // allreduce (pheromones + food)
    double evap_s   = 0.0;
    double update_s = 0.0;
};

static inline double seconds_since(const std::chrono::steady_clock::time_point& t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// SoA (vectorised) ant advance.
// Convention: astate[i] = 0 => unloaded, 1 => loaded
static inline unsigned long long advance_one_soa(
    std::size_t i,
    std::vector<int>& ax,
    std::vector<int>& ay,
    std::vector<std::uint8_t>& astate,
    std::vector<std::size_t>& aseed,
    pheronome& phen,
    const fractal_land& land,
    const position_t& pos_food,
    const position_t& pos_nest,
    double eps)
{
    auto rand01  = [&]() mutable { return rand_double(0.0, 1.0, aseed[i]); };
    auto randdir = [&]() mutable { return rand_int32(1, 4, aseed[i]); };

    unsigned long long food_inc = 0ULL;
    double consumed_time = 0.0;

    while (consumed_time < 1.0) {
        const int ind_pher = (astate[i] ? 1 : 0);
        const double choix = rand01();

        const int oldx = ax[i];
        const int oldy = ay[i];
        int newx = oldx;
        int newy = oldy;

        const double max_phen = std::max({
            phen(newx - 1, newy)[ind_pher],
            phen(newx + 1, newy)[ind_pher],
            phen(newx, newy - 1)[ind_pher],
            phen(newx, newy + 1)[ind_pher]
        });

        if ((choix > eps) || (max_phen <= 0.0)) {
            // Random move (reject forbidden cells)
            do {
                newx = oldx;
                newy = oldy;
                const int d = randdir();
                if (d == 1) newx -= 1;
                else if (d == 2) newy -= 1;
                else if (d == 3) newx += 1;
                else newy += 1;
            } while (phen[position_t{newx, newy}][ind_pher] == -1.0);
        } else {
            // Greedy move (keep tie-breaking order)
            if (phen(newx - 1, newy)[ind_pher] == max_phen) newx -= 1;
            else if (phen(newx + 1, newy)[ind_pher] == max_phen) newx += 1;
            else if (phen(newx, newy - 1)[ind_pher] == max_phen) newy -= 1;
            else newy += 1;
        }

        consumed_time += land(newx, newy);
        phen.mark_pheronome(position_t{newx, newy});

        ax[i] = newx;
        ay[i] = newy;

        if (ax[i] == pos_nest.x && ay[i] == pos_nest.y) {
            if (astate[i]) food_inc += 1ULL;
            astate[i] = 0;
        }
        if (ax[i] == pos_food.x && ay[i] == pos_food.y) {
            astate[i] = 1;
        }
    }

    return food_inc;
}

static void print_help(const char* prog, bool root) {
    if (!root) return;
    std::cout
        << "Usage: " << prog << " [options]\n"
        << "Options:\n"
        << "  --steps N         Run exactly N iterations then exit (default: 0 = run forever)\n"
        << "  --warmup W        Ignore first W iterations in timing stats (default: 200)\n"
        << "  --print-every K   Print average timings every K counted iterations (default: 200)\n"
        << "  --seed S          RNG seed (default: 2026)\n"
        << "  --ants A          Total number of ants (global) (default: 5000)\n"
        << "  --eps E           Exploration coefficient (default: 0.8)\n"
        << "  --alpha A         Chaos coefficient (default: 0.7)\n"
        << "  --beta B          Evaporation coefficient (default: 0.999)\n"
        << "  --help            Show this message\n";
}

int main(int nargs, char* argv[]) {
    MPI_Init(&nargs, &argv);
    int rank = 0, nproc = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    const bool root = (rank == 0);

    // ---- defaults ----
    std::size_t seed = 2026;
    int nb_ants_global = 5000;
    double eps = 0.8;
    double alpha = 0.7;
    double beta = 0.999;
    std::size_t steps = 0;
    std::size_t warmup = 200;
    std::size_t print_every = 200;

    // ---- parse args (all ranks parse the same argv) ----
    for (int i = 1; i < nargs; ++i) {
        const std::string a = argv[i];
        auto need_val = [&](const char* opt) {
            if (i + 1 >= nargs) {
                if (root) std::cerr << "Missing value after " << opt << "\n";
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        };

        if (a == "--help") {
            print_help(argv[0], root);
            MPI_Finalize();
            return 0;
        } else if (a == "--steps") {
            need_val("--steps");
            steps = std::stoull(argv[++i]);
        } else if (a == "--warmup") {
            need_val("--warmup");
            warmup = std::stoull(argv[++i]);
        } else if (a == "--print-every") {
            need_val("--print-every");
            print_every = std::stoull(argv[++i]);
        } else if (a == "--seed") {
            need_val("--seed");
            seed = std::stoull(argv[++i]);
        } else if (a == "--ants") {
            need_val("--ants");
            nb_ants_global = std::stoi(argv[++i]);
        } else if (a == "--eps") {
            need_val("--eps");
            eps = std::stod(argv[++i]);
        } else if (a == "--alpha") {
            need_val("--alpha");
            alpha = std::stod(argv[++i]);
        } else if (a == "--beta") {
            need_val("--beta");
            beta = std::stod(argv[++i]);
        } else if (a == "--nogui") {
            // accepted for compatibility; MPI version is always nogui.
        } else {
            if (root) {
                std::cerr << "Unknown option: " << a << "\n";
                print_help(argv[0], true);
            }
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    // ---- deterministic land generation (replicated) ----
    fractal_land land(8, 2, 1., 1024);
    double max_val = 0.0, min_val = 0.0;
    for (fractal_land::dim_t i = 0; i < land.dimensions(); ++i)
        for (fractal_land::dim_t j = 0; j < land.dimensions(); ++j) {
            max_val = std::max(max_val, land(i, j));
            min_val = std::min(min_val, land(i, j));
        }
    const double delta = max_val - min_val;
    for (fractal_land::dim_t i = 0; i < land.dimensions(); ++i)
        for (fractal_land::dim_t j = 0; j < land.dimensions(); ++j)
            land(i, j) = (land(i, j) - min_val) / delta;

    // fixed positions (same as your sequential code)
    position_t pos_nest{256, 256};
    position_t pos_food{500, 500};

    pheronome phen(land.dimensions(), pos_food, pos_nest, alpha, beta);

    // ---- distribute ants across ranks ----
    const int base = nb_ants_global / nproc;
    const int rem  = nb_ants_global % nproc;
    const int local_n = base + (rank < rem ? 1 : 0);
    const int offset  = rank * base + std::min(rank, rem);

    std::vector<int> ax(local_n), ay(local_n);
    std::vector<std::uint8_t> astate(local_n, 0);
    std::vector<std::size_t> aseed(local_n);

    // Deterministic init per global ant id (independent of nproc)
    auto seed_for_gid = [&](int gid) {
        return seed + 2654435761u * static_cast<std::size_t>(gid + 1);
    };
    auto pos_from_seed = [&](std::size_t s) {
        return rand_int32(0, land.dimensions() - 1, s);
    };
    for (int i = 0; i < local_n; ++i) {
        const int gid = offset + i;
        std::size_t s = seed_for_gid(gid);
        aseed[i] = s;
        ax[i] = pos_from_seed(s);
        ay[i] = pos_from_seed(s);
    }

    unsigned long long food_total = 0ULL;      // global (kept identical on all ranks)
    bool not_food_in_nest = true;

    double sum_ants = 0.0, sum_reduce = 0.0, sum_evap = 0.0, sum_update = 0.0;
    std::size_t counted = 0;

    std::size_t it = 0;
    const std::size_t max_it = (steps > 0 ? steps : std::numeric_limits<std::size_t>::max());
    for (; it < max_it; ++it) {
        const std::size_t iter = it + 1;

        StepTimes st;

        // ---- local ants ----
        auto t0 = std::chrono::steady_clock::now();
        unsigned long long local_food_inc = 0ULL;
        for (int i = 0; i < local_n; ++i) {
            local_food_inc += advance_one_soa(static_cast<std::size_t>(i), ax, ay, astate, aseed,
                                              phen, land, pos_food, pos_nest, eps);
        }
        st.ants_s = seconds_since(t0);

        // ---- global reductions (food SUM + pheromone MAX) ----
        t0 = std::chrono::steady_clock::now();

        unsigned long long global_food_inc = 0ULL;
        MPI_Allreduce(&local_food_inc, &global_food_inc, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        food_total += global_food_inc;

        // merge pheromone buffer with MAX
        const int count = static_cast<int>(phen.buffer_count_doubles());
        MPI_Allreduce(MPI_IN_PLACE, phen.buffer_raw(), count, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

        st.reduce_s = seconds_since(t0);

        // ---- evaporation + update (replicated, deterministic) ----
        t0 = std::chrono::steady_clock::now();
        phen.do_evaporation();
        st.evap_s = seconds_since(t0);

        t0 = std::chrono::steady_clock::now();
        phen.update();
        st.update_s = seconds_since(t0);

        if (root && not_food_in_nest && food_total > 0ULL) {
            std::cout << "La première nourriture est arrivée au nid a l'iteration " << iter << "\n";
            not_food_in_nest = false;
        }

        if (iter > warmup) {
            sum_ants   += st.ants_s;
            sum_reduce += st.reduce_s;
            sum_evap   += st.evap_s;
            sum_update += st.update_s;
            counted++;

            if (print_every > 0 && (counted % print_every == 0)) {
                const double avg_ants   = sum_ants / counted;
                const double avg_reduce = sum_reduce / counted;
                const double avg_evap   = sum_evap / counted;
                const double avg_update = sum_update / counted;
                const double avg_total  = avg_ants + avg_reduce + avg_evap + avg_update;

                // The global iteration time is dictated by the slowest rank.
                double g_ants=0, g_reduce=0, g_evap=0, g_update=0, g_total=0;
                MPI_Reduce(&avg_ants,   &g_ants,   1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
                MPI_Reduce(&avg_reduce, &g_reduce, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
                MPI_Reduce(&avg_evap,   &g_evap,   1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
                MPI_Reduce(&avg_update, &g_update, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
                MPI_Reduce(&avg_total,  &g_total,  1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

                if (root) {
                    std::cout
                        << "[perf] avg/" << counted
                        << " : ants="   << g_ants   << "s"
                        << ", reduce=" << g_reduce << "s"
                        << ", evap="   << g_evap   << "s"
                        << ", update=" << g_update << "s"
                        << ", total="  << g_total  << "s"
                        << ", food="   << food_total
                        << "\n";
                }

                sum_ants = sum_reduce = sum_evap = sum_update = 0.0;
                counted = 0;
            }
        }
    }

    MPI_Finalize();
    return 0;
}
