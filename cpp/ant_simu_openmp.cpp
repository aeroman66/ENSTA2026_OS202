#include <vector>
#include <iostream>
#include <random>
#include <chrono>
#include <string>
#include <cstring>
#include <memory>
#include <algorithm>
#include <cstdint>
#ifdef _OPENMP
  #include <omp.h>
#endif

#include "fractal_land.hpp"
#include "ant.hpp"
#include "pheronome.hpp"
#include "renderer.hpp"
#include "window.hpp"
#include "rand_generator.hpp"

struct StepTimes {
    double ants_s   = 0.0;
    double evap_s   = 0.0;
    double update_s = 0.0;
};

static inline double seconds_since(const std::chrono::steady_clock::time_point& t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// -------------------------
// SoA (vectorised) version
// -------------------------
// Convention:
//   astate[i] = 0 => unloaded, 1 => loaded
static inline void advance_one_soa(
    std::size_t i,
    std::vector<int>& ax,
    std::vector<int>& ay,
    std::vector<std::uint8_t>& astate,
    std::vector<std::size_t>& aseed,
    pheronome& phen,
    const fractal_land& land,
    const position_t& pos_food,
    const position_t& pos_nest,
    std::size_t& cpteur_food,
    double eps)
{
    auto ant_choice = [&]() mutable { return rand_double(0., 1., aseed[i]); };
    auto dir_choice = [&]() mutable { return rand_int32(1, 4, aseed[i]); };

    double consumed_time = 0.0;
    while (consumed_time < 1.0) {
        const int ind_pher = (astate[i] ? 1 : 0);
        const double choix = ant_choice();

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
            // Random move: keep same behaviour as ant.cpp (reject forbidden cells)
            do {
                newx = oldx;
                newy = oldy;
                const int d = dir_choice();
                if (d == 1) newx -= 1;
                if (d == 2) newy -= 1;
                if (d == 3) newx += 1;
                if (d == 4) newy += 1;
            } while (phen[position_t{newx, newy}][ind_pher] == -1.0);
        } else {
            // Greedy move: keep same tie-breaking order as ant.cpp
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
            if (astate[i]) cpteur_food += 1;
            astate[i] = 0;
        }
        if (ax[i] == pos_food.x && ay[i] == pos_food.y) {
            astate[i] = 1;
        }
    }
}

// -------------------------
// OpenMP ants (SOA) helpers
// -------------------------
static inline pheronome::pheronome_t compute_pher_update(const pheronome& phen, int x, int y) {
    const double a = phen.alpha();

    const auto& left   = phen(x - 1, y);
    const auto& right  = phen(x + 1, y);
    const auto& up     = phen(x, y - 1);
    const auto& down   = phen(x, y + 1);

    const double v1_left   = std::max(left[0],   0.0);
    const double v1_right  = std::max(right[0],  0.0);
    const double v1_up     = std::max(up[0],     0.0);
    const double v1_down   = std::max(down[0],   0.0);

    const double v2_left   = std::max(left[1],   0.0);
    const double v2_right  = std::max(right[1],  0.0);
    const double v2_up     = std::max(up[1],     0.0);
    const double v2_down   = std::max(down[1],   0.0);

    pheronome::pheronome_t out;
    out[0] = a * std::max({v1_left, v1_right, v1_up, v1_down})
           + (1.0 - a) * 0.25 * (v1_left + v1_right + v1_up + v1_down);
    out[1] = a * std::max({v2_left, v2_right, v2_up, v2_down})
           + (1.0 - a) * 0.25 * (v2_left + v2_right + v2_up + v2_down);
    return out;
}

static inline void local_mark_delta(
    int x, int y,
    const pheronome& phen,
    pheronome::pheronome_t* delta,
    std::vector<std::size_t>& touched)
{
    const std::size_t idx = phen.idx_xy(x, y);
    auto& d = delta[idx];
    // sentinel for "untouched" is (-1,-1) since valid pheromones are >= 0
    if (d[0] < 0.0 && d[1] < 0.0) {
        touched.push_back(idx);
    }
    const auto v = compute_pher_update(phen, x, y);
    d[0] = std::max(d[0], v[0]);
    d[1] = std::max(d[1], v[1]);
}

static inline void advance_one_soa_omp(
    std::size_t i,
    std::vector<int>& ax,
    std::vector<int>& ay,
    std::vector<std::uint8_t>& astate,
    std::vector<std::size_t>& aseed,
    const pheronome& phen,
    const fractal_land& land,
    const position_t& pos_food,
    const position_t& pos_nest,
    unsigned long long& local_food,
    double eps,
    pheronome::pheronome_t* delta,
    std::vector<std::size_t>& touched)
{
    auto ant_choice = [&]() mutable { return rand_double(0., 1., aseed[i]); };
    auto dir_choice = [&]() mutable { return rand_int32(1, 4, aseed[i]); };

    double consumed_time = 0.0;
    while (consumed_time < 1.0) {
        const int ind_pher = (astate[i] ? 1 : 0);
        const double choix = ant_choice();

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
            do {
                newx = oldx;
                newy = oldy;
                const int d = dir_choice();
                if (d == 1) newx -= 1;
                if (d == 2) newy -= 1;
                if (d == 3) newx += 1;
                if (d == 4) newy += 1;
            } while (phen[position_t{newx, newy}][ind_pher] == -1.0);
        } else {
            if (phen(newx - 1, newy)[ind_pher] == max_phen) newx -= 1;
            else if (phen(newx + 1, newy)[ind_pher] == max_phen) newx += 1;
            else if (phen(newx, newy - 1)[ind_pher] == max_phen) newy -= 1;
            else newy += 1;
        }

        consumed_time += land(newx, newy);
        local_mark_delta(newx, newy, phen, delta, touched);

        ax[i] = newx;
        ay[i] = newy;

        if (ax[i] == pos_nest.x && ay[i] == pos_nest.y) {
            if (astate[i]) local_food += 1ULL;
            astate[i] = 0;
        }
        if (ax[i] == pos_food.x && ay[i] == pos_food.y) {
            astate[i] = 1;
        }
    }
}

static StepTimes advance_time_timed(const fractal_land& land, pheronome& phen,
                                    const position_t& pos_nest, const position_t& pos_food,
                                    std::vector<ant>& ants, std::size_t& cpteur)
{
    StepTimes out;

    auto t0 = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < ants.size(); ++i)
        ants[i].advance(phen, land, pos_food, pos_nest, cpteur);
    out.ants_s = seconds_since(t0);

    t0 = std::chrono::steady_clock::now();
    phen.do_evaporation();
    out.evap_s = seconds_since(t0);

    t0 = std::chrono::steady_clock::now();
    phen.update();
    out.update_s = seconds_since(t0);

    return out;
}

static StepTimes advance_time_timed_soa(const fractal_land& land, pheronome& phen,
                                        const position_t& pos_nest, const position_t& pos_food,
                                        std::vector<int>& ax,
                                        std::vector<int>& ay,
                                        std::vector<std::uint8_t>& astate,
                                        std::vector<std::size_t>& aseed,
                                        std::size_t& cpteur,
                                        double eps)
{
    StepTimes out;

    auto t0 = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < ax.size(); ++i)
        advance_one_soa(i, ax, ay, astate, aseed, phen, land, pos_food, pos_nest, cpteur, eps);
    out.ants_s = seconds_since(t0);

    t0 = std::chrono::steady_clock::now();
    phen.do_evaporation();
    out.evap_s = seconds_since(t0);

    t0 = std::chrono::steady_clock::now();
    phen.update();
    out.update_s = seconds_since(t0);

    return out;
}

static StepTimes advance_time_timed_soa_omp(
    const fractal_land& land,
    pheronome& phen,
    const position_t& pos_nest,
    const position_t& pos_food,
    std::vector<int>& ax,
    std::vector<int>& ay,
    std::vector<std::uint8_t>& astate,
    std::vector<std::size_t>& aseed,
    std::size_t& cpteur,
    double eps,
    std::vector<std::vector<pheronome::pheronome_t>>& deltas,
    std::vector<std::vector<std::size_t>>& touched)
{
    StepTimes out;

    auto t0 = std::chrono::steady_clock::now();

    unsigned long long food_inc_total = 0ULL;

#ifdef _OPENMP
    #pragma omp parallel reduction(+:food_inc_total)
    {
        const int tid = omp_get_thread_num();
        auto* delta = deltas[tid].data();
        auto& tlist = touched[tid];
        unsigned long long local_food = 0ULL;

        #pragma omp for schedule(static)
        for (std::size_t i = 0; i < ax.size(); ++i) {
            advance_one_soa_omp(i, ax, ay, astate, aseed,
                                phen, land, pos_food, pos_nest,
                                local_food, eps, delta, tlist);
        }
        food_inc_total += local_food;
    }
#else
    // Fallback (no OpenMP): same as sequential SoA
    for (std::size_t i = 0; i < ax.size(); ++i)
        advance_one_soa(i, ax, ay, astate, aseed, phen, land, pos_food, pos_nest, cpteur, eps);
#endif

    cpteur += static_cast<std::size_t>(food_inc_total);

    // Merge thread-local deltas into the global buffer with a deterministic rule: MAX.
    // This matches the spirit of the Readme MPI method 1 (MAX merge).
    auto* buf = phen.buffer_data();
    for (std::size_t tid = 0; tid < touched.size(); ++tid) {
        auto& tlist = touched[tid];
        auto& delta_vec = deltas[tid];
        for (std::size_t k = 0; k < tlist.size(); ++k) {
            const std::size_t idx = tlist[k];
            buf[idx][0] = std::max(buf[idx][0], delta_vec[idx][0]);
            buf[idx][1] = std::max(buf[idx][1], delta_vec[idx][1]);
            // reset for next iteration
            delta_vec[idx] = {{-1.0, -1.0}};
        }
        tlist.clear();
    }

    out.ants_s = seconds_since(t0);

    t0 = std::chrono::steady_clock::now();
    phen.do_evaporation();
    out.evap_s = seconds_since(t0);

    t0 = std::chrono::steady_clock::now();
    phen.update();
    out.update_s = seconds_since(t0);

    return out;
}

static void print_help(const char* prog) {
    std::cout
        << "Usage: " << prog << " [options]\n"
        << "Options:\n"
        << "  --algo {oop|soa} Choose implementation (default: oop)\n"
        << "  --omp-ants        OpenMP parallelisation of ants loop (SOA only)\n"
        << "  --steps N         Run exactly N iterations then exit (default: 0 = run until quit)\n"
        << "  --warmup W        Ignore first W iterations in timing stats (default: 200)\n"
        << "  --print-every K   Print average timings every K counted iterations (default: 200)\n"
        << "  --nogui           Disable rendering (compute-only benchmark)\n"
        << "  --seed S          RNG seed (default: 2026)\n"
        << "  --ants A          Number of ants (default: 5000)\n"
        << "  --eps E           Exploration coefficient (default: 0.8)\n"
        << "  --alpha A         Chaos coefficient (default: 0.7)\n"
        << "  --beta B          Evaporation coefficient (default: 0.999)\n"
        << "  --help            Show this message\n";
}

int main(int nargs, char* argv[])
{
    // ---- defaults (same as your original file) ----
    std::size_t seed = 2026;
    int nb_ants = 5000;
    double eps = 0.8;
    double alpha = 0.7;
    double beta = 0.999;

    position_t pos_nest{256, 256};
    position_t pos_food{500, 500};

    std::size_t steps = 0;          // 0 => infinite until quit
    std::size_t warmup = 200;
    std::size_t print_every = 200;
    bool nogui = false;

    enum class Algo { OOP, SOA };
    Algo algo = Algo::OOP;
    bool omp_ants = false;

    // ---- parse args ----
    for (int i = 1; i < nargs; ++i) {
        const std::string a = argv[i];
        auto need_val = [&](const char* opt) {
            if (i + 1 >= nargs) {
                std::cerr << "Missing value after " << opt << "\n";
                std::exit(1);
            }
        };

        if (a == "--help") {
            print_help(argv[0]);
            return 0;
        } else if (a == "--algo") {
            need_val("--algo");
            std::string v = argv[++i];
            if (v == "oop") algo = Algo::OOP;
            else if (v == "soa") algo = Algo::SOA;
            else {
                std::cerr << "Unknown --algo value: " << v << "\n";
                return 1;
            }
        } else if (a == "--nogui") {
            nogui = true;
        } else if (a == "--omp-ants") {
            omp_ants = true;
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
            nb_ants = std::stoi(argv[++i]);
        } else if (a == "--eps") {
            need_val("--eps");
            eps = std::stod(argv[++i]);
        } else if (a == "--alpha") {
            need_val("--alpha");
            alpha = std::stod(argv[++i]);
        } else if (a == "--beta") {
            need_val("--beta");
            beta = std::stod(argv[++i]);
        } else {
            std::cerr << "Unknown option: " << a << "\n";
            print_help(argv[0]);
            return 1;
        }
    }

    // SoA mode: keep things simple (renderer is written for std::vector<ant>)
    if (!nogui && algo == Algo::SOA) {
        std::cerr << "SOA mode requires --nogui (renderer not adapted).\n";
        return 1;
    }

    if (algo != Algo::SOA && omp_ants) {
        std::cerr << "--omp-ants is only implemented for --algo soa.\n";
        return 1;
    }

    // ---- SDL init only if GUI is enabled ----
    bool sdl_inited = false;
    if (!nogui) {
        if (SDL_Init(SDL_INIT_VIDEO) != 0) {
            std::cerr << "SDL_Init failed: " << SDL_GetError() << "\n";
            return 1;
        }
        sdl_inited = true;
    }

    /*
    std::cout << "[omp] max_threads=" << omp_get_max_threads() << "\n";

    #pragma omp parallel
    {
        #pragma omp single
        std::cout << "[omp] running_with_threads=" << omp_get_num_threads() << "\n";
    }
    */

    // ---- land generation (same logic as original) ----
    fractal_land land(8, 2, 1., 1024);

    double max_val = 0.0;
    double min_val = 0.0;
    for (fractal_land::dim_t i = 0; i < land.dimensions(); ++i)
        for (fractal_land::dim_t j = 0; j < land.dimensions(); ++j) {
            max_val = std::max(max_val, land(i, j));
            min_val = std::min(min_val, land(i, j));
        }

    double delta = max_val - min_val;
    for (fractal_land::dim_t i = 0; i < land.dimensions(); ++i)
        for (fractal_land::dim_t j = 0; j < land.dimensions(); ++j)
            land(i, j) = (land(i, j) - min_val) / delta;

    // ---- ants init ----
    ant::set_exploration_coef(eps);

    std::vector<ant> ants;
    if (algo == Algo::OOP) {
        ants.reserve(static_cast<std::size_t>(nb_ants));
    }

    // SoA containers
    std::vector<int> ax, ay;
    std::vector<std::uint8_t> astate;
    std::vector<std::size_t> aseed;

    // positions random + give each ant a distinct seed (important for diversity)
    auto gen_ant_pos = [&land, &seed]() { return rand_int32(0, land.dimensions() - 1, seed); };
    if (algo == Algo::OOP) {
        for (int i = 0; i < nb_ants; ++i) {
            // distinct per-ant seed (deterministic & reproducible)
            std::size_t ant_seed = seed + 2654435761u * static_cast<std::size_t>(i + 1);
            ants.emplace_back(position_t{gen_ant_pos(), gen_ant_pos()}, ant_seed);
        }
    } else {
        ax.resize(nb_ants);
        ay.resize(nb_ants);
        astate.assign(nb_ants, 0);
        aseed.resize(nb_ants);
        for (int i = 0; i < nb_ants; ++i) {
            ax[i] = gen_ant_pos();
            ay[i] = gen_ant_pos();
            aseed[i] = seed + 2654435761u * static_cast<std::size_t>(i + 1);
        }
    }

    // ---- pheromone ----
    pheronome phen(land.dimensions(), pos_food, pos_nest, alpha, beta);

    // OpenMP ants (SOA): thread-local delta buffers + touched lists
    std::vector<std::vector<pheronome::pheronome_t>> deltas;
    std::vector<std::vector<std::size_t>> touched;
    if (algo == Algo::SOA && omp_ants) {
#ifdef _OPENMP
        const int nt = omp_get_max_threads();
#else
        const int nt = 1;
#endif
        deltas.assign(nt, std::vector<pheronome::pheronome_t>(phen.buffer_size(), {{-1.0, -1.0}}));
        touched.assign(nt, {});
        // heuristic reserve: a few moves per ant
        for (int t = 0; t < nt; ++t) touched[t].reserve(static_cast<std::size_t>(nb_ants) * 4 / static_cast<std::size_t>(nt) + 64);
    }

    // ---- GUI objects (only if GUI enabled) ----
    std::unique_ptr<Window> win;
    std::unique_ptr<Renderer> renderer;
    SDL_Event event;

    if (!nogui) {
        win = std::make_unique<Window>("Ant Simulation",
                                       2 * land.dimensions() + 10,
                                       land.dimensions() + 266);
        renderer = std::make_unique<Renderer>(land, phen, pos_nest, pos_food, ants);
    }

    // ---- main loop ----
    std::size_t food_quantity = 0;
    bool cont_loop = true;
    bool not_food_in_nest = true;
    std::size_t it = 0;

    // timing accumulators (windowed)
    double sum_ants = 0.0, sum_evap = 0.0, sum_update = 0.0, sum_render = 0.0;
    std::size_t counted = 0;

    while (cont_loop) {
        ++it;

        if (!nogui) {
            while (SDL_PollEvent(&event)) {
                if (event.type == SDL_QUIT)
                    cont_loop = false;
            }
        }

        StepTimes st;
        if (algo == Algo::OOP) {
            st = advance_time_timed(land, phen, pos_nest, pos_food, ants, food_quantity);
        } else {
            if (omp_ants) {
                st = advance_time_timed_soa_omp(land, phen, pos_nest, pos_food,
                                                ax, ay, astate, aseed,
                                                food_quantity, eps,
                                                deltas, touched);
            } else {
                st = advance_time_timed_soa(land, phen, pos_nest, pos_food, ax, ay, astate, aseed, food_quantity, eps);
            }
        }

        double t_render = 0.0;
        if (!nogui) {
            auto t0 = std::chrono::steady_clock::now();
            renderer->display(*win, food_quantity);
            win->blit();
            t_render = seconds_since(t0);
        }

        if (not_food_in_nest && food_quantity > 0) {
            std::cout << "La première nourriture est arrivée au nid a l'iteration " << it << "\n";
            not_food_in_nest = false;
        }

        // stats: ignore warmup iterations
        if (it > warmup) {
            sum_ants += st.ants_s;
            sum_evap += st.evap_s;
            sum_update += st.update_s;
            sum_render += t_render;
            counted++;

            if (print_every > 0 && (counted % print_every == 0)) {
                const double avg_ants = sum_ants / counted;
                const double avg_evap = sum_evap / counted;
                const double avg_upd  = sum_update / counted;
                const double avg_rend = (nogui ? 0.0 : sum_render / counted);
                const double avg_tot  = avg_ants + avg_evap + avg_upd + avg_rend;

                std::cout
                    << "[perf] avg/" << counted
                    << " : ants=" << avg_ants << "s"
                    << ", evap=" << avg_evap << "s"
                    << ", update=" << avg_upd  << "s"
                    << ", render=" << avg_rend << "s"
                    << ", total=" << avg_tot  << "s"
                    << ", food=" << food_quantity
                    << "\n";

                // reset window
                sum_ants = sum_evap = sum_update = sum_render = 0.0;
                counted = 0;
            }
        }

        // stop after --steps N if requested
        if (steps > 0 && it >= steps)
            cont_loop = false;
    }

    if (sdl_inited) SDL_Quit();
    return 0;
}