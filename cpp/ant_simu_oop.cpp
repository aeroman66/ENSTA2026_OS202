#include <vector>
#include <iostream>
#include <random>
#include <chrono>
#include <string>
#include <cstring>
#include <memory>
#include <algorithm>
#include <omp.h>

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

static void print_help(const char* prog) {
    std::cout
        << "Usage: " << prog << " [options]\n"
        << "Options:\n"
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
        } else if (a == "--nogui") {
            nogui = true;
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
    ants.reserve(static_cast<std::size_t>(nb_ants));

    // positions random + give each ant a distinct seed (important for diversity)
    auto gen_ant_pos = [&land, &seed]() { return rand_int32(0, land.dimensions() - 1, seed); };
    for (int i = 0; i < nb_ants; ++i) {
        // distinct per-ant seed (deterministic & reproducible)
        std::size_t ant_seed = seed + 2654435761u * static_cast<std::size_t>(i + 1);
        ants.emplace_back(position_t{gen_ant_pos(), gen_ant_pos()}, ant_seed);
    }

    // ---- pheromone ----
    pheronome phen(land.dimensions(), pos_food, pos_nest, alpha, beta);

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

        StepTimes st = advance_time_timed(land, phen, pos_nest, pos_food, ants, food_quantity);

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
