#include "scripts/Voro_2d.h"
#include "scripts/CA_2d.h"

#include "/usr/local/include/voro++/voro++.hh"

#include <iostream>
#include <cmath>

// g++ Voro_CA.cpp scripts/*.cpp -o Voro_CA -lvoro++ -fopenmp -w

int set_seed(int seed)
{
    if (seed == -1) {
        int random_seed = rand();
        srand(random_seed);
        return random_seed;
    }
    else {
        srand(seed);
        return seed;
    }
}

Rule selectRule(int ruleset)
{
    vector<vector<vector<vector<float>>>> RULES = {
        // standard life
        {{{0, 0, 0, 1, 0, 0},
          {0, 0, 0, 1, 1, 0}},
         {{0, 0, 1, 0, 0, 0, 0},
          {0, 0, 0, 1, 1, 1, 0}},
         {{0, 0, 0, 1, 0, 0, 0, 0},
          {0, 0, 1, 1, 1, 0, 0, 0}}},
        // split life
        {{{0, 0, 0, 1, 0, 0},
          {0, 0, 0, 1, 1, 0}},
         {{1, 1, 1, 1, 1, 1, 1},
          {0, 0, 0, 0, 0, 0, 0}},
         {{0, 0, 0, 1, 0, 0, 0, 0},
          {0, 0, 1, 1, 1, 0, 0, 0}}}
    };
    Rule rule(RULES[ruleset]);
    return rule;
}

vector<int> createInitialStates(int num_seeds, float density)
{
    vector<int> states(num_seeds, 0);

    for(int i=0; i < num_seeds; i++) {
        if (rand() % 1000 < density*1000) {
            states[i] = 1;
        }
    }

    return states;
}

void initializeContainer(int num_seeds, voro::container_2d &con)
{
     for(int i=0; i < num_seeds; i++) {
        double x = 10.0*rand()/RAND_MAX;
        double y = 10.0*rand()/RAND_MAX;
        con.put(i, x, y);
    }
}

int main()
{
    // Pick a channel for data from dynamic voro ca's to be stored
    int channel = 4;

    // Other parameters
    int num_seeds = 500;
    int iterations = 50; //not properly running lloyd
    int lloyd_iterations = 30;
    float density = 0.5;
    int ruleset = 0;
    bool periodic = true;
    bool boundary_is_neighbor = false;
    int boundary_state = 0;
    vector<int> domain_size = {10, 10};
    int structure_rnd_seed = 1466869545;
    int state_rnd_seed = 779136691;

    // Build Voronoi container and fill
    Rule rule = selectRule(ruleset);
    voro::container_2d con = create_Voro_Container(domain_size, num_seeds, periodic, lloyd_iterations);
    set_seed(structure_rnd_seed);
    initializeContainer(num_seeds, con);
    set_seed(state_rnd_seed);
    vector<int> initial_state = createInitialStates(num_seeds, density);

    // Dynamic Voro CA under Lloyd's Algo
    // CASystem ca(rule, con, num_seeds, boundary_is_neighbor, boundary_state);
    // print_Dynamic_Voro_CA_Evolution(initial_state, ca, iterations, ca_cycle, lloyd_cycle, random_seed, "output/dynamic_Voro_CA/channel"+std::to_string(channel));

    // Static Voro CA with Lloyd iterations
    CASystem ca(rule, con, num_seeds, boundary_is_neighbor, boundary_state);
    print_CA_Evolution(initial_state, ca, iterations, "output/static_Voro_CA/ca_evolution.txt");
    print_Voro_Cells(con, "output/static_Voro_CA/voro_seeds.txt");

    // Static Voro CA with random seeds
    // CASystem ca(rule, con, num_seeds, boundary_is_neighbor, boundary_state);
    // print_CA_Evolution(initial_state, ca, iterations, "output/static_Voro_CA/ca_evolution.txt");
    // print_Voro_Cells(con, "output/static_Voro_CA/voro_seeds.txt");

    // Run Lloyd's algorithm and output the animation
    // int lloyd_iterations = 30;
    // print_Lloyd_Evolution(con, num_seeds, lloyd_iterations);

    return 0;
}
