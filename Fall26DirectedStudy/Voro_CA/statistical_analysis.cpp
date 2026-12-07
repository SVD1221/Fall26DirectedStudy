#include "scripts/Voro_2d.h"
#include "scripts/CA_2d.h"

#include "/usr/local/include/voro++/voro++.hh"

#include <iostream>

using namespace std;

// randomness
int SEED = time(0);
void set_seed()
{
    srand(SEED);
    SEED += 1;
}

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

vector<int> createInitialStates(int num_seeds, float density, int rand_seed)
{
    srand(rand_seed);

    vector<int> states(num_seeds, 0);

    for(int i=0; i < num_seeds; i++) {
        if (rand() % 1000 < density*1000) {
            states[i] = 1;
        }
    }

    set_seed();

    return states;
}

voro::container_2d initializeContainer(int num_seeds, voro::container_2d &con, int lloyd_iterations, int rand_seed)
{
    srand(rand_seed);

    if (lloyd_iterations == 0) {
        voro::voronoicell_2d c(con);
        vector<int> domain = {con.bx, con.by};
        bool periodic = con.x_prd;
        
        voro::container_2d new_con(0,domain[0], 0,domain[1], domain[0],domain[1], periodic, periodic, num_seeds);
        for(int i=0; i < num_seeds; i++) {
            double x = 10.0*rand()/RAND_MAX;
            double y = 10.0*rand()/RAND_MAX;
            new_con.put(i, x, y);
        }

        set_seed();

        return new_con;
    }
    else {
        for(int i=0; i < num_seeds; i++) {
            double x = 10.0*rand()/RAND_MAX;
            double y = 10.0*rand()/RAND_MAX;
            con.put(i, x, y);
        }

        set_seed();

        return run_Lloyd(con, num_seeds, lloyd_iterations);
    }
}

Rule selectRule(int ruleset)
{
    Rule rule(RULES[ruleset]);
    return rule;
}

vector<int> neighborInfo(voro::container_2d &con, int num_seeds, bool include_boundary)
{
    vector<int> num_neighs(num_seeds, 0);
    voro::voronoicell_neighbor_2d c(con);
    for(auto cli = con.begin(); cli < con.end(); cli++)
    {
        if (con.compute_cell(c, cli)) {
            vector<int> neighbor_ids;
            c.neighbors(neighbor_ids);
            int c_id = con.pid(cli);

            if (include_boundary){
                num_neighs[c_id] = neighbor_ids.size();
            }
            else {
                for (int id : neighbor_ids) {
                    if (id >= 0){
                        num_neighs[c_id] += 1;
                    }
                }
            }
        }
    }

    vector<int> neigh_counts(13, 0);
    for (int i = 0; i < num_seeds; i++) {
        if (num_neighs[i] > 12){
            cout << "overflow (" << num_neighs[i] << ")" << endl;
        }
        else {
            neigh_counts[num_neighs[i]] += 1;
        }
    }

    return neigh_counts;
}

vector<float> measure(voro::container_2d &con, vector<int> states, int num_seeds)
{
    vector<int> live_neighs(num_seeds, 0);
    float num_live = 0;
    voro::voronoicell_neighbor_2d c(con);
    for(auto cli = con.begin(); cli < con.end(); cli++)
    {
        if (con.compute_cell(c, cli)) {
            vector<int> neighbor_ids;
            c.neighbors(neighbor_ids);
            int c_id = con.pid(cli);
            if (states[c_id] != 0) {
                for (int id : neighbor_ids) {
                    if (id >= 0 && states[c_id] != 0){
                        if (states[id] != 0) {
                            live_neighs[c_id] += 1;
                        }
                    }
                }
                num_live += 1;
            }
        }
    }

    float sum = .0;
    for (int i = 0; i < num_seeds; i++) {
        sum += live_neighs[i];
    }
    float live_neigh_mean = sum / num_live;

    return {num_live, live_neigh_mean};
}

// g++ statistical_analysis.cpp scripts/*.cpp -o statistical_analysis -lvoro++ -fopenmp -w

/** [Experiments] -- Static Voro CA
     * 1) Control   :   i) Domain 
     *                 ii) Density 
     *                iii) Seed Count
     *                 iv) Lloyd Iterations
     *                  v) Ruleset
     *    Variable  : Initial States
     * 
     * 2) Control   :   i) Initial States 
     *                 ii) Density 
     *                iii) Seed Count
     *                 iv) Lloyd Iterations
     *                  v) Ruleset
     *    Variable  : Domain
     * 
     * 3) Control   :   i) Initial States 
     *                 ii) Domain 
     *                iii) Seed Count
     *                 iv) Lloyd Iterations 
     *                  v) Ruleset
     *    Variable  : Density
     * 
     * 4) Control   :   i) Initial States 
     *                 ii) Domain 
     *                iii) Density
     *                 iv) Seed Count
     *                  v) Ruleset
     *    Variable  : Lloyd Iterations
     * 
     * 5) Control   :   i) Initial States 
     *                 ii) Domain 
     *                iii) Density
     *                 iv) Seed Count
     *                  v) Lloyd Iterations
     *    Variable  : Ruleset
     */

    /** [Measure]
     * (a) cell-type distribution over time
     * (b) living neighbors distribution over time
     * (c) average neighbor count
     */

int main()
{
    // filename to store output
    char filename[] = "output/statistics/experiment";

    // BASE Behavior Parameters
    int BASE_num_seeds = 500;
    int BASE_lloyd_iterations = 20;
    float BASE_density = 0.5;
    int BASE_ruleset = 0;
    int BASE_structure_rnd_seed = time(0);
    int BASE_state_rnd_seed = time(0);

    // Domain Parameters
    bool periodic = true;
    bool boundary_is_neighbor = false;
    int boundary_state = 0;
    vector<int> domain_size = {10, 10};
    int iterations = 50;

    // General Set-up
    ofstream file;
    file.open(filename);
    // file << "Behavior: ";
    file << iterations << endl;
    // file << "Domain: ";
    file << periodic;
    file << " " << ((!periodic) ? to_string(boundary_is_neighbor) : "-1");
    file << " " << ((!periodic) ? to_string(boundary_state) : "-1") << endl;

    // i) Initial State 
    // ii) Domain 
    // iii) Seed Count
    // iv) Lloyd Iterations
    // v) Density
    // vi) Ruleset

    // Experiments
    int num_trials = 10;
    vector<int> experiment = {6};
    // file << "Experiment: ";
    for (int ex = 0; ex < experiment.size(); ex++) {
        file << experiment[ex];
    }
    file << " ";
    file << num_trials << endl;

    vector<int> neigh_count;
    vector<int> live_cell_distr(iterations, 0);
    vector<float> avg_live_neighs(iterations, 0);

    int num_seeds = BASE_num_seeds;
    int lloyd_iterations = BASE_lloyd_iterations;
    float density = BASE_density;
    int ruleset = BASE_ruleset;
    int structure_rnd_seed = BASE_structure_rnd_seed;
    int state_rnd_seed = BASE_state_rnd_seed;

    int group_size = 1;
    if (experiment.size() > 1) {
        group_size = 10;
    }

    for (int trial = 0; trial < num_trials; trial++) {
        
        for (int ex = 0; ex < experiment.size(); ex++) {
            if (experiment[ex] == 1) {
                state_rnd_seed = rand();
            }
            else if (experiment[ex] == 2) {
                structure_rnd_seed = rand();
            }
            else if (experiment[ex] == 3) {
                num_seeds = 100+10*(trial/group_size);
            }
            else if (experiment[ex] == 4) {
                lloyd_iterations = trial/group_size;
            }
            else if (experiment[ex] == 5) {
                density = (trial+100)/(num_trials+100.0);
            }
            else if (experiment[ex] == 6) {
                ruleset = trial % RULES.size();
            }
        }
        vector<int> initial_state = createInitialStates(num_seeds, density, state_rnd_seed);
        voro::container_2d pre_con = create_Voro_Container(domain_size, num_seeds, periodic);
        voro::container_2d con = initializeContainer(num_seeds, pre_con, lloyd_iterations, structure_rnd_seed);
        Rule rule = selectRule(ruleset);
        CASystem ca(rule, con, num_seeds, boundary_is_neighbor, boundary_state);
        
        // Domain - Density - Seed Count - Lloyd Iterations - Ruleset - Initial State
        vector<float> parameters = {structure_rnd_seed, density, num_seeds, lloyd_iterations, ruleset, state_rnd_seed};

        // Compute Measurements
        neigh_count = neighborInfo(con, num_seeds, boundary_is_neighbor);

        vector<int> curr_state = initial_state;
        for (int i = 0; i < iterations; i++) {
            // info
            vector<float> stats = measure(con, curr_state, num_seeds);
            live_cell_distr[i] = stats[0];
            avg_live_neighs[i] = stats[1];

            curr_state = ca.applyCA(curr_state);
        }

        pre_con.clear();

        // Add to file
        writeTo(&file, &parameters);
        writeTo(&file, &neigh_count);
        writeTo(&file, &live_cell_distr);
        writeTo(&file, &avg_live_neighs);
    }

    file.close();
}
