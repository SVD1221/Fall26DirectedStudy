#include "scripts/Voro_2d.h"
#include "scripts/CA_2d.h"

#include "/usr/local/include/voro++/voro++.hh"

#include <iostream>
#include <cmath>

// g++ Voro_CA.cpp scripts/*.cpp -o Voro_CA -lvoro++ -fopenmp -w

void set_seed(bool rand, int seed)
{
    if (rand) {
        int random_seed = time(0);
        srand(random_seed);
        std::cout<< "random seed: " << random_seed << endl;
    }
    else {
        srand(seed);
    }
}

void print_stats(voro::container_2d con, int num_seeds, bool include_boundary)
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

    vector<int> neighs_counts = {0, 0, 0};
    
    double sum, mean, standardDeviation = 0.0;

    int size = num_neighs.size();
    for (int i = 0; i < size; ++i) {
        if (num_neighs[i] < 6) {
            neighs_counts[0] += 1;
        }
        else if (num_neighs[i] > 6) {
            neighs_counts[2] += 1;
        }
        else {
            neighs_counts[1] += 1;
        }
        sum += num_neighs[i];
    }
    mean = sum / size;
    for (int i = 0; i < size; ++i) {
        standardDeviation += pow(num_neighs[i] - mean, 2);
    }
    standardDeviation = sqrt(standardDeviation / size);

    std::cout << "neighbor counts: " << neighs_counts[0] << " (<6), " << neighs_counts[1] << "(6), " << neighs_counts[2] << "(>6)" << std::endl;
    std::cout << "mean: " << mean << " - std: " << standardDeviation << std::endl;
}

int main()
{
    // Pick a channel for data from dynamic voro ca's to be stored
    int channel = 4;

    // Create a Voronoi container in a 10x10 domain
    std::vector<int> domain_size = {10, 10};

    // Insert rules/parameters here
    // [
    bool periodic = true;
    bool boundary_is_neighbor = false;
    int boundary_state = 0;
    int ca_cycle = 1;
    int lloyd_cycle = 2;

    Rule rule({
            // N=0 (n<=5)
            {{0, 0, 0, 1, 0, 0},
            {0, 0, 0, 1, 1, 0}
            },
            // N=1 (n=6)
            {{1, 1, 1, 1, 1, 1, 1},
            {0, 0, 0, 0, 0, 0, 0}
            },
            // N=2 (n>=7)
            {{0, 0, 0, 1, 0, 0, 0, 0},
            {0, 0, 1, 1, 1, 0, 0, 0}
            }
        });
    // ]

    // Other parameters
    int num_seeds = 250;
    int iterations = 50;

    // Apply random seed
    set_seed(true, 1794769999);

    // Build Voronoi container and fill
    voro::container_2d con = create_Voro_Container(domain_size, num_seeds, periodic);
    vector<int> states(num_seeds, 0);

    for(int i=0; i<num_seeds; i++) {
        double x = 10.0*rand()/RAND_MAX;
        double y = 10.0*rand()/RAND_MAX;
        con.put(i, x, y);
        states[i] = rand() % 2;
    }

    vector<int> initial_state = createRandomVec(0, 1, num_seeds);

    // Dynamic Voro CA under Lloyd's Algo
    // CASystem ca(rule, con, num_seeds, boundary_is_neighbor, boundary_state);
    // print_Dynamic_Voro_CA_Evolution(initial_state, ca, iterations, ca_cycle, lloyd_cycle, random_seed, "output/dynamic_Voro_CA/channel"+std::to_string(channel));

    // Static Voro CA with Lloyd iterations
    voro::container_2d final_con = run_Lloyd(con, num_seeds, 30);
    CASystem ca(rule, final_con, num_seeds, boundary_is_neighbor, boundary_state);
    print_CA_Evolution(initial_state, ca, iterations, "output/static_Voro_CA/ca_evolution.txt");
    print_Voro_Cells(final_con, "output/static_Voro_CA/voro_seeds.txt");

    // // Static Voro CA with random seeds
    // CASystem ca(rule, con, num_seeds, boundary_is_neighbor, boundary_state);
    // print_CA_Evolution(initial_state, ca, iterations, "output/static_Voro_CA/ca_evolution.txt");
    // print_Voro_Cells(con, "output/static_Voro_CA/voro_seeds.txt");

    // Run Lloyd's algorithm and output the animation
    // int lloyd_iterations = 30;
    // print_Lloyd_Evolution(con, num_seeds, lloyd_iterations);

    print_stats(final_con, num_seeds, boundary_is_neighbor);

    return 0;
}
