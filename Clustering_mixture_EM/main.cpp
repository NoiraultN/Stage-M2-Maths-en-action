#include "EM.h"
#include "functions.h"
#include "Mixture_generation.h"
#include "Output_manager.h"
#include <execution>

int main()
{

    Lot::SharedPtr lot(new Lot);
    lot->setSeed(1);

    int n_cluster_gen = 5;
    int Ns = 10;
    int Nm = 50;

    Mixture_generation data_generation(lot,Nm,Ns,n_cluster_gen);
    data_generation.randomize_phi();
    data_generation.generate_data(1000,true);
    data_generation.save_true_clusters(1, "K5_s10_Nm50");

    VAF_data::SharedPtr data = data_generation.get_read_data();

    int n_cluster = 1;
    EM clustering(data,n_cluster,lot);


    int K_min=1,K_max=10;
    std::vector<int> K_vect;
    for (int k=0;k<(K_max-K_min+1);k++) {K_vect.push_back(k+K_min);}

    int n_points = 10;
    double eps = 1e-5;

    perform_clustering(K_vect,n_points,eps,clustering,1,data,"Several_K");



    return 0;
}
